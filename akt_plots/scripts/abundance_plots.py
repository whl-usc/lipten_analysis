#!/usr/bin/env python3

"""
Contact:    wlee9829@gmail.com
Date:       2026_12_05
Python:     python3.10
Script:     abundance_plots.py

Plot treatment-versus-Control volcanoes and individual-sample heatmaps from log2 abundances.
"""

################################################################################
# Script version
__version__ = "1.0.0"

# Version notes
__update_notes__ = """
1.0.0
    - Analyze protein/phosphosite abundances using limma contrasts and BH correction.
    - Support separate age analyses by default and optional pooled-age analysis.
    - Generate Control-relative volcanoes and clustered individual-sample heatmaps.
    - Identify age-specific unique Up/Down sets and display all eligible proteins.
    - Optionally export complete results, significance summaries, and analysis methods.
"""
################################################################################
# Import packages

import argparse
from io import BytesIO
import os
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory
import warnings

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Patch
from matplotlib.path import Path as PlotPath
from matplotlib.text import Text
from matplotlib.textpath import TextPath
from matplotlib.transforms import Bbox
import numpy as np
import pandas
from PIL import Image
import seaborn as sns


################################################################################
# Function blocks
TREATMENT_LABELS = {"WT": "Control", "Lipten": "LiPten", "LiptenA1": "LiPtenA1", "LiptenA2": "LiPtenA2"}
DIRECTION_COLORS = {"Down": "#0000FF", "Not significant": "#B3B3B3", "Up": "#FF0000"}
# An odd-sized color table keeps the midpoint exactly white.
HEATMAP_CMAP = LinearSegmentedColormap.from_list(
    "rgb_blue_white_red", [DIRECTION_COLORS["Down"], "#FFFFFF", DIRECTION_COLORS["Up"]], N=257)


def format_protein_label(label):
    """
    Shorten protein display names without changing the underlying feature IDs.
    """
    parts = [re.sub(r"_MOUSE$", "", part.strip(), flags=re.IGNORECASE) for part in str(label).split(";")]
    return "/".join(dict.fromkeys(part for part in parts if part))


def read_abundances(file_path, sheet=None):
    """
    Return feature-by-sample abundances, sample metadata, and feature labels.
    Input values must already be log2-transformed and normalized.
    """
    with pandas.ExcelFile(file_path) as workbook:
        if sheet is None:
            preferred = [name for name in ["Abundances", "Input_Matrix_Imputed"] if name in workbook.sheet_names]
            if len(preferred) == 1:
                sheet = preferred[0]
            elif len(workbook.sheet_names) == 1:
                sheet = workbook.sheet_names[0]
            else:
                raise ValueError("Specify --sheet; multiple possible worksheets were found.")
        df = pandas.read_excel(workbook, sheet_name=sheet)
    samples = []
    for column in df.columns:
        match = re.fullmatch(r"(.+)([-_])(6M|12M)\2(\d+)", str(column))
        if match:
            genotype, _, age, replicate = match.groups()
            samples.append((column, TREATMENT_LABELS.get(genotype, genotype), age, int(replicate)))
    metadata = pandas.DataFrame(samples, columns=["Sample", "Genotype", "Age", "Replicate"]).set_index("Sample")
    if metadata.empty:
        raise ValueError("Expected sample headers such as WT-6M-1 or WT_12M_1.")
    id_column = next((name for name in ["phosphosite_id", "site_id", "Protein.Names", "Protein.Group", "Genes", "gene"] if name in df), None)
    if id_column is None:
        raise ValueError("No recognized protein/site identifier column found.")
    ids = df[id_column].astype("string").str.strip()
    valid = ids.notna() & ids.ne("")
    if ids.loc[valid].duplicated().any():
        raise ValueError(f"Identifiers in {id_column} must be unique.")
    values = df.loc[valid, metadata.index].apply(pandas.to_numeric, errors="raise")
    values.index = ids.loc[valid].to_numpy()
    values.index.name = "FeatureID"
    label_column = "Genes" if "Genes" in df else id_column
    fallback = pandas.Series(values.index, index=values.index)
    labels = df.loc[valid, label_column].astype("string").set_axis(values.index).replace("", pandas.NA).fillna(fallback)
    if id_column not in ["phosphosite_id", "site_id"]:
        labels = labels.map(format_protein_label)
    return values.replace([np.inf, -np.inf], np.nan), metadata, labels


def run_limma(values, metadata, genotypes, control, treatments=None):
    """
    Fit one genotype-only model to individual samples with R/limma.
    Return all feature results for each treatment-versus-Control contrast.
    """
    rscript = shutil.which("Rscript")
    helper = os.path.join(os.path.dirname(os.path.abspath(__file__)), "limma_analysis.R")
    if rscript is None:
        raise RuntimeError("Rscript was not found. Install R and Bioconductor limma; see the README.")
    if not os.path.isfile(helper):
        raise FileNotFoundError("Keep limma_analysis.R in the same folder as abundance_plots.py.")
    metadata = metadata.loc[metadata.Genotype.isin(genotypes)]
    values = values.loc[:, metadata.index]
    if treatments is None:
        treatments = [name for name in genotypes if name != control]
    with TemporaryDirectory(prefix="abundance_limma_") as folder:
        values.to_csv(os.path.join(folder, "abundances.csv"), index_label="FeatureID")
        metadata.to_csv(os.path.join(folder, "samples.csv"), index_label="Sample")
        pandas.DataFrame({"Treatment": treatments, "Control": control}).to_csv(
            os.path.join(folder, "contrasts.csv"), index=False)
        process = subprocess.run([rscript, helper, folder], capture_output=True, text=True)
        if process.returncode:
            raise RuntimeError(f"limma failed:\n{process.stderr.strip() or process.stdout.strip()}")
        if process.stderr.strip():
            warnings.warn(process.stderr.strip())
        table = pandas.read_csv(os.path.join(folder, "results.csv"), dtype={"FeatureID": str})
        versions = pandas.read_csv(os.path.join(folder, "versions.csv")).iloc[0]
    results = {}
    for treatment in treatments:
        result = table.loc[table.Treatment.eq(treatment)].set_index("FeatureID").reindex(values.index)
        result["Tested"] = result.AdjustedP.notna() & np.isfinite(result.log2FC)
        results[treatment] = result
    return results, versions


def configure_plotting():
    """
    Set consistent publication figure defaults.
    """
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "font.size": 6,
        "axes.labelsize": 6,
        "axes.labelweight": "bold",
        "axes.linewidth": 0.5,
        "xtick.labelsize": 6,
        "ytick.labelsize": 6,
        "legend.fontsize": 6,
        "legend.title_fontsize": 6,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "svg.fonttype": "none",
        "savefig.bbox": None,
    })


def output_path(args, subfolder, filename):
    """
    Create an output subfolder when needed and return the destination path.
    """
    directory = os.path.join(args.output_dir, subfolder)
    os.makedirs(directory, exist_ok=True)
    return os.path.join(directory, filename)


def save_figure(fig, name, args):
    """
    Save one selected format, retaining editable vectors or RGB raster output.
    """
    name = re.sub(r"[^A-Za-z0-9._-]+", "_", name).strip("._-")
    path = output_path(args, "plots", f"{name}.{args.output_suffix}")
    if args.output_suffix in ["pdf", "svg"]:
        fig.savefig(path, facecolor="white")
    else:
        with BytesIO() as buffer:
            fig.savefig(buffer, format="png", dpi=1000, facecolor="white")
            buffer.seek(0)
            with Image.open(buffer) as image:
                options = {"compression": "tiff_lzw"} if args.output_suffix == "tiff" else {}
                image.convert("RGB").save(path, dpi=(1000, 1000), **options)
    plt.close(fig)


def feature_direction(table, args):
    """
    Classify tested features using the selected adjusted-P and fold-change cutoffs.
    """
    significant = table.Tested & table.AdjustedP.le(args.p_threshold) & table.log2FC.abs().ge(args.logfc_threshold)
    return np.select([~table.Tested, significant & table.log2FC.lt(0), significant & table.log2FC.gt(0)],
                     ["Not tested", "Down", "Up"], default="Not significant")


def plot_labels(labels, features):
    """
    Return display labels, distinguishing repeated names with shortened identifiers.
    """
    names = labels.reindex(features).fillna(pandas.Series(features, index=features)).astype(str)
    duplicated = names.duplicated(keep=False)
    names.loc[duplicated] = [f"{label} [{format_protein_label(feature)}]" for feature, label in names.loc[duplicated].items()]
    return names


def add_legend(target, colors, title, anchor):
    """
    Add a left-aligned legend with a bold header.
    """
    handles = [Patch(facecolor=color, edgecolor="black", linewidth=0.5, label=name) for name, color in colors.items()]
    legend = target.legend(handles=handles, title=title, loc="upper left", bbox_to_anchor=anchor,
                           alignment="left", frameon=False, borderaxespad=0, handlelength=1.2, handletextpad=0.5)
    legend.get_title().set_fontweight("bold")


def label_volcano(ax, data, y, labels, label_top):
    """
    Label up to label_top significant features in total within this age panel.
    Rank by adjusted P, raw P, then absolute fold change to resolve ties.
    Keep labels inside the panel without text collisions; omit labels that cannot fit.
    """
    if label_top == 0:
        return
    selected = data.loc[data.Direction.isin(["Down", "Up"])].assign(AbsFC=data.log2FC.abs())
    selected = selected.sort_values(["AdjustedP", "PValue", "AbsFC"], ascending=[True, True, False], kind="stable")
    selected = selected.head(label_top)
    if selected.empty:
        return
    names = plot_labels(labels, selected.index)
    ax.figure.canvas.draw()
    renderer = ax.figure.canvas.get_renderer()
    bounds = ax.get_window_extent(renderer)
    pixels_per_point = renderer.points_to_pixels(1)
    padding = 1.5 * pixels_per_point
    points = ax.transData.transform(np.column_stack([data.log2FC, y]))
    occupied = []
    leaders = []
    for feature, row in selected.iterrows():
        annotation = ax.annotate(names.loc[feature], (row.log2FC, y.loc[feature]), xytext=(0, 0),
                                 textcoords="offset points", ha="center", va="center", fontsize=6,
                                 arrowprops={"arrowstyle": "-", "color": "0.4", "linewidth": 0.3}, zorder=5)
        annotation.update_positions(renderer)
        text_box = Text.get_window_extent(annotation, renderer)
        anchor = ax.transData.transform((row.log2FC, y.loc[feature]))
        half_width, half_height = text_box.width / 2, text_box.height / 2
        xmin, xmax = bounds.x0 + half_width + padding, bounds.x1 - half_width - padding
        ymin, ymax = bounds.y0 + half_height + padding, bounds.y1 - half_height - padding
        if xmin > xmax or ymin > ymax:
            annotation.remove()
            continue
        # Search the full panel so crowded outliers can use nearby open space.
        xs = np.unique(np.r_[np.linspace(xmin, xmax, max(2, int((xmax - xmin) / (6 * pixels_per_point)) + 1)),
                             np.clip(anchor[0], xmin, xmax)])
        ys = np.unique(np.r_[np.linspace(ymin, ymax, max(2, int((ymax - ymin) / (5 * pixels_per_point)) + 1)),
                             np.clip(anchor[1] + half_height + 5 * pixels_per_point, ymin, ymax)])
        candidates = []
        for cx in xs:
            for cy in ys:
                box = Bbox.from_bounds(cx - half_width, cy - half_height,
                                       text_box.width, text_box.height).padded(padding)
                if any(box.overlaps(other) for other in occupied):
                    continue
                line = PlotPath([anchor, (cx, cy)])
                if any(line.intersects_bbox(other, filled=False) for other in occupied):
                    continue
                if any(leader.intersects_bbox(box, filled=False) for leader in leaders):
                    continue
                covered = ((points[:, 0] >= box.x0) & (points[:, 0] <= box.x1)
                           & (points[:, 1] >= box.y0) & (points[:, 1] <= box.y1)).sum()
                distance = (cx - anchor[0]) ** 2 + (cy - anchor[1]) ** 2
                position = ((cx - anchor[0]) / pixels_per_point, (cy - anchor[1]) / pixels_per_point)
                candidates.append(((int(covered), distance), position, box, line))
        if not candidates:
            annotation.remove()
            continue
        _, position, box, line = min(candidates, key=lambda candidate: candidate[0])
        annotation.set_position(position)
        occupied.append(box)
        leaders.append(line)
    if len(occupied) < len(selected):
        warnings.warn(f"Volcano labels: placed {len(occupied)} of {len(selected)} selected features; "
                      "the remaining labels could not fit without overlap. Reduce --label_top or shorten feature labels.")


def plot_volcano(analyses, treatment, control, args, labels):
    """
    Plot one panel per age analysis, sharing limits and retaining age-specific counts.
    """
    panels = {}
    for age, analysis in analyses.items():
        result = analysis["results"][treatment]
        data = result.loc[result.Tested].copy()
        data["Direction"] = feature_direction(data, args)
        data["Y"] = -np.log10(data.AdjustedP.clip(lower=np.finfo(float).tiny))
        panels[age] = data
    combined = pandas.concat(panels.values())
    if combined.empty:
        warnings.warn(f"No testable features for {treatment} vs {control}.")
        return
    extent = max(combined.log2FC.abs().max(), args.logfc_threshold, 0.5) * 1.1
    ymax = max(combined.Y.max(), -np.log10(args.p_threshold), 1) * 1.1
    width = 6.5 if len(panels) == 2 else 3.2
    fig = plt.figure(figsize=(width, 2.7), facecolor="white")
    fig.text(0.512 / width, 0.98, f"{treatment} vs {control}", va="top", fontweight="bold")
    for index, (age, data) in enumerate(panels.items()):
        left = index * 3.3 + 0.512
        ax = fig.add_axes([left / width, 0.19, 1.792 / width, 0.68])
        ax.set_facecolor("white")
        ax.set_box_aspect(1)
        for direction in ["Not significant", "Down", "Up"]:
            selected = data.Direction.eq(direction)
            ax.scatter(data.loc[selected, "log2FC"], data.loc[selected, "Y"], s=7, color=DIRECTION_COLORS[direction],
                       edgecolors="black", linewidths=0.3, alpha=0.8 if direction == "Not significant" else 1.0)
        for cutoff in [-args.logfc_threshold, args.logfc_threshold]:
            ax.axvline(cutoff, color="0.5", linewidth=0.5, linestyle="--", zorder=0)
        ax.axhline(-np.log10(args.p_threshold), color="0.5", linewidth=0.5, linestyle="--", zorder=0)
        legend_colors = {f"{label} ({data.Direction.eq(direction).sum()})": DIRECTION_COLORS[direction]
                         for direction, label in [("Down", "Down"), ("Not significant", "NS"), ("Up", "Up")]}
        add_legend(ax, legend_colors, "Change", (1.03, 1))
        fig.text(left / width, 0.93, age.replace("+", " + "), va="top", fontweight="bold")
        ax.set(xlim=(-extent, extent), ylim=(0, ymax))
        ax.set_xlabel(r"$\mathbf{log}_{\mathbf{2}}\mathbf{FC}$")
        ax.set_ylabel(r"$\mathbf{-log}_{\mathbf{10}}\mathbf{(adjusted\ P)}$")
        ax.tick_params(direction="out", width=0.5, length=2, pad=2)
        ax.grid(False)
        sns.despine(ax=ax, trim=False)
        if data.empty:
            ax.text(0.5, 0.5, "No testable features", ha="center", transform=ax.transAxes)
        else:
            label_volcano(ax, data, data.Y, labels, args.label_top)
    save_figure(fig, f"volcano_{treatment}_vs_{control}_{'_'.join(analyses)}", args)


def plot_heatmap(analyses, labels, genotypes, args, features=None, name=None, title=None):
    """
    Plot individual samples ordered by genotype, age, and replicate number.
    """
    eligible = set() if features is None else set(features)
    frames = []
    sample_frames = []
    for analysis in analyses.values():
        for condition in genotypes:
            if features is None and condition != args.control:
                table = analysis["results"][condition]
                passed = np.isin(feature_direction(table, args), ["Down", "Up"])
                eligible.update(table.index[passed])
        frames.append(analysis["values"])
        sample_frames.append(analysis["metadata"])
    matrix = pandas.concat(frames, axis=1)
    samples = pandas.concat(sample_frames)
    if not samples.index.is_unique or not matrix.columns.is_unique:
        raise ValueError("Each sample must occur only once across the heatmap analyses.")
    samples = samples.loc[samples.Genotype.isin(genotypes)].copy()
    samples["Genotype"] = pandas.Categorical(samples.Genotype, categories=genotypes, ordered=True)
    samples["Age"] = pandas.Categorical(samples.Age, categories=["6M", "12M"], ordered=True)
    samples = samples.sort_values(["Genotype", "Age", "Replicate"], kind="stable")
    matrix = matrix.loc[matrix.index.isin(eligible), samples.index]
    # Complete cases avoid adding imputed values solely for heatmap clustering.
    matrix = matrix.loc[matrix.notna().all(axis=1) & matrix.std(axis=1, ddof=0).gt(0)]
    complete_count = len(matrix)
    ranked = matrix.var(axis=1, ddof=0).sort_values(ascending=False, kind="stable").index
    limit = args.top_n if args.top_n is not None else (40 if features is None else len(ranked))
    matrix = matrix.loc[ranked[:limit]]
    if matrix.empty:
        warnings.warn(f"No complete, varying features for heatmap: {name or ', '.join(genotypes)}")
        return 0
    zscores = matrix.sub(matrix.mean(axis=1), axis=0).div(matrix.std(axis=1, ddof=0), axis=0)
    names = plot_labels(labels, zscores.index)
    from scipy.cluster.hierarchy import linkage

    tree = linkage(zscores.to_numpy(), method="average", metric="euclidean") if len(zscores) > 1 else None
    figure_name = name or f"heatmap_{'_'.join(genotypes)}_{'_'.join(analyses)}"
    fig = draw_heatmap(zscores, samples, names, genotypes, tree, title, show_age=features is None)
    save_figure(fig, figure_name, args)
    print(f"Heatmap {', '.join(genotypes)}: {len(eligible)} significant candidates; {complete_count} complete varying features; {len(zscores)} displayed across {len(samples)} samples")
    return len(zscores)


def draw_heatmap(zscores, samples, names, genotypes, tree, title, show_age=True):
    """
    Draw a single full-height heatmap, optionally annotating sample ages.
    """
    from scipy.cluster.hierarchy import dendrogram

    font = FontProperties(family="Arial", size=6)
    label_width = max(TextPath((0, 0), str(label), prop=font).get_extents().width for label in names) / 72
    columns = samples.index
    ages = samples.Age.drop_duplicates().tolist()
    boundaries = np.cumsum([samples.Genotype.eq(name).sum() for name in genotypes])[:-1]
    age_boundaries = np.flatnonzero(samples.Age.ne(samples.Age.shift())
                                    & samples.Genotype.eq(samples.Genotype.shift()))
    margin, tree_width, label_gap, sidebar_width = 0.06, 0.35, 0.12, 0.65
    fixed_width = 2 * margin + tree_width + label_width + label_gap + sidebar_width
    column_width = min(0.13, (6.5 - fixed_width) / len(columns))
    if column_width < 0.08:
        raise ValueError("Too many samples or long feature labels to fit; shorten the labels or request fewer genotypes.")
    heat_width = column_width * len(columns)
    figure_width = fixed_width + heat_width
    heat_left = margin + tree_width
    sidebar_left = (heat_left + heat_width + label_width + label_gap) / figure_width
    height = len(zscores) * 0.13
    strip_height = 0.10
    title_height = 0.30 if title else 0
    strip_count = 2 if show_age else 1
    figure_height = max(2.2 + title_height, height + strip_count * strip_height + 2 * margin + title_height)
    fig = plt.figure(figsize=(figure_width, figure_height))
    top = 1 - (strip_count * strip_height + margin + title_height) / figure_height
    bottom = top - height / figure_height
    tree_ax = fig.add_axes([margin / figure_width, bottom, tree_width / figure_width, top - bottom])
    if tree is not None:
        leaves = dendrogram(tree, orientation="left", no_labels=True, color_threshold=0,
                            above_threshold_color="0.3", ax=tree_ax)["leaves"]
        tree_ax.invert_yaxis()
        tree_ax.set_xlim(max(tree_ax.get_xlim()), 0)
        tree_ax.set_ylim(10 * len(zscores), 0)
        for collection in tree_ax.collections:
            collection.set_linewidth(0.5)
    else:
        leaves = [0]
    tree_ax.axis("off")
    legend_top = 1 - (margin + title_height) / figure_height
    legend_drop = 0.15 + 0.13 * (len(genotypes) + 1)
    color_top = min(0.64 * figure_height,
                    legend_top * figure_height - legend_drop - (0.57 if show_age else 0.18))
    color_height = min(0.9, 0.22 * figure_height)
    color_ax = fig.add_axes([sidebar_left + 0.02 / figure_width, (color_top - color_height) / figure_height,
                             0.12 / figure_width, color_height / figure_height])
    limit = max(float(np.abs(zscores.to_numpy()).max()), 0.01)
    palette = dict(zip(genotypes, sns.color_palette("colorblind", n_colors=len(genotypes))))
    age_palette = {"6M": (0.0, 0.0, 0.0), "12M": (0.65, 0.65, 0.65)}
    data = zscores.iloc[leaves]
    ax = fig.add_axes([heat_left / figure_width, bottom, heat_width / figure_width, top - bottom])
    sns.heatmap(data, cmap=HEATMAP_CMAP, vmin=-limit, vmax=limit,
                yticklabels=names.loc[data.index], xticklabels=False, ax=ax,
                cbar_ax=color_ax, cbar_kws={"label": "Row Z score"})
    ax.collections[0].colorbar.outline.set(visible=True, edgecolor="black", linewidth=0.5)
    for boundary in age_boundaries:
        ax.axvline(boundary, color="white", linewidth=0.5)
    for boundary in boundaries:
        ax.axvline(boundary, color="white", linewidth=2)
    ax.set(xlabel="", ylabel="")
    ax.yaxis.tick_right()
    ax.tick_params(length=0, pad=2)
    plt.setp(ax.get_yticklabels(), rotation=0)
    strips = [[palette[name] for name in samples.Genotype]]
    if show_age:
        strips.append([age_palette[age] for age in samples.Age])
    for index, colors in enumerate(reversed(strips)):
        strip = ax.inset_axes([0, 1 + index * strip_height / height, 1, strip_height / height])
        strip.imshow(np.asarray(colors).reshape(1, len(columns), 3), aspect="auto", interpolation="nearest")
        for boundary in boundaries:
            strip.axvline(boundary - 0.5, color="white", linewidth=2)
        strip.axis("off")
    add_legend(fig, palette, "Genotype", (sidebar_left, legend_top))
    if show_age:
        add_legend(fig, {age: age_palette[age] for age in ages}, "Age",
                   (sidebar_left, legend_top - legend_drop / figure_height))
    sns.despine(ax=ax, left=True, bottom=True)
    if title:
        fig.text(heat_left / figure_width, 1 - margin / figure_height, title,
                 ha="left", va="top", fontweight="bold", fontsize=6)
    return fig


def format_results(results, args):
    """
    Format feature results with native limma column names and comparison metadata.
    """
    output = results.assign(Direction=feature_direction(results, args)).rename(columns={
        "log2FC": "logFC", "PValue": "P.Value", "AdjustedP": "adj.P.Val"})
    output["Contrast"] = output.Treatment + "_vs_" + output.Control
    columns = ["logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "Direction", "Age", "Contrast",
               "N_Treatment", "N_Control", "Tested"]
    return output.loc[:, columns]


def save_results(results, args):
    """
    Save feature-level results and significant counts using the selected cutoffs.
    """
    output = format_results(results, args)
    output.to_csv(output_path(args, "results", "differential_results.csv"), index_label="FeatureID")
    summary = output.assign(Down=output.Direction.eq("Down"), Up=output.Direction.eq("Up"))
    summary = summary.groupby(["Contrast", "Age"], sort=False)[["Down", "Up"]].sum()
    summary["Total_Sig"] = summary.Down + summary.Up
    summary.to_csv(output_path(args, "results", "significance_summary.csv"))


def write_methods(treatments, versions, args):
    """
    Write analysis and figure methods for the selected options.
    """
    age_methods = ("6M and 12M were pooled within genotype; age was not adjusted for or tested."
                   if args.combine_ages else
                   "Separate models were fitted for 6M and 12M; each treatment was compared with same-age Control samples.")
    display_methods = ("Volcanoes contain one pooled-age panel." if args.combine_ages else
                       "Volcanoes align 6M and 12M panels with shared limits.")
    with open(output_path(args, "results", "methods.txt"), "w", encoding="utf-8") as output:
        output.write(f"Input: {os.path.abspath(args.input_file)}\n"
                     "Input values were treated as already log2-transformed/normalized. No additional imputation was performed.\n"
                     f"{age_methods} Samples were assumed independent.\n"
                     f"R {versions['R']}; limma {versions['limma']}. Model: ~0 + Genotype, fitted jointly to requested genotypes within each analysis.\n"
                     "limma lmFit, contrasts.fit and eBayes (trend=FALSE, robust=FALSE) produced two-sided moderated t tests.\n"
                     "Features required at least two finite observations in every modeled genotype; positive residual variance and residual degrees of freedom were required for moderation.\n"
                     "Benjamini-Hochberg correction was applied across all testable features separately for each treatment-versus-Control contrast within each age analysis (or the pooled analysis).\n"
                     f"Selection: adjusted P <= {args.p_threshold:g} and absolute log2 fold change >= {args.logfc_threshold:g}.\n"
                     f"Volcano labels show up to {args.label_top} significant features in total per age panel, ranked jointly across Up/Down by adjusted P, raw P, and absolute log2FC (descending for the last tie-breaker). Labels that cannot fit inside the panel without overlapping text/other labels' connectors are omitted with a warning; point coordinates and statistics are unchanged.\n"
                     "Heatmap candidates passed at least one treatment-versus-Control test within the requested set at either displayed age (or in the pooled analysis).\n"
                     f"Up to {args.top_n or 40} candidates per heatmap were ranked by variance across individual sample log2 values. Row Z scores used population SD (ddof=0) across all displayed samples; no replicate averaging was performed.\n"
                     "Heatmap columns represent individual samples in both modes, ordered by genotype, 6M then 12M, then numeric replicate. Genotype and age strips annotate each sample (6M black, 12M grey); replicate tick labels are omitted. Volcano colors indicate Down (blue), Up (red), and nonsignificant (grey). Heatmaps use the same pure RGB endpoints with exact white at zero.\n"
                     f"Rows with missing values in any displayed sample or zero variance were omitted from heatmaps; statistical results were unaffected by these display filters. {display_methods}\n"
                     "Heatmap rows were clustered together using Euclidean distance and average linkage on row Z scores; sample columns retained the specified order without column clustering. No region groups were imposed.\n"
                     f"Contrasts: {', '.join(name + ' vs ' + args.control for name in treatments)}.\n"
                     "Protein display labels omit _MOUSE suffixes and join grouped names with /; original feature IDs remain in exported results.\n"
                     "Figures use 6-point Arial and editable vectors or RGB raster output.\n")


def unique_feature_sets(results, treatments, args):
    """
    Require Up/Down in one contrast and tested, non-DE in the other contrast.
    """
    directions = {name: pandas.Series(feature_direction(results[name], args), index=results[name].index)
                  for name in treatments}
    selected = {}
    for treatment, other in [treatments, treatments[::-1]]:
        current = directions[treatment]
        other_direction = directions[other].reindex(current.index)
        for direction in ["Down", "Up"]:
            selected[treatment, direction] = current.index[current.eq(direction) & other_direction.eq("Not significant")]
    return selected


def run_unique_analysis(values, metadata, labels, args):
    """
    Fit the requested age/reference comparisons and plot four unique feature sets.
    """
    reference, *treatments = args.unique_comparison
    genotypes = list(dict.fromkeys([args.control, reference, *treatments]))
    samples = metadata.loc[metadata.Age.eq(args.unique_age) & metadata.Genotype.isin(genotypes)]
    missing = set(genotypes) - set(samples.Genotype)
    if missing:
        raise ValueError(f"Missing {args.unique_age} unique-analysis genotypes: {sorted(missing)}")
    age_values = values.loc[:, samples.index]
    results, versions = run_limma(age_values, samples, genotypes, reference, treatments=treatments)
    for table in results.values():
        table["Age"] = args.unique_age
    analyses = {args.unique_age: {"values": age_values, "metadata": samples, "results": results}}
    sets = unique_feature_sets(results, treatments, args)
    membership = pandas.Series("", index=values.index)
    summary = []
    for (treatment, direction), features in sets.items():
        category = f"{treatment}_unique_{direction.lower()}_vs_{reference}_{args.unique_age}"
        membership.loc[features] = category
        displayed = plot_heatmap(analyses, labels, genotypes, args, features=features,
                                 name=f"heatmap_{category}",
                                 title=(f"{treatment}-unique {'decreased' if direction == 'Down' else 'increased'} proteins ({args.unique_age})\n"
                                        f"{treatment} vs {reference}; not DE in {next(t for t in treatments if t != treatment)} vs {reference}")) if len(features) else 0
        summary.append({"Contrast": f"{treatment}_vs_{reference}", "Age": args.unique_age,
                        "Direction": direction, "Total_Unique": len(features), "Heatmap_Displayed": displayed})
        print(f"{category}: {len(features)} unique features; {displayed} displayed")
    if args.save_results:
        output = format_results(pandas.concat(results.values()), args)
        output["Unique_Set"] = output.index.map(membership)
        output.to_csv(output_path(args, "results", "unique_differential_results.csv"), index_label="FeatureID")
        pandas.DataFrame(summary).to_csv(output_path(args, "results", "unique_protein_summary.csv"), index=False)
    if args.write_methods:
        with open(output_path(args, "results", "unique_methods.txt"), "w", encoding="utf-8") as output:
            output.write(f"Input: {os.path.abspath(args.input_file)}\nAge: {args.unique_age} only.\n"
                         f"R {versions['R']}; limma {versions['limma']}. Model: ~0 + Genotype.\n"
                         f"Modeled/displayed genotypes: {', '.join(genotypes)}.\n"
                         f"Contrasts: {', '.join(t + ' vs ' + reference for t in treatments)}.\n"
                         "Individual processed log2 sample values were fitted using lmFit, contrasts.fit and eBayes (trend=FALSE, robust=FALSE). No new transformation or imputation was performed.\n"
                         "Features required at least two finite observations in every modeled genotype and positive residual variance/degrees of freedom. BH adjustment was applied across all testable features per contrast before selection.\n"
                         f"DE criteria: adjusted P <= {args.p_threshold:g} and absolute log2FC >= {args.logfc_threshold:g}.\n"
                         "Unique Up/Down features passed those criteria in that direction in one contrast; the other contrast had to be testable and fail the DE criteria in either direction. Untested or absent features in the other contrast were excluded.\n"
                         "This is a threshold-defined unique list, not a direct test of differences between the two treatment effects.\n"
                         "Heatmaps retain individual samples ordered by genotype, age, and replicate. Rows with missing displayed values or zero variance are omitted.\n"
                         f"Heatmap row limit: {args.top_n if args.top_n is not None else 'all complete candidates'}. Candidates are ranked by sample variance, standardized across samples using population SD, and clustered with Euclidean distance/average linkage.\n"
                         "Each unique set is shown in one full-height heatmap with height proportional to row count. No pagination is used; the title states the age and both comparisons.\n"
                         "The compact genotype-strip heatmap style is used, omitting the redundant single-age strip and age legend. Standard heatmaps retain their age strips. Total_Unique counts precede display filtering and any explicit truncation.\n")


def parse_arguments():
    """
    Parse the inputs and a small set of plotting options.
    """
    parser = argparse.ArgumentParser(description="Plot limma Control comparisons or age-specific unique-protein heatmaps from processed abundances.")
    parser.add_argument("input_file", help="Processed log2-abundance XLSX workbook.")
    parser.add_argument("--comparison", action="append", nargs="+", default=[], metavar="GENOTYPE")
    parser.add_argument("--unique_comparison", nargs=3, metavar=("REFERENCE", "TREATMENT1", "TREATMENT2"),
                        help="Optionally plot unique Up/Down features for two treatments versus a shared reference.")
    parser.add_argument("--unique_age", type=str.upper, choices=["6M", "12M"],
                        help="Age for --unique_comparison; required when that mode is requested.")
    parser.add_argument("--combine_ages", action="store_true", help="Pool 6M and 12M into one analysis; default is a separate analysis per age.")
    parser.add_argument("--sheet", default=None, help="Optional abundance worksheet name; otherwise detected automatically.")
    parser.add_argument("--control", default="WT")
    parser.add_argument("--output_dir", default="output", help="Root output directory; creates plots/ and optional results/ subfolders.")
    parser.add_argument("--output_suffix", type=str.lower, choices=["pdf", "png", "svg", "tiff"], default="pdf")
    parser.add_argument("--p_threshold", type=float, default=0.05, help="BH-adjusted P cutoff.")
    parser.add_argument("--logfc_threshold", type=float, default=0.5, help="Absolute log2 fold-change cutoff.")
    parser.add_argument("--top_n", type=int, default=None, help="Explicit heatmap row limit; default is 40 for standard heatmaps and all eligible rows for unique heatmaps.")
    parser.add_argument("--label_top", type=int, default=3, help="Maximum significant feature labels in total per age panel (Up/Down combined); 0 disables labels. Labels that cannot fit without overlap are skipped.")
    parser.add_argument("--save_results", action="store_true", help="Save combined feature results and a Down/Up/Total_Sig summary CSV.")
    parser.add_argument("--write_methods", action="store_true", help="Optionally save a short methods description.")
    args = parser.parse_args()
    if not np.isfinite(args.p_threshold) or not 0 < args.p_threshold < 1:
        parser.error("--p_threshold must be between zero and one.")
    if not np.isfinite(args.logfc_threshold) or args.logfc_threshold < 0 or (args.top_n is not None and args.top_n < 1):
        parser.error("--logfc_threshold must be finite and nonnegative; --top_n must be positive.")
    if args.label_top < 0:
        parser.error("--label_top must be nonnegative.")
    if not args.comparison and not args.unique_comparison:
        parser.error("Provide --comparison or --unique_comparison (or both).")
    if bool(args.unique_comparison) != bool(args.unique_age):
        parser.error("--unique_comparison and --unique_age must be supplied together.")
    if args.combine_ages and not args.comparison:
        parser.error("--combine_ages applies only to standard --comparison analyses.")
    if args.unique_comparison:
        args.unique_comparison = [TREATMENT_LABELS.get(name, name) for name in args.unique_comparison]
        if len(set(args.unique_comparison)) != 3:
            parser.error("The unique reference and both treatments must be distinct.")
    args.control = TREATMENT_LABELS.get(args.control, args.control)
    args.comparison = [[TREATMENT_LABELS.get(name, name) for name in group] for group in args.comparison]
    return args


def run_standard_analysis(values, metadata, labels, args):
    """
    Calculate the standard Control comparisons and save figures.
    """
    genotypes = list(dict.fromkeys(name for group in args.comparison for name in group))
    for group in args.comparison:
        if len(group) < 2 or len(set(group)) != len(group) or args.control not in group:
            raise ValueError("Each --comparison must contain Control and at least one distinct treatment.")
    missing = {(name, age) for name in genotypes for age in ["6M", "12M"]} - set(zip(metadata.Genotype, metadata.Age))
    if missing:
        raise ValueError(f"Missing sample groups: {sorted(missing)}")
    metadata = metadata.loc[metadata.Genotype.isin(genotypes)]
    age_groups = [("6M+12M pooled", metadata)] if args.combine_ages else [
        (age, metadata.loc[metadata.Age.eq(age)]) for age in ["6M", "12M"]]
    treatments = [name for name in genotypes if name != args.control]
    all_results = []
    analyses = {}
    for age, samples in age_groups:
        age_values = values.loc[:, samples.index]
        results, versions = run_limma(age_values, samples, genotypes, args.control)
        for treatment, result in results.items():
            result["Age"] = age
            all_results.append(result)
            print(f"{age}: {treatment} vs {args.control}: {result.Tested.sum()} features tested")
        analyses[age] = {"values": age_values, "metadata": samples, "results": results}
    for treatment in treatments:
        plot_volcano(analyses, treatment, args.control, args, labels)
    for group in args.comparison:
        plot_heatmap(analyses, labels, group, args)
    if args.save_results:
        save_results(pandas.concat(all_results), args)
    if args.write_methods:
        write_methods(treatments, versions, args)


def main():
    """
    Read the workbook once and run the requested analysis modes.
    """
    args = parse_arguments()
    values, metadata, labels = read_abundances(args.input_file, args.sheet)
    configure_plotting()
    if args.comparison:
        run_standard_analysis(values, metadata, labels, args)
    if args.unique_comparison:
        run_unique_analysis(values, metadata, labels, args)


if __name__ == "__main__":
    main()
