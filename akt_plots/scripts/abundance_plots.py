#!/usr/bin/env python3

"""
Contact:    wlee9829@gmail.com
Date:       2026_12_05
Python:     python3.10
Script:     abundance_plots.py

Plot treatment-versus-Control volcanoes and genotype-mean heatmaps from log2 abundances.
"""

################################################################################
# Script version
__version__ = "1.2.2"

# Version notes
__update_notes__ = """
1.2.2
    - Use black/grey age annotations and narrower, near-square heatmap cells.
1.2.1
    - Place adjacent 6M/12M heatmap columns within each genotype.
    - Add aligned genotype/age color strips and age labels without region grouping.
1.2.0
    - Show separate 6M and 12M analyses side by side within each figure.
    - Share volcano limits and align heatmap rows/color scales across age blocks.
1.1.0
    - Analyze 6M and 12M separately by default; pool only with --combine_ages.
    - Include age in figure names/titles, result tables, summaries, and methods.
1.0.4
    - Label the most significant Up/Down volcano features with overlap-aware placement.
    - Format volcano axes with subscripted log bases and log2FC notation.
1.0.3
    - Export standard limma columns, including AveExpr and moderated t statistics.
    - Add Direction, pooled Age, and Contrast to the feature-level results.
1.0.2
    - Save Down, Up, and Total_Sig counts per pooled-age contrast with --save_results.
1.0.1
    - Match the earlier PCA figure typography, square panels, and right-side legends.
    - Use narrow genotype heatmap columns and white separators, without region groups.
1.0.0
    - Read one processed log2-abundance workbook; pool 6M and 12M within genotype.
    - Fit individual samples with limma and compare each treatment against Control.
    - Apply Benjamini-Hochberg adjustment across tested features in each comparison.
    - Plot volcanoes and row-clustered pooled-genotype heatmaps without region groups.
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
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Patch
from matplotlib.text import Text
from matplotlib.textpath import TextPath
import numpy as np
import pandas
from PIL import Image
import seaborn as sns


################################################################################
# Function blocks
TREATMENT_LABELS = {"WT": "Control", "Lipten": "LiPten", "LiptenA1": "LiPtenA1", "LiptenA2": "LiPtenA2"}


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
    labels = df.loc[valid, label_column].astype("string").set_axis(values.index).fillna(pandas.Series(values.index, index=values.index))
    labels = labels.mask(labels.eq(""), pandas.Series(values.index, index=values.index))
    return values.replace([np.inf, -np.inf], np.nan), metadata, labels


def run_limma(values, metadata, genotypes, control):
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


def save_figure(fig, name, args):
    """
    Save one selected format, retaining editable vectors or RGB raster output.
    """
    name = re.sub(r"[^A-Za-z0-9._-]+", "_", name).strip("._-")
    path = os.path.join(args.output_dir, f"{name}.{args.output_suffix}")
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


def label_volcano(ax, data, y, labels, label_top):
    """
    Label the top significant features per direction without changing point positions.
    Rank by adjusted P, raw P, then absolute fold change to resolve ties.
    """
    if label_top == 0:
        return
    selected = data.loc[data.Direction.isin(["Down", "Up"])].assign(AbsFC=data.log2FC.abs())
    selected = selected.sort_values(["AdjustedP", "PValue", "AbsFC"], ascending=[True, True, False], kind="stable")
    selected = selected.groupby("Direction", sort=False).head(label_top)
    names = labels.reindex(selected.index).fillna(pandas.Series(selected.index, index=selected.index)).astype(str)
    duplicates = names.duplicated(keep=False)
    names.loc[duplicates] = [f"{label} [{feature}]" for feature, label in names.loc[duplicates].items()]
    ax.figure.canvas.draw()
    renderer = ax.figure.canvas.get_renderer()
    bounds = ax.get_window_extent(renderer)
    points = ax.transData.transform(np.column_stack([data.log2FC, y]))
    occupied = []
    for feature, row in selected.iterrows():
        annotation = ax.annotate(names.loc[feature], (row.log2FC, y.loc[feature]), xytext=(0, 5),
                                 textcoords="offset points", ha="center", va="bottom", fontsize=6,
                                 arrowprops={"arrowstyle": "-", "color": "0.4", "linewidth": 0.3}, zorder=5)
        candidates = []
        for dy in [5, 14, 23, 32, 41, -12, -21, -30, -39]:
            for dx in [0, 12, -12, 24, -24, 36, -36]:
                annotation.set_position((dx, dy))
                annotation.update_positions(renderer)
                box = Text.get_window_extent(annotation, renderer).padded(1.5)
                if not (bounds.contains(box.x0, box.y0) and bounds.contains(box.x1, box.y1)):
                    continue
                overlaps = sum(box.overlaps(other) for other in occupied)
                covered = ((points[:, 0] >= box.x0) & (points[:, 0] <= box.x1)
                           & (points[:, 1] >= box.y0) & (points[:, 1] <= box.y1)).sum()
                candidates.append(((overlaps, int(covered), dx * dx + dy * dy), (dx, dy), box))
        if not candidates:
            annotation.remove()
            warnings.warn(f"Volcano label cannot fit inside the panel: {names.loc[feature]}")
            continue
        score, position, box = min(candidates, key=lambda candidate: candidate[0])
        annotation.set_position(position)
        occupied.append(box)
        if score[0]:
            warnings.warn("Some volcano labels overlap; reduce --label_top.")


def plot_volcano(analyses, treatment, control, args, labels):
    """
    Plot one panel per age analysis, sharing limits and retaining age-specific counts.
    """
    panels = {}
    for age, analysis in analyses.items():
        result = analysis["results"][treatment]
        data = result.loc[result.Tested].copy()
        significant = data.AdjustedP.le(args.p_threshold) & data.log2FC.abs().ge(args.logfc_threshold)
        data["Direction"] = np.where(significant & data.log2FC.gt(0), "Up",
                                      np.where(significant & data.log2FC.lt(0), "Down", "Not significant"))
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
    palette = sns.color_palette("colorblind", 10)
    for index, (age, data) in enumerate(panels.items()):
        left = index * 3.3 + 0.512
        ax = fig.add_axes([left / width, 0.19, 1.792 / width, 0.68])
        ax.set_facecolor("white")
        ax.set_box_aspect(1)
        for direction, color in [("Not significant", palette[7]), ("Down", palette[0]), ("Up", palette[1])]:
            selected = data.Direction.eq(direction)
            ax.scatter(data.loc[selected, "log2FC"], data.loc[selected, "Y"], s=7, color=color,
                       edgecolors="black", linewidths=0.3, alpha=0.8)
        for cutoff in [-args.logfc_threshold, args.logfc_threshold]:
            ax.axvline(cutoff, color="0.5", linewidth=0.5, linestyle="--", zorder=0)
        ax.axhline(-np.log10(args.p_threshold), color="0.5", linewidth=0.5, linestyle="--", zorder=0)
        handles = [
            Patch(facecolor=color, edgecolor="black", linewidth=0.5,
                  label=f"{label} ({data.Direction.eq(direction).sum()})")
            for direction, label, color in [("Down", "Down", palette[0]),
                                             ("Not significant", "NS", palette[7]), ("Up", "Up", palette[1])]
        ]
        legend = ax.legend(handles=handles, title="Change", loc="upper left", bbox_to_anchor=(1.03, 1),
                           alignment="left", frameon=False, borderaxespad=0,
                           handlelength=1.2, handletextpad=0.5)
        legend.get_title().set_fontweight("bold")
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


def plot_heatmap(analyses, labels, genotypes, args):
    """
    Place adjacent age-mean columns within each genotype, with shared row Z scores and clustering.
    """
    eligible = set()
    frames = []
    for age, analysis in analyses.items():
        for condition in genotypes:
            if condition != args.control:
                table = analysis["results"][condition]
                passed = table.AdjustedP.le(args.p_threshold) & table.log2FC.abs().ge(args.logfc_threshold)
                eligible.update(table.index[passed])
        means = analysis["values"].T.groupby(analysis["metadata"].Genotype, sort=False).mean().T
        means = means.reindex(columns=genotypes)
        means.columns = pandas.MultiIndex.from_product([[age], genotypes], names=["Age", "Genotype"])
        frames.append(means)
    means = pandas.concat(frames, axis=1)
    means = means.loc[means.index.isin(eligible)]
    means = means.loc[means.notna().all(axis=1) & means.std(axis=1, ddof=0).gt(0)]
    ranked = means.var(axis=1, ddof=0).sort_values(ascending=False, kind="stable").index
    means = means.loc[ranked[:args.top_n]]
    if means.empty:
        warnings.warn(f"No significant, varying features for heatmap: {', '.join(genotypes)}")
        return
    # Normalize across all displayed age/genotype means, so both blocks share a scale.
    zscores = means.sub(means.mean(axis=1), axis=0).div(means.std(axis=1, ddof=0), axis=0)
    names = labels.reindex(zscores.index).copy()
    duplicated = names.duplicated(keep=False)
    names.loc[duplicated] = [f"{label} [{feature}]" for feature, label in names.loc[duplicated].items()]
    from scipy.cluster.hierarchy import dendrogram, linkage

    tree = linkage(zscores.to_numpy(), method="average", metric="euclidean") if len(zscores) > 1 else None
    font = FontProperties(family="Arial", size=6)
    label_width = max(TextPath((0, 0), str(label), prop=font).get_extents().width for label in names) / 72
    # Change the display order only; retain the shared row selection and clustering.
    columns = pandas.MultiIndex.from_tuples([(age, genotype) for genotype in genotypes for age in analyses],
                                           names=["Age", "Genotype"])
    zscores = zscores.reindex(columns=columns)
    column_width = min(0.18,
                       (4.75 - label_width) / zscores.shape[1])
    if column_width < 0.17:
        raise ValueError("Heatmap labels are too long; shorten the feature labels before plotting.")
    heat_width = column_width * zscores.shape[1]
    content_width = 0.5 + heat_width + label_width + 0.25 + 1.0
    left = (6.5 - content_width) / 2
    heat_left = left + 0.5
    sidebar_left = (heat_left + heat_width + label_width + 0.25) / 6.5
    # Keep cell height consistent even when only a few features are displayed.
    height = len(zscores) * 0.13
    top_margin = 0.75 if len(analyses) > 1 else 0.55
    figure_height = max(2.9, height + top_margin + 0.45)
    fig = plt.figure(figsize=(6.5, figure_height))
    top = 1 - top_margin / figure_height
    bottom = top - height / figure_height
    tree_ax = fig.add_axes([left / 6.5, bottom, 0.4 / 6.5, top - bottom])
    if tree is not None:
        leaves = dendrogram(tree, orientation="left", no_labels=True, color_threshold=0,
                            above_threshold_color="0.3", ax=tree_ax)["leaves"]
        tree_ax.invert_yaxis()
        for collection in tree_ax.collections:
            collection.set_linewidth(0.5)
    else:
        leaves = [0]
    tree_ax.axis("off")
    legend_drop = 0.15 + 0.13 * (len(genotypes) + 1)
    color_top = min(0.64 * figure_height,
                    0.98 * figure_height - legend_drop - (0.57 if len(analyses) > 1 else 0.18))
    color_height = min(0.9, 0.22 * figure_height)
    color_ax = fig.add_axes([sidebar_left + 0.02, (color_top - color_height) / figure_height,
                             0.025, color_height / figure_height])
    limit = max(float(np.abs(zscores.to_numpy()).max()), 0.01)
    palette = dict(zip(genotypes, sns.color_palette("colorblind", n_colors=len(genotypes))))
    age_palette = {"6M": (0.0, 0.0, 0.0), "12M": (0.65, 0.65, 0.65)}
    page = zscores.iloc[leaves]
    ax = fig.add_axes([heat_left / 6.5, bottom, heat_width / 6.5, top - bottom])
    ticks = [age for age, genotype in columns] if len(analyses) > 1 else genotypes
    sns.heatmap(page, cmap="RdBu_r", vmin=-limit, vmax=limit, center=0,
                yticklabels=names.loc[page.index], xticklabels=ticks, ax=ax,
                cbar_ax=color_ax, cbar_kws={"label": "Row Z score"})
    boundaries = range(len(analyses), len(columns), len(analyses))
    for boundary in boundaries:
        ax.axvline(boundary, color="white", linewidth=2)
    ax.set(xlabel="", ylabel="")
    ax.yaxis.tick_right()
    ax.tick_params(length=0, pad=2)
    plt.setp(ax.get_xticklabels(), rotation=90)
    plt.setp(ax.get_yticklabels(), rotation=0)
    strips = [("Genotype", [palette[genotype] for age, genotype in columns])]
    if len(analyses) > 1:
        strips.append(("Age", [age_palette[age] for age, genotype in columns]))
    for index, (title, colors) in enumerate(reversed(strips)):
        strip = ax.inset_axes([0, 1.01 + index * 0.13 / height, 1, 0.10 / height])
        strip.imshow(np.asarray(colors).reshape(1, len(columns), 3), aspect="auto", interpolation="nearest")
        for boundary in boundaries:
            strip.axvline(boundary - 0.5, color="white", linewidth=2)
        strip.text(-0.02, 0.5, title, ha="right", va="center", fontweight="bold", transform=strip.transAxes)
        if title == "Genotype" and len(analyses) > 1:
            for group_index, genotype in enumerate(genotypes):
                center = group_index * len(analyses) + (len(analyses) - 1) / 2
                strip.text(center, 1.35, genotype, ha="left", va="bottom", rotation=45,
                           rotation_mode="anchor", transform=strip.get_xaxis_transform())
        strip.axis("off")
    legend = fig.legend(handles=[Patch(facecolor=palette[name], edgecolor="black", linewidth=0.5, label=name)
                                for name in genotypes],
                        title="Genotype", loc="upper left", bbox_to_anchor=(sidebar_left, 0.98),
                        frameon=False, alignment="left", handlelength=1.2, handletextpad=0.5, borderaxespad=0)
    legend.get_title().set_fontweight("bold")
    if len(analyses) > 1:
        age_legend = fig.legend(handles=[Patch(facecolor=color, edgecolor="black", linewidth=0.5, label=age)
                                        for age, color in age_palette.items()],
                                title="Age", loc="upper left",
                                bbox_to_anchor=(sidebar_left, 0.98 - legend_drop / figure_height),
                                frameon=False, alignment="left", handlelength=1.2, handletextpad=0.5, borderaxespad=0)
        age_legend.get_title().set_fontweight("bold")
    else:
        ax.set_title(next(iter(analyses)).replace("+", " + "), fontsize=6, fontweight="bold", pad=12)
    sns.despine(ax=ax, left=True, bottom=True)
    save_figure(fig, f"heatmap_{'_'.join(genotypes)}_{'_'.join(analyses)}", args)
    print(f"Heatmap {', '.join(genotypes)}: {len(eligible)} eligible features; {len(zscores)} displayed")


def save_results(results, args):
    """
    Save all feature-level results and one significant-count summary per contrast.
    Use the same adjusted-P and fold-change cutoffs as the volcano plots.
    """
    output = results.rename(columns={
        "log2FC": "logFC", "PValue": "P.Value", "AdjustedP": "adj.P.Val"})
    significant = output.Tested & output["adj.P.Val"].le(args.p_threshold) & output.logFC.abs().ge(args.logfc_threshold)
    output["Direction"] = np.select(
        [~output.Tested, significant & output.logFC.gt(0), significant & output.logFC.lt(0)],
        ["Not tested", "Up", "Down"], default="Not significant")
    output["Contrast"] = output.Treatment + "_vs_" + output.Control
    columns = ["logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "Direction", "Age", "Contrast",
               "N_Treatment", "N_Control", "Tested"]
    output.loc[:, columns].to_csv(os.path.join(args.output_dir, "differential_results.csv"), index_label="FeatureID")
    rows = []
    for (age, treatment), table in results.groupby(["Age", "Treatment"], sort=False):
        tested = table.loc[table.Tested]
        significant = tested.AdjustedP.le(args.p_threshold) & tested.log2FC.abs().ge(args.logfc_threshold)
        down = int((significant & tested.log2FC.lt(0)).sum())
        up = int((significant & tested.log2FC.gt(0)).sum())
        rows.append({"Contrast": f"{treatment}_vs_{args.control}", "Age": age,
                     "Down": down, "Up": up, "Total_Sig": down + up})
    pandas.DataFrame(rows).to_csv(os.path.join(args.output_dir, "significance_summary.csv"), index=False)


def parse_arguments():
    """
    Parse the inputs and a small set of plotting options.
    """
    parser = argparse.ArgumentParser(description="Plot separate 6M and 12M treatment-versus-Control analyses side by side; optionally pool ages.")
    parser.add_argument("input_file", help="Processed log2-abundance XLSX workbook.")
    parser.add_argument("--comparison", action="append", nargs="+", required=True, metavar="GENOTYPE")
    parser.add_argument("--combine_ages", action="store_true", help="Pool 6M and 12M into one analysis; default is a separate analysis per age.")
    parser.add_argument("--sheet", default=None, help="Optional abundance worksheet name; otherwise detected automatically.")
    parser.add_argument("--control", default="WT")
    parser.add_argument("--output_dir", default="plots")
    parser.add_argument("--output_suffix", type=str.lower, choices=["pdf", "png", "svg", "tiff"], default="pdf")
    parser.add_argument("--p_threshold", type=float, default=0.05, help="BH-adjusted P cutoff.")
    parser.add_argument("--logfc_threshold", type=float, default=0.5, help="Absolute log2 fold-change cutoff.")
    parser.add_argument("--top_n", type=int, default=40, help="Maximum eligible heatmap rows; figure height increases with row count.")
    parser.add_argument("--label_top", type=int, default=3, help="Label up to this many significant features per direction; 0 disables labels.")
    parser.add_argument("--save_results", action="store_true", help="Save combined feature results and a Down/Up/Total_Sig summary CSV.")
    parser.add_argument("--write_methods", action="store_true", help="Optionally save a short methods description.")
    args = parser.parse_args()
    if not np.isfinite(args.p_threshold) or not 0 < args.p_threshold < 1:
        parser.error("--p_threshold must be between zero and one.")
    if not np.isfinite(args.logfc_threshold) or args.logfc_threshold < 0 or args.top_n < 1:
        parser.error("--logfc_threshold must be finite and nonnegative; --top_n must be positive.")
    if args.label_top < 0:
        parser.error("--label_top must be nonnegative.")
    args.control = TREATMENT_LABELS.get(args.control, args.control)
    args.comparison = [[TREATMENT_LABELS.get(name, name) for name in group] for group in args.comparison]
    return args


def main():
    """
    Read abundances once, calculate Control comparisons, and save figures.
    """
    args = parse_arguments()
    values, metadata, labels = read_abundances(args.input_file, args.sheet)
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
    configure_plotting()
    os.makedirs(args.output_dir, exist_ok=True)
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
    for treatment in results:
        plot_volcano(analyses, treatment, args.control, args, labels)
    for group in args.comparison:
        plot_heatmap(analyses, labels, group, args)
    if args.save_results:
        save_results(pandas.concat(all_results), args)
    if args.write_methods:
        age_methods = ("6M and 12M were pooled within genotype; age was not adjusted for or tested."
                       if args.combine_ages else
                       "Separate models were fitted for 6M and 12M; each treatment was compared with same-age Control samples.")
        display_methods = ("Figures contain one pooled-age panel." if args.combine_ages else
                           "Volcanoes align 6M and 12M panels with shared limits. Heatmaps place adjacent 6M/12M mean columns within each genotype, with genotype/age strips, shared row order and a common color scale.")
        with open(os.path.join(args.output_dir, "methods.txt"), "w", encoding="utf-8") as output:
            output.write(f"Input: {os.path.abspath(args.input_file)}\n"
                         "Input values were treated as already log2-transformed/normalized. No additional imputation was performed.\n"
                         f"{age_methods} Samples were assumed independent.\n"
                         f"R {versions['R']}; limma {versions['limma']}. Model: ~0 + Genotype, fitted jointly to requested genotypes within each analysis.\n"
                         "limma lmFit, contrasts.fit and eBayes (trend=FALSE, robust=FALSE) produced two-sided moderated t tests.\n"
                         "Features required at least two finite observations in every modeled genotype; positive residual variance and residual degrees of freedom were required for moderation.\n"
                         "Benjamini-Hochberg correction was applied across all testable features separately for each treatment-versus-Control contrast within each age analysis (or the pooled analysis).\n"
                         f"Selection: adjusted P <= {args.p_threshold:g} and absolute log2 fold change >= {args.logfc_threshold:g}.\n"
                         f"Volcano labels show up to {args.label_top} significant features per direction, ranked by adjusted P, raw P, and absolute log2FC (descending for the last tie-breaker).\n"
                         "Heatmap candidates passed at least one treatment-versus-Control test within the requested set at either displayed age (or in the pooled analysis).\n"
                         f"Up to {args.top_n} candidates per heatmap were ranked by variance across all displayed age/genotype means. Row Z scores used population SD (ddof=0) across those means after averaging.\n"
                         "Genotype means weight available sample values equally within each analysis; in pooled mode, unequal age sample counts give unequal age weights.\n"
                         f"Rows with missing displayed means or zero variance were omitted from heatmaps. {display_methods}\n"
                         "Heatmap rows were clustered together using Euclidean distance and average linkage on row Z scores; genotype columns retained the specified order. No region groups were imposed.\n"
                         f"Contrasts: {', '.join(name + ' vs ' + args.control for name in results)}.\n"
                         "Figures use 6-point Arial and editable vectors or RGB raster output.\n")


if __name__ == "__main__":
    main()
