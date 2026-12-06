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
__version__ = "1.0.2"

# Version notes
__update_notes__ = """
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


def plot_volcano(result, treatment, control, args):
    """
    Plot every tested feature; positive fold changes indicate higher treatment abundance.
    """
    data = result.loc[result.Tested].copy()
    if data.empty:
        warnings.warn(f"No testable features for {treatment} vs {control}.")
        return
    significant = data.AdjustedP.le(args.p_threshold) & data.log2FC.abs().ge(args.logfc_threshold)
    data["Direction"] = np.where(significant & data.log2FC.gt(0), "Up",
                                  np.where(significant & data.log2FC.lt(0), "Down", "Not significant"))
    y = -np.log10(data.AdjustedP.clip(lower=np.finfo(float).tiny))
    palette = sns.color_palette("colorblind", 10)
    fig, ax = plt.subplots(figsize=(3.2, 2.7))
    fig.subplots_adjust(left=0.16, right=0.72, bottom=0.19, top=0.87)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")
    ax.set_box_aspect(1)
    for direction, color in [("Not significant", palette[7]), ("Down", palette[0]), ("Up", palette[1])]:
        selected = data.Direction.eq(direction)
        ax.scatter(data.loc[selected, "log2FC"], y.loc[selected], s=7, color=color, edgecolors="black", linewidths=0.3,
                   alpha=0.8, label=f"{'NS' if direction == 'Not significant' else direction} ({selected.sum()})")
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
    fig.text(0.16, 0.98, f"{treatment} vs {control}", va="top", fontweight="bold")
    fig.text(0.16, 0.93, "6M + 12M pooled", va="top")
    extent = max(data.log2FC.abs().max(), args.logfc_threshold, 0.5) * 1.1
    ax.set(xlim=(-extent, extent), ylim=(0, max(y.max(), -np.log10(args.p_threshold), 1) * 1.1))
    ax.set_xlabel("log2 fold change")
    ax.set_ylabel("-log10(adjusted P)")
    ax.tick_params(direction="out", width=0.5, length=2, pad=2)
    ax.grid(False)
    sns.despine(ax=ax, trim=False)
    save_figure(fig, f"volcano_{treatment}_vs_{control}", args)


def plot_heatmap(values, metadata, labels, results, genotypes, args):
    """
    Select the union of treatment-versus-Control hits, then plot genotype means as row Z scores.
    """
    conditions = [name for name in genotypes if name != args.control]
    eligible = set()
    for condition in conditions:
        table = results[condition]
        passed = table.AdjustedP.le(args.p_threshold) & table.log2FC.abs().ge(args.logfc_threshold)
        eligible.update(table.index[passed])
    ids = values.index[values.index.isin(eligible)]
    means = values.loc[ids].T.groupby(metadata.Genotype, sort=False).mean().T.reindex(columns=genotypes)
    row_sd = means.std(axis=1, ddof=0)
    means = means.loc[means.notna().all(axis=1) & row_sd.gt(0)]
    ranked = means.var(axis=1, ddof=0).sort_values(ascending=False, kind="stable").index
    means = means.loc[ranked[:args.top_n]]
    if means.empty:
        warnings.warn(f"No significant, varying features for heatmap: {', '.join(genotypes)}")
        return
    zscores = means.sub(means.mean(axis=1), axis=0).div(means.std(axis=1, ddof=0), axis=0)
    names = labels.reindex(zscores.index).copy()
    duplicated = names.duplicated(keep=False)
    names.loc[duplicated] = [f"{label} [{feature}]" for feature, label in names.loc[duplicated].items()]
    # Cluster all selected rows together; retain the requested genotype column order.
    from scipy.cluster.hierarchy import dendrogram, linkage

    tree = linkage(zscores.to_numpy(), method="average", metric="euclidean") if len(zscores) > 1 else None
    font = FontProperties(family="Arial", size=6)
    label_width = max(TextPath((0, 0), str(label), prop=font).get_extents().width for label in names) / 72
    heat_width = min(len(genotypes) * 0.45, 6.5 - 0.7 - label_width - 1.25)
    if heat_width < 1:
        raise ValueError("Heatmap labels are too long; shorten the feature labels before plotting.")
    # Keep the genotype columns narrow, as in the reference heatmap.
    content_width = 0.5 + heat_width + label_width + 0.25 + 1.0
    left = (6.5 - content_width) / 2
    heat_left = left + 0.5
    sidebar_left = (heat_left + heat_width + label_width + 0.25) / 6.5
    height = max(2, len(zscores) * 0.13)
    fig = plt.figure(figsize=(6.5, height + 0.9))
    bottom, top = 0.35 / (height + 0.9), (height + 0.35) / (height + 0.9)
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
    page = zscores.iloc[leaves]
    ax = fig.add_axes([heat_left / 6.5, bottom, heat_width / 6.5, top - bottom])
    color_ax = fig.add_axes([sidebar_left + 0.02, 0.42, 0.025, 0.22])
    limit = max(float(np.abs(zscores.to_numpy()).max()), 0.01)
    sns.heatmap(page, cmap="RdBu_r", vmin=-limit, vmax=limit, center=0,
                yticklabels=names.loc[page.index], xticklabels=genotypes, ax=ax,
                cbar_ax=color_ax, cbar_kws={"label": "Row Z score"})
    for boundary in range(1, len(genotypes)):
        ax.axvline(boundary, color="white", linewidth=2)
    ax.set(xlabel="", ylabel="")
    ax.yaxis.tick_right()
    ax.tick_params(length=0, pad=2)
    plt.setp(ax.get_xticklabels(), rotation=0)
    plt.setp(ax.get_yticklabels(), rotation=0)
    palette = sns.color_palette("colorblind", n_colors=len(genotypes))
    strip = ax.inset_axes([0, 1.01, 1, 0.10 / height])
    strip.imshow(np.asarray(palette).reshape(1, len(genotypes), 3), aspect="auto", interpolation="nearest")
    for boundary in range(1, len(genotypes)):
        strip.axvline(boundary - 0.5, color="white", linewidth=2)
    strip.axis("off")
    legend = fig.legend(handles=[Patch(facecolor=color, edgecolor="black", linewidth=0.5, label=name)
                                for name, color in zip(genotypes, palette)],
                        title="Genotype", loc="upper left", bbox_to_anchor=(sidebar_left, 0.98),
                        frameon=False, alignment="left", handlelength=1.2, handletextpad=0.5, borderaxespad=0)
    legend.get_title().set_fontweight("bold")
    fig.text(heat_left / 6.5, 1 - 0.13 / (height + 0.9), "6M + 12M pooled genotype means",
             fontweight="bold", va="top")
    sns.despine(ax=ax, left=True, bottom=True)
    save_figure(fig, f"heatmap_{'_'.join(genotypes)}", args)
    print(f"Heatmap {', '.join(genotypes)}: {len(eligible)} eligible features; {len(zscores)} displayed")


def save_results(results, args):
    """
    Save all feature-level results and one significant-count summary per contrast.
    Use the same adjusted-P and fold-change cutoffs as the volcano plots.
    """
    pandas.concat(results.values()).to_csv(os.path.join(args.output_dir, "differential_results.csv"), index_label="FeatureID")
    rows = []
    for treatment, table in results.items():
        tested = table.loc[table.Tested]
        significant = tested.AdjustedP.le(args.p_threshold) & tested.log2FC.abs().ge(args.logfc_threshold)
        down = int((significant & tested.log2FC.lt(0)).sum())
        up = int((significant & tested.log2FC.gt(0)).sum())
        rows.append({"Contrast": f"{treatment}_vs_{args.control}", "Age": "6M+12M pooled",
                     "Down": down, "Up": up, "Total_Sig": down + up})
    pandas.DataFrame(rows).to_csv(os.path.join(args.output_dir, "significance_summary.csv"), index=False)


def parse_arguments():
    """
    Parse the inputs and a small set of plotting options.
    """
    parser = argparse.ArgumentParser(description="Plot pooled-age treatment-versus-Control tests from processed log2 abundances.")
    parser.add_argument("input_file", help="Processed log2-abundance XLSX workbook.")
    parser.add_argument("--comparison", action="append", nargs="+", required=True, metavar="GENOTYPE")
    parser.add_argument("--sheet", default=None, help="Optional abundance worksheet name; otherwise detected automatically.")
    parser.add_argument("--control", default="WT")
    parser.add_argument("--output_dir", default="plots")
    parser.add_argument("--output_suffix", type=str.lower, choices=["pdf", "png", "svg", "tiff"], default="pdf")
    parser.add_argument("--p_threshold", type=float, default=0.05, help="BH-adjusted P cutoff.")
    parser.add_argument("--logfc_threshold", type=float, default=0.5, help="Absolute log2 fold-change cutoff.")
    parser.add_argument("--top_n", type=int, default=40, help="Maximum eligible heatmap rows; figure height increases with row count.")
    parser.add_argument("--save_results", action="store_true", help="Save combined feature results and a Down/Up/Total_Sig summary CSV.")
    parser.add_argument("--write_methods", action="store_true", help="Optionally save a short methods description.")
    args = parser.parse_args()
    if not np.isfinite(args.p_threshold) or not 0 < args.p_threshold < 1:
        parser.error("--p_threshold must be between zero and one.")
    if not np.isfinite(args.logfc_threshold) or args.logfc_threshold < 0 or args.top_n < 1:
        parser.error("--logfc_threshold must be finite and nonnegative; --top_n must be positive.")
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
    results, versions = run_limma(values, metadata, genotypes, args.control)
    configure_plotting()
    os.makedirs(args.output_dir, exist_ok=True)
    for treatment, result in results.items():
        print(f"{treatment} vs {args.control}: {result.Tested.sum()} features tested")
        plot_volcano(result, treatment, args.control, args)
    for group in args.comparison:
        plot_heatmap(values, metadata, labels, results, group, args)
    if args.save_results:
        save_results(results, args)
    if args.write_methods:
        with open(os.path.join(args.output_dir, "methods.txt"), "w", encoding="utf-8") as output:
            output.write(f"Input: {os.path.abspath(args.input_file)}\n"
                         "Input values were treated as already log2-transformed/normalized. No additional imputation was performed.\n"
                         "6M and 12M were pooled within genotype; age was not adjusted for or tested. Samples were assumed independent.\n"
                         f"R {versions['R']}; limma {versions['limma']}. Model: ~0 + Genotype, fitted jointly to requested genotypes.\n"
                         "limma lmFit, contrasts.fit and eBayes (trend=FALSE, robust=FALSE) produced two-sided moderated t tests.\n"
                         "Features required at least two finite observations in every modeled genotype; positive residual variance and residual degrees of freedom were required for moderation.\n"
                         "Benjamini-Hochberg correction was applied across all testable features separately for each treatment-versus-Control comparison.\n"
                         f"Selection: adjusted P <= {args.p_threshold:g} and absolute log2 fold change >= {args.logfc_threshold:g}.\n"
                         "Heatmap candidates passed at least one treatment-versus-Control test within the requested set.\n"
                         f"Up to {args.top_n} candidates were ranked by variance across pooled genotype means. Row Z scores used population SD (ddof=0) after averaging.\n"
                         "These pooled means weight available sample values equally; unequal age sample counts give unequal age weights.\n"
                         "Rows with missing genotype means or zero variance were omitted from heatmaps.\n"
                         "Heatmap rows were clustered together using Euclidean distance and average linkage on row Z scores; genotype columns retained the specified order. No region groups were imposed.\n"
                         f"Contrasts: {', '.join(name + ' vs ' + args.control for name in results)}.\n"
                         "Figures use 6-point Arial and editable vectors or RGB raster output.\n")


if __name__ == "__main__":
    main()
