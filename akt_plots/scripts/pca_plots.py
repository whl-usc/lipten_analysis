#!/usr/bin/env python3

"""
Contact:    wlee9829@gmail.com
Date:       2026_12_05
Python:     python3.10
Script:     pca_plots.py

Construct comparison-specific PCA plots of input proteomics data.
"""

################################################################################
# Script version
__version__ = "1.0.0"

# Version notes
__update_notes__ = """
1.0.0
    - Read protein/phosphosite worksheets and parse sample group, age and replicate.
    - Fit standardized full-SVD PCA separately for each requested comparison.
    - Generate publication figures and optionally export sample scores and methods.
"""
################################################################################
# Import packages

import argparse
from io import BytesIO
import os
import matplotlib.pyplot as plt
import pandas
import numpy as np
import re
import seaborn as sns
import sys
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from PIL import Image


################################################################################
# Function blocks
def configure_plotting():
    """
    Set publication figure defaults at the final exported size.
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


def read_csv(file_path, sheet=None):
    """
    Read an Excel file and return a pandas DataFrame.
    
    Parameters:
        file_path (str): Path to the Excel file.

    Returns:
        pandas.DataFrame: DataFrame containing the Excel data.
    """
    try:
        with pandas.ExcelFile(file_path) as workbook:
            if sheet is None:
                preferred = [name for name in ["Abundances", "Input_Matrix_Imputed"] if name in workbook.sheet_names]
                if len(preferred) == 1:
                    sheet = preferred[0]
                elif len(workbook.sheet_names) == 1:
                    sheet = workbook.sheet_names[0]
                else:
                    raise ValueError("Specify --sheet; multiple possible worksheets were found.")
            return pandas.read_excel(workbook, sheet_name=sheet)

    except Exception as e:
        print(f"Error reading {file_path}: {e}")
        sys.exit(1)

TREATMENT_LABELS = {
    "WT": "Control",
    "Lipten": "LiPten",
    "LiptenA1": "LiPtenA1",
    "LiptenA2": "LiPtenA2",
}


def get_sample_metadata(df):
    """
    Identify sample columns and extract treatment, age, and replicate labels.
    """
    # Parse the final age and replicate fields; preserve separators in treatment names.
    # Both separators within an individual header must match.
    pattern = re.compile(
        r"(?P<Treatment>.+)(?P<Separator>[-_])(?P<Age>6M|12M)"
        r"(?P=Separator)(?P<Replicate>\d+)"
    )
    sample_columns = []
    sample_metadata = []
    for col in df.columns:
        match = pattern.fullmatch(str(col))
        if match:
            sample_columns.append(col)
            sample_metadata.append(match.group("Treatment", "Age", "Replicate"))

    if len(sample_columns) < 3:
        raise ValueError("Could not identify enough sample columns. Expected headers such as "
                         "Treatment-6M-1, Treatment-12M-1, Treatment_6M_1, or Treatment_12M_1.")

    metadata = pandas.DataFrame(
        sample_metadata,
        columns=["Treatment", "Age", "Replicate"],
        index=sample_columns,
    )
    metadata["Treatment"] = metadata["Treatment"].replace(TREATMENT_LABELS)
    return metadata


def get_comparisons(df, requested_comparisons=None):
    """
    Resolve command-line treatment selections and create safe output names.
    """
    metadata = get_sample_metadata(df)
    available = metadata["Treatment"].drop_duplicates().tolist()
    if requested_comparisons is None:
        requested_comparisons = [available]

    comparisons = []
    used_names = set()
    for requested in requested_comparisons:
        treatments = tuple(TREATMENT_LABELS.get(treatment, treatment) for treatment in requested)
        if not treatments:
            raise ValueError("Each comparison must contain at least one treatment.")
        if len(set(treatments)) != len(treatments):
            raise ValueError("A treatment is repeated within a comparison after label conversion: "
                             + ", ".join(treatments))
        missing = set(treatments) - set(available)
        if missing:
            raise ValueError(f"Unknown treatments: {', '.join(sorted(missing))}. "
                             f"Available treatments: {', '.join(available)}")

        # Keep filenames inside the output directory even for unusual group names.
        base_name = re.sub(r"[^A-Za-z0-9._-]+", "_", "_".join(treatments)).strip("._-")
        base_name = base_name or "comparison"
        comparison_name = base_name
        suffix = 2
        while comparison_name in used_names:
            comparison_name = f"{base_name}_{suffix}"
            suffix += 1
        used_names.add(comparison_name)
        comparisons.append((comparison_name, treatments))

    # Validate every selection before any comparison output is written.
    for comparison_name, treatments in comparisons:
        if metadata["Treatment"].isin(treatments).sum() < 3:
            raise ValueError(f"Not enough samples in comparison {comparison_name}; at least 3 are required.")
    return comparisons


def calculate_pca(df, treatments):
    """
    Calculate PCA using only the requested treatments.
    """
    metadata = get_sample_metadata(df)

    # Select the comparison before filtering proteins or calculating PCA.
    missing = set(treatments) - set(metadata["Treatment"])
    if missing:
        raise ValueError(f"Missing requested treatments: {', '.join(sorted(missing))}")

    metadata = metadata.loc[metadata["Treatment"].isin(treatments)].copy()
    sample_columns = metadata.index.tolist()
    if len(sample_columns) < 3:
        raise ValueError("Not enough samples in this comparison for PCA.")

    abundances = (
        df[sample_columns]
        .apply(pandas.to_numeric, errors="raise")
        .replace([np.inf, -np.inf], np.nan)
    )

    # Use proteins observed in every sample within this comparison.
    # Existing imputed values remain part of the supplied dataset.
    abundances = abundances.dropna(axis=0)
    abundances = abundances.loc[abundances.var(axis=1) > 0]

    if len(abundances) < 2:
        raise ValueError("Not enough complete, varying proteins for PCA.")

    # Rows = samples; columns = proteins.
    # Data are already log-transformed and normalized.
    X = abundances.T

    # Standardize each protein across samples within this comparison.
    # Normalized log abundances still have different protein variances.
    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)

    pca = PCA(n_components=2, svd_solver="full")
    scores = pca.fit_transform(X_scaled)

    plot_data = metadata.copy()
    plot_data["PC1"] = scores[:, 0]
    plot_data["PC2"] = scores[:, 1]

    explained = pca.explained_variance_ratio_ * 100
    print(f"PCA: {X.shape[0]} samples, {X.shape[1]} proteins")
    print(f"PC1: {explained[0]:.2f}%; PC2: {explained[1]:.2f}%")

    return plot_data, pca


def plot_pca(df, output_dir, treatments, comparison_name, output_suffix="pdf",
             write_methods=False, figure_width=3.2, dpi=1000, save_results=False):
    """
    Calculate and plot PCA separately for one treatment comparison.
    """
    print(f"Comparison: {', '.join(treatments)}")
    plot_data, pca = calculate_pca(df, treatments)

    # Determine axis limits using only this comparison's PCA scores.
    axis_limits = {}
    for component in ["PC1", "PC2"]:
        lower = plot_data[component].min()
        upper = plot_data[component].max()
        padding = (upper - lower) * 0.08 if upper > lower else 1.0
        axis_limits[component] = (lower - padding, upper + padding)

    # Final figure width includes the plotting area and both legends.
    fig, ax = plt.subplots(figsize=(figure_width, figure_width * 2.7 / 3.2))
    fig.subplots_adjust(left=0.16, right=0.76, bottom=0.19, top=0.94)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")
    ax.set_box_aspect(1)

    # Generate treatment colors directly from Seaborn's colorblind palette.
    treatment_colors = sns.color_palette("colorblind", n_colors=len(treatments))

    sns.scatterplot(
        data=plot_data,
        x="PC1",
        y="PC2",
        hue="Treatment",
        style="Age",
        style_order=["6M", "12M"],
        markers={"6M": "o", "12M": "^"},
        hue_order=list(treatments),
        palette=treatment_colors,
        s=16,
        linewidth=0.5,
        alpha=1.0,
        legend=False,
        edgecolor="black",
        ax=ax,
    )

    explained = pca.explained_variance_ratio_ * 100
    ax.set_xlabel(f"PC1 ({explained[0]:.1f}%)", fontsize=6, fontweight="bold")
    ax.set_ylabel(f"PC2 ({explained[1]:.1f}%)", fontsize=6, fontweight="bold")
    ax.set_xlim(axis_limits["PC1"])
    ax.set_ylim(axis_limits["PC2"])
    ax.tick_params(axis="both", labelsize=6, direction="out", width=0.5, length=2, pad=2)
    ax.grid(False)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_color("black")
        spine.set_linewidth(0.5)
    sns.despine(ax=ax, top=True, right=True, trim=False)

    # Show genotype colors and age symbols in separate legends.
    genotype_handles = [
        Patch(facecolor=color, edgecolor="black", linewidth=0.5, label=treatment)
        for treatment, color in zip(treatments, treatment_colors)
    ]
    genotype_legend = ax.legend(
        handles=genotype_handles,
        title="Genotype",
        bbox_to_anchor=(1.03, 1),
        loc="upper left",
        frameon=False,
        fontsize=6,
        title_fontsize=6,
        alignment="left",
        handlelength=1.2,
        handletextpad=0.5,
        borderaxespad=0,
    )
    genotype_legend.get_title().set_fontweight("bold")
    ax.add_artist(genotype_legend)

    age_handles = [
        Line2D([], [], linestyle="None", marker=marker, markersize=4, markeredgewidth=0.5,
               markerfacecolor="#B3B3B3", markeredgecolor="black", label=age)
        for age, marker in [("6", "o"), ("12", "^")]
    ]
    age_legend = ax.legend(
        handles=age_handles,
        title="Age (months)",
        bbox_to_anchor=(1.03, 0.48),
        loc="upper left",
        frameon=False,
        fontsize=6,
        title_fontsize=6,
        alignment="left",
        handlelength=1.2,
        handletextpad=0.5,
        borderaxespad=0,
    )
    age_legend.get_title().set_fontweight("bold")

    plot_dir = os.path.join(output_dir, "plots")
    result_dir = os.path.join(output_dir, "results")
    os.makedirs(plot_dir, exist_ok=True)
    save_figure(fig, plot_dir, comparison_name, output_suffix, dpi)
    if save_results or write_methods:
        os.makedirs(result_dir, exist_ok=True)
    if save_results:
        plot_data.to_csv(
            os.path.join(result_dir, f"proteomics_pca_{comparison_name}_scores.csv"),
            index_label="Sample",
        )
    if write_methods:
        write_figure_notes(plot_data, pca, treatments, comparison_name, result_dir,
                           figure_width, output_suffix, dpi)
    plt.close(fig)

    print(f"{comparison_name}: {len(plot_data)} samples plotted")

    return plot_data

def save_figure(fig, output_dir, comparison_name, output_suffix, dpi):
    """
    Save one selected format, preserving physical size and RGB raster output.
    """
    output_path = os.path.join(output_dir, f"proteomics_pca_{comparison_name}.{output_suffix}")
    # Keep exact physical dimensions; bbox_inches="tight" changes figure size.
    if output_suffix in ["pdf", "svg"]:
        fig.savefig(output_path, format=output_suffix, facecolor="white")
    else:
        # Render raster figures at the requested DPI, then save without an alpha channel.
        with BytesIO() as buffer:
            fig.savefig(buffer, format="png", dpi=dpi, facecolor="white")
            buffer.seek(0)
            with Image.open(buffer) as image:
                rgb_image = image.convert("RGB")
                if output_suffix == "tiff":
                    rgb_image.save(output_path, format="TIFF", dpi=(dpi, dpi),
                                   compression="tiff_lzw")
                else:
                    rgb_image.save(output_path, format="PNG", dpi=(dpi, dpi))


def write_figure_notes(plot_data, pca, treatments, comparison_name, output_dir,
                       figure_width, output_suffix, dpi):
    """
    Save figure legend and methods details in the results folder.
    """
    explained = pca.explained_variance_ratio_ * 100
    counts = plot_data.groupby(["Treatment", "Age"]).size()
    count_lines = []
    for treatment in treatments:
        for age in ["6M", "12M"]:
            count_lines.append(f"{treatment}, {age}: n={counts.get((treatment, age), 0)} samples")

    notes = [
        "FIGURE LEGEND",
        f"PCA of proteomic abundances: {', '.join(treatments)}.",
        "Each point represents one input sample. Color indicates genotype; circles indicate "
        "6 months and triangles indicate 12 months. WT is labeled Control.",
        f"PC1 explains {explained[0]:.2f}% and PC2 explains {explained[1]:.2f}% of variance.",
        f"The analysis includes {len(plot_data)} samples and {pca.n_features_in_} proteins.",
        *count_lines,
        "PCA is exploratory. No hypothesis tests, P values, confidence intervals, "
        "or significance claims are computed by this script.",
        "",
        "METHODS",
        "Samples are selected separately for each treatment comparison before preprocessing. "
        "Input abundances are treated as already log-transformed and normalized; "
        "the script applies no additional log transformation or abundance normalization.",
        "Nonfinite abundances are treated as missing. Proteins missing in any selected sample "
        "or with zero variance across the selected samples are excluded. Existing imputed "
        "values in the supplied workbook are retained; no additional imputation is performed.",
        "Each retained protein is centered and scaled to unit population standard deviation "
        "across the selected samples using StandardScaler. PCA is fitted with samples as rows "
        "and proteins as columns, using two components and the full SVD solver. "
        "Each comparison has its own PCA model and explained variance percentages.",
        "",
        "FIGURE PREPARATION",
        f"Figure size: {figure_width:.4g} x {figure_width * 2.7 / 3.2:.4g} inches, "
        "including legends. Arial, 6-point text, with bold axis titles and legend headers "
        "and regular tick labels and legend entries; 0.5-point lines. "
        "Colors are generated from Seaborn's colorblind palette. "
        "Top and right spines are removed; left and bottom axes and ticks are retained.",
        f"Selected output format: {output_suffix.upper()}. "
        + (f"RGB raster artwork rendered at {dpi} dpi. TIFF uses lossless LZW compression. "
           if output_suffix in ["png", "tiff"] else
           "Editable vector artwork; PDF embeds TrueType fonts and SVG retains text. ")
        + "Keep the original workbook and any exported score CSV files as source data.",
    ]
    with open(os.path.join(output_dir, f"proteomics_pca_{comparison_name}_legend_methods.txt"),
              "w", encoding="utf-8") as output_file:
        output_file.write("\n".join(notes) + "\n")

def parse_arguments():
    """
    Parse command-line arguments.
    
    Returns:
        argparse.Namespace: Parsed command-line arguments.
    """
    parser = argparse.ArgumentParser(description="Construct comparison-specific PCA plots of input proteomics data.")
    parser.add_argument("input_file", type=str, help="Path to the input Excel file containing proteomics data.")
    parser.add_argument("--sheet", default=None, help="Optional worksheet name; otherwise detected automatically.")
    parser.add_argument("--comparison", action="append", nargs="+", metavar="TREATMENT",
                        help="Treatments for one PCA; repeat this option for additional comparisons. "
                             "Accepts raw or display labels, such as WT or Control. "
                             "If omitted, use all detected treatments in one PCA.")
    parser.add_argument("--output_dir", type=str, default="output", help="Output root; figures go in plots/ and optional tables/methods in results/.")
    parser.add_argument("--output_suffix", type=str.lower, default="pdf",
                        choices=["pdf", "png", "svg", "tiff"],
                        help="Figure file format (default: pdf).")
    parser.add_argument("--write_methods", action="store_true",
                        help="Write a companion figure legend and methods text file for each comparison.")
    parser.add_argument("--save_results", action="store_true", help="Save a per-sample PCA score CSV for each comparison.")
    parser.add_argument("--figure_width", type=float, default=3.2,
                        help="Final figure width in inches, including legends (default: 3.2).")
    parser.add_argument("--dpi", type=int, default=1000,
                        help="Raster resolution for PNG/TIFF; does not affect PDF/SVG (default: 1000).")
    args = parser.parse_args()
    if not np.isfinite(args.figure_width) or args.figure_width <= 0:
        parser.error("--figure_width must be a positive, finite number.")
    if args.dpi <= 0:
        parser.error("--dpi must be a positive integer.")
    return args

def main():
    """
    Main function to execute the script.
    """
    args = parse_arguments()
    configure_plotting()
    print(f"Running {os.path.basename(__file__)} version {__version__}")
    # Read the input Excel file
    df = read_csv(args.input_file, args.sheet)
    # Resolve and validate all comparisons before creating output files.
    comparisons = get_comparisons(df, args.comparison)
    # Create output directory if it doesn't exist
    os.makedirs(args.output_dir, exist_ok=True)
    
    # Calculate and plot PCA independently for each requested comparison.
    for comparison_name, treatments in comparisons:
        plot_pca(df, args.output_dir, treatments, comparison_name,
                 output_suffix=args.output_suffix, write_methods=args.write_methods,
                 figure_width=args.figure_width, dpi=args.dpi, save_results=args.save_results)

if __name__ == "__main__":
    main()
