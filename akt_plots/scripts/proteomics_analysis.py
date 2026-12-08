#!/usr/bin/env python3

"""
Contact:    wlee9829@gmail.com
Date:       2026_12_05
Python:     python3.10
Script:     proteomics_analysis.py

Run comparison-specific PCA, limma volcanoes and individual-sample heatmaps.
"""

################################################################################
# Script version
__version__ = "1.0.0"

# Version notes
__update_notes__ = """
1.0.0
    - Run PCA and limma analyses from one processed abundance workbook.
    - Support modular comparisons and optional age-specific unique protein sets.
    - Organize figures, optional results and methods under one output root.
"""
################################################################################
# Import packages

import argparse
import importlib.util
import math
import os
import shutil
import subprocess
import sys


################################################################################
# Function blocks
DEFAULT_COMPARISONS = [
    ["Control", "LiPten", "LiPtenA1", "LiPtenA2"],
    ["Control", "LiA1", "LiA2"],
]


def parse_arguments():
    """
    Parse shared inputs for the PCA and abundance plotting scripts.
    """
    parser = argparse.ArgumentParser(description="Run PCA, Control-relative volcanoes and heatmaps from processed log2 abundances.")
    parser.add_argument("input_file", help="Processed log2-abundance XLSX workbook.")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    parser.add_argument("--comparison", action="append", nargs="+", metavar="GENOTYPE",
                        help="Repeat for each PCA/heatmap group; default: Control/LiPten/LiPtenA1/LiPtenA2 and Control/LiA1/LiA2.")
    parser.add_argument("--unique_comparison", nargs=3, metavar=("REFERENCE", "TREATMENT1", "TREATMENT2"),
                        help="Optionally add four unique Up/Down heatmaps.")
    parser.add_argument("--unique_age", type=str.upper, choices=["6M", "12M"])
    parser.add_argument("--sheet", help="Optional worksheet override; otherwise detected automatically.")
    parser.add_argument("--control", default="WT")
    parser.add_argument("--output_dir", default="output")
    parser.add_argument("--output_suffix", type=str.lower, choices=["pdf", "png", "svg", "tiff"], default="pdf")
    parser.add_argument("--combine_ages", action="store_true", help="Pool ages for differential testing; PCA always includes both ages.")
    parser.add_argument("--p_threshold", type=float, default=0.05, help="Protein/site BH-adjusted P cutoff.")
    parser.add_argument("--logfc_threshold", type=float, default=0.5)
    parser.add_argument("--top_n", type=int, help="Explicit heatmap row limit; default: 40 standard, all eligible unique rows.")
    parser.add_argument("--label_top", type=int, default=3, help="Maximum volcano labels in total per age panel; 0 disables labels.")
    parser.add_argument("--save_results", action="store_true", help="Save PCA scores, limma results and count summaries.")
    parser.add_argument("--write_methods", action="store_true", help="Save PCA and differential-analysis methods.")
    args = parser.parse_args()
    if not os.path.isfile(args.input_file):
        parser.error(f"Input workbook not found: {args.input_file}")
    if bool(args.unique_comparison) != bool(args.unique_age):
        parser.error("--unique_comparison and --unique_age must be supplied together.")
    if not math.isfinite(args.p_threshold) or not 0 < args.p_threshold < 1:
        parser.error("--p_threshold must be between zero and one.")
    if not math.isfinite(args.logfc_threshold) or args.logfc_threshold < 0:
        parser.error("--logfc_threshold must be finite and nonnegative.")
    if args.label_top < 0 or (args.top_n is not None and args.top_n < 1):
        parser.error("--label_top must be nonnegative; --top_n must be positive.")
    args.comparison = args.comparison or DEFAULT_COMPARISONS
    return args


def check_dependencies(folder):
    """
    Check required scripts, Python packages and R/limma before creating output.
    """
    for name in ["pca_plots.py", "abundance_plots.py", "limma_analysis.R"]:
        if not os.path.isfile(os.path.join(folder, name)):
            raise RuntimeError(f"Keep {name} beside proteomics_analysis.py.")
    packages = ["numpy", "pandas", "scipy", "sklearn", "matplotlib", "seaborn", "openpyxl", "PIL"]
    missing = [name for name in packages if importlib.util.find_spec(name) is None]
    if missing:
        raise RuntimeError(f"Missing Python dependencies: {', '.join(missing)}. Install requirements.txt with this Python environment.")
    rscript = shutil.which("Rscript")
    if rscript is None:
        raise RuntimeError("Rscript was not found. Install R and Bioconductor limma; see README.md.")
    result = subprocess.run([rscript, "-e", 'if (!requireNamespace("limma", quietly=TRUE)) stop("limma is missing; install it in R with BiocManager. See README.md.")'],
                            capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(result.stderr.strip() or result.stdout.strip())


def build_commands(args, folder):
    """
    Forward shared selections and keep age pooling restricted to limma testing.
    """
    shared = [args.input_file, "--output_dir", args.output_dir, "--output_suffix", args.output_suffix]
    for group in args.comparison:
        shared.extend(["--comparison", *group])
    if args.sheet:
        shared.extend(["--sheet", args.sheet])
    for flag in ["save_results", "write_methods"]:
        if getattr(args, flag):
            shared.append(f"--{flag}")
    pca = [sys.executable, os.path.join(folder, "pca_plots.py"), *shared]
    abundance = [sys.executable, os.path.join(folder, "abundance_plots.py"), *shared,
                 "--control", args.control, "--p_threshold", str(args.p_threshold),
                 "--logfc_threshold", str(args.logfc_threshold), "--label_top", str(args.label_top)]
    if args.combine_ages:
        abundance.append("--combine_ages")
    if args.top_n is not None:
        abundance.extend(["--top_n", str(args.top_n)])
    if args.unique_comparison:
        abundance.extend(["--unique_comparison", *args.unique_comparison, "--unique_age", args.unique_age])
    return pca, abundance


def main():
    """
    Run both scripts using the same Python environment and output root.
    """
    args = parse_arguments()
    folder = os.path.dirname(os.path.abspath(__file__))
    check_dependencies(folder)
    for command in build_commands(args, folder):
        print(f"Running {os.path.basename(command[1])}", flush=True)
        subprocess.run(command, check=True)
    print(f"Analysis complete: {os.path.abspath(args.output_dir)}")


if __name__ == "__main__":
    try:
        main()
    except (RuntimeError, ValueError) as error:
        print(f"Error: {error}", file=sys.stderr)
        sys.exit(1)
    except subprocess.CalledProcessError as error:
        sys.exit(error.returncode)
