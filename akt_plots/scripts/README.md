# Proteomics analysis

Version 1.0.0. Comparison-specific PCA, limma volcano plots and individual-sample heatmaps from one processed log2-abundance workbook. Use the same workflow for global proteins or phosphosites, running each workbook separately.

## Package files

| File | Purpose |
| --- | --- |
| `proteomics_analysis.py` | Run the complete workflow with one command |
| `pca_plots.py` | Run PCA independently, if desired |
| `abundance_plots.py` | Run volcanoes, standard heatmaps and optional unique-protein heatmaps |
| `limma_analysis.R` | R/limma helper called automatically by Python |
| `requirements.txt` | Shared Python dependencies, including scikit-learn for PCA |
| `abundance_plots_README.md` | Detailed differential-analysis methods, figures, options and result columns |

Keep these files together. The package contains scripts and documentation; supply your original workbooks separately. Relative paths are resolved from the directory where you run the command.

## Install once

Use Python 3.10 or later. In Terminal:

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
```

Install R, then install limma from an R session:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("limma")
```

`Rscript` must be available on your command path. Arial must be installed for the established figure typography. The launcher checks the scripts, Python dependencies and R/limma before starting.

## Complete global-proteomics run

Run from a working directory containing the scripts and your `global/` and `phospho/` data folders, or adjust the paths:

```bash
python3 proteomics_analysis.py global/globalproteomics.xlsx \
    --unique_comparison LiPten LiPtenA1 LiPtenA2 \
    --unique_age 12M \
    --output_dir global/analysis \
    --output_suffix pdf \
    --label_top 8 \
    --save_results \
    --write_methods
```

The launcher uses these two comparison sets by default:

1. Control, LiPten, LiPtenA1, LiPtenA2.
2. Control, LiA1, LiA2.

This produces two independent PCA plots, five treatment-versus-Control volcano figures with paired 6M/12M panels, two standard heatmaps, and up to four 12M unique-protein heatmaps. Heatmaps without eligible rows are skipped with a warning. PCA includes 6M and 12M samples together within each comparison; differential testing is separate for each age by default.

`--label_top 8` means up to eight significant labels total per volcano age panel across Up and Down combined. Text that cannot fit without overlap is omitted with a warning. Default is three total labels per panel; zero disables them.

Omit `--unique_comparison` and `--unique_age` together when only the standard PCA/volcano/heatmap analyses are needed. The unique-set flags always use a separate fit restricted to the specified age.

## Complete phosphoproteomics run

```bash
python3 proteomics_analysis.py phospho/phosphoproteomics.xlsx \
    --unique_comparison LiPten LiPtenA1 LiPtenA2 \
    --unique_age 12M \
    --output_dir phospho/analysis \
    --output_suffix pdf \
    --label_top 8 \
    --save_results \
    --write_methods
```

This retains phosphosites as distinct features. Unique sets and result counts refer to sites for this workbook. Omit the unique flags if that analysis is only required for global proteins.

## Inputs and analysis behavior

- Supply already normalized/log2-transformed sample abundances. No new log transformation, normalization or imputation is applied. Source-imputed values remain.
- The `Abundances` or `Input_Matrix_Imputed` sheet is detected automatically. A single-sheet workbook is accepted. For multiple other sheets, specify `--sheet NAME`; both analyses use the same sheet.
- Sample headers accept `WT-6M-1` or `WT_12M_1`. Both separators within one header must match. WT is displayed as Control, and Lipten aliases are standardized to LiPten.
- The standard differential analysis requires both ages for every requested genotype. Unique identifiers are required: phosphosite/site ID, Protein.Names, Protein.Group, Genes or gene, in that priority order.
- PCA selects samples and filters incomplete/nonvarying features separately per comparison, standardizes features using population SD, then performs full-SVD PCA. It retains library axis orientations. PCA scores across different fits are not common coordinates.
- limma fits `~0 + Genotype` jointly to the requested genotypes within each age; treatment-minus-Control contrasts use moderated t tests and BH correction per contrast/age. Defaults are adjusted P ≤ 0.05 and absolute log2FC ≥ 0.5. Samples are assumed independent.
- `--combine_ages` pools ages for standard differential testing without age adjustment. PCA already includes both ages, and heatmaps retain individual samples. Unique sets remain restricted to `--unique_age`.
- Standard heatmaps show individual samples ordered by genotype, age and numeric replicate. Rows are the 40 most variable complete/nonconstant features passing at least one displayed contrast. Row Z scores use population SD; rows use Euclidean/average-linkage clustering. Samples are not clustered or averaged.
- Unique Up/Down lists require DE in one treatment-versus-reference contrast and testable, non-DE results in the other contrast, in either direction. The default model/heatmap includes Control for context. These threshold-defined lists do not directly test whether the two treatment effects differ.
- Unique heatmaps show all complete/nonconstant eligible rows by default, in a single figure whose height grows with row count. They retain the genotype strip and comparison/age title, with no age strip. `--top_n N` explicitly limits both standard and unique heatmaps.

PCA and limma have different purposes and feature filters. Their retained feature counts need not match. For full statistical definitions and output schemas, see [abundance_plots_README.md](abundance_plots_README.md).

## Custom comparisons

Repeat `--comparison` to replace the two default sets. Each set must include your Control and at least one distinct treatment:

```bash
python3 proteomics_analysis.py global/globalproteomics.xlsx \
    --comparison Control LiPten LiPtenA1 LiPtenA2 \
    --comparison Control LiA1 LiA2 \
    --output_dir global/analysis \
    --save_results
```

The same sets define the PCA fits and standard heatmap selections. Differential testing uses the union of the requested genotypes, testing each distinct treatment versus Control once per age. Changing the model's included genotypes can change limma's moderated statistics. LiA1A2 is analyzed only when explicitly included. Use `--control NAME` with matching custom comparisons to change the differential reference.

## Output structure

```text
global/analysis/
    plots/
        proteomics_pca_*.pdf
        volcano_*.pdf
        heatmap_*.pdf
    results/
        proteomics_pca_*_scores.csv            # --save_results
        differential_results.csv              # --save_results
        significance_summary.csv              # --save_results
        unique_differential_results.csv        # unique flags + --save_results
        unique_protein_summary.csv             # unique flags + --save_results
        proteomics_pca_*_legend_methods.txt    # --write_methods
        methods.txt                           # --write_methods
        unique_methods.txt                    # unique flags + --write_methods
```

Default output is figures only. Tables require `--save_results`; methods require `--write_methods`. The `results/` folder is created only when needed. This also applies to the packaged standalone PCA script: score CSVs now require `--save_results`, and all PCA outputs follow the shared folder layout.

Choose one format with `--output_suffix pdf|png|svg|tiff` (default PDF). Figures retain the established Arial/6-point style, bold axis titles and legend headers, colorblind genotype palettes, and pure RGB blue/red volcano/heatmap endpoints with white at heatmap zero. Standard heatmaps retain black/grey age strips. PDF/SVG retain vector elements; PNG/TIFF are RGB at 1000 dpi by default. Large unique heatmaps are best exported as vector figures.

Files with the same names are replaced on rerun. Use separate roots for different workbooks or settings, as above. Existing files from prior runs are not cleaned automatically.

## Run individual analyses

Only PCA, with both comparison-specific fits and score exports:

```bash
python3 pca_plots.py global/globalproteomics.xlsx \
    --comparison Control LiPten LiPtenA1 LiPtenA2 \
    --comparison Control LiA1 LiA2 \
    --output_dir global/pca \
    --save_results \
    --write_methods
```

Only 12M unique-protein heatmaps and results:

```bash
python3 abundance_plots.py global/globalproteomics.xlsx \
    --unique_comparison LiPten LiPtenA1 LiPtenA2 \
    --unique_age 12M \
    --output_dir global/unique_12M \
    --save_results \
    --write_methods
```

Use `python3 proteomics_analysis.py --help` for shared options, or either plotting script's `--help` for standalone options. The standalone PCA script retains its original default of fitting all detected groups when no comparison is supplied; the launcher always supplies its default or requested comparison sets.

## Validation

The abundance script and limma helper are unchanged from the latest verified version, including the volcano label fix. PCA filtering, standardization, SVD settings and plotting coordinates are unchanged; its workbook selection and output routing are aligned with the package. Launcher forwarding, age/unique flag handling, output routing and package contents were checked. A controlled combined run on the real global workbook generated 13 PDF figures, six result CSVs and four methods files, using an explicit seven-row heatmap cap for the layout check. Native limma results matched the prior exports exactly. Both workbooks' PCA inputs/scores/variances matched the previous PCA code when evaluated with the same controlled numerical substitute. Figures-only and methods-only PCA outputs were checked. See the detailed abundance README for earlier statistical and figure checks.

SciPy and scikit-learn are unavailable in the authoring environment. Integration checks use controlled substitutes at those dependency boundaries; they do not constitute an unmodified end-to-end run of the installed package. Install all dependencies before running your data.
