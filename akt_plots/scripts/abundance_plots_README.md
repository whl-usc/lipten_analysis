# Abundance plots with limma

One processed log2-abundance XLSX produces treatment-versus-Control volcanoes and pooled-genotype heatmaps. Keep `abundance_plots.py` and `limma_analysis.R` together. The Python script is the only command you run; it calls R internally and automatically deletes temporary CSVs.

## Install once

Install [R](https://cran.r-project.org/), then run in R:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("limma")
```

Install Python packages in the environment you will use:

```bash
python3 -m pip install -r abundance_plots_requirements.txt
```

`Rscript` must be available on your command path. Arial must be installed to reproduce the requested typeface.

## Run

```bash
python3 abundance_plots.py 27B_Protein_Abundances_PostQC.xlsx \
    --comparison Control LiPten LiPtenA1 LiPtenA2 \
    --comparison Control LiA1 LiA2 \
    --output_dir protein_plots \
    --output_suffix pdf
```

Run the same command using `PTEN_phospho_INPUT_matrix_for_downstream.xlsx` and a separate output directory for phosphosites. The sheet is detected automatically (`Abundances` or `Input_Matrix_Imputed`); `--sheet NAME` overrides it. No significance workbook is required.

Headers can use `-` or `_`, for example `WT-6M-1` or `WT_12M_1`. WT becomes Control and Lipten labels become LiPten. Both ages must be present for each requested genotype. Unique protein/site identifiers are required; phosphosites remain separate rows.

## Analysis

- Fit **individual biological replicates**, pooling 6M and 12M, using `~0 + Genotype`. Age is not included as a covariate. Requested genotypes enter one joint model; unrequested genotypes are excluded.
- Fit `limma::lmFit`, treatment-minus-Control contrasts via `contrasts.fit`, then `eBayes(trend=FALSE, robust=FALSE)`. All requested genotypes contribute to the residual variance estimates. Repeating a treatment in multiple heatmap sets does not create duplicate tests or volcanoes.
- Require at least two finite observations in every modeled genotype. Exclude features with nonpositive/nonfinite residual variance or no residual degrees of freedom before moderation. These filters do not use fold-change or P-value cutoffs. Untested rows retain missing statistics in the optional results table.
- Apply Benjamini-Hochberg adjustment across all testable features **separately for each treatment-versus-Control contrast**, before visual selection. This does not adjust jointly across the five contrasts.
- Default hits have adjusted P <= 0.05 and absolute log2FC >= 0.5. Positive log2FC indicates higher treatment abundance. These are moderated tests against zero followed by an effect-size filter, not limma `treat` tests against a minimum effect size.

The supplied inputs must already be log2-transformed and normalized. No new transformation, normalization, or imputation is applied. Source-imputed values remain in the analysis; nonfinite values become missing. Global protein values are processed log2 abundances, while the supplied phosphosite matrix contains processed log2 protein-normalized ratios. Effects refer to the supplied scale.

The pooled model assumes independent samples and estimates differences between age-mixed genotype groups. It does not establish absence of age effects. Unequal age proportions or opposing age-specific responses can affect these comparisons. Running the two genotype sets separately can change moderated statistics because the joint model and variance moderation use different samples/features. These fresh pooled analyses need not reproduce the previous age-specific result workbooks.

## Figures

The example command produces **five volcanoes and two heatmaps**, provided significant heatmap candidates exist:

- Volcanoes: LiPten, LiPtenA1, LiPtenA2, LiA1 and LiA2, each relative to Control. Every tested feature is shown; the y axis is -log10(BH-adjusted P). Blue indicates Down, orange Up, and gray nonsignificant. Exact zero adjusted P values are clipped only for plotting.
- Heatmap 1: Control, LiPten, LiPtenA1, LiPtenA2.
- Heatmap 2: Control, LiA1, LiA2.

For each heatmap, select the union of hits from its treatment-versus-Control contrasts. Compute **one arithmetic mean of supplied log2 values per genotype**, with every available sample value equally weighted across both ages. Unequal age sample counts give unequal age weights. These display means are never used as replicates in limma.

Require complete, varying genotype means, then retain the 40 most variable eligible rows by default. Calculate row Z scores across the genotype means using population SD (`ddof=0`) **after averaging**. Cluster the selected rows together using Euclidean distance and average linkage; preserve column order. Show one dendrogram, a genotype annotation strip, and a blue-white-red scale. There are no region groups, row blocks, or age annotation bars.

Figure formatting follows the earlier PCA script: 6 pt Arial, bold axis titles/legend headers, regular tick labels/legend entries, 0.5 pt lines, outward ticks, and white backgrounds. Volcano panels are square within a 3.2 x 2.7 inch figure, with a left-aligned Change legend on the right, outlined legend swatches, and the top/right spines removed. Points have thin black outlines; nonsignificant points are drawn first.

Heatmaps are 6.5 inches wide with readable row spacing, narrow genotype columns separated by white gutters, protein/site labels on the right, and a top genotype strip. The right-hand legend is left-aligned with a bold header and outlined swatches. Genotype colors follow Seaborn's colorblind palette in the requested column order, matching the earlier PCA script for the same genotype set. No region grouping or age legend is added. PDF/SVG retain editable text; PNG/TIFF are RGB at 1000 dpi (lossless LZW TIFF).

## Options

- `--comparison GENOTYPE ...`: repeat for each heatmap; every set includes Control.
- `--output_suffix pdf|png|svg|tiff`: one format; default PDF.
- `--output_dir plots`: output directory.
- `--p_threshold 0.05`, `--logfc_threshold 0.5`: adjusted-P and effect-size cutoffs.
- `--top_n 40`: maximum heatmap rows; larger values increase figure height rather than shrinking text.
- `--control WT`: reference genotype (WT and Control are equivalent).
- `--sheet NAME`: optional worksheet override.
- `--save_results`: write `differential_results.csv` containing all features and contrasts (including untested rows) in the previous limma column format, plus `significance_summary.csv` with `Contrast`, `Age`, `Down`, `Up`, and `Total_Sig`. The summary uses the current adjusted-P/fold-change cutoffs on tested features, reports every contrast even when there are no hits, and labels age as `6M+12M pooled`. Positive log2FC is Up in treatment relative to Control; negative log2FC is Down. `Total_Sig = Down + Up`.
- `--write_methods`: one methods text file recording the actual R/limma versions, model, filtering, thresholds, contrasts, pooling and clustering.

The feature-level CSV contains `FeatureID`, followed by `logFC`, `AveExpr`, `t`, `P.Value`, `adj.P.Val`, `Direction`, `Age`, and `Contrast`. It also retains `N_Treatment`, `N_Control`, and `Tested` for tracking available observations and untested features.

`logFC` is the fitted log2 treatment-minus-Control effect; `AveExpr` is limma's average supplied log2 value across all samples included in the joint model (not just the two contrast groups); `t` is the moderated t statistic; `P.Value` is the raw test P value and `adj.P.Val` its per-contrast BH adjustment. `AveExpr` and `t` are returned directly by limma. Direction is `Up` or `Down` only when both selected cutoffs pass; other tested rows are `Not significant`, and excluded rows are `Not tested`. `Age` records `6M+12M pooled`. Direction, Age, and Contrast are added metadata rather than native limma statistics.

Default output is figures only. If a heatmap has no eligible rows, it is skipped with a warning. No intermediate significance files are retained.

## Validation status

Python syntax, command-line parsing, both real-workbook readers, sample/feature alignment, missing-R handling and temporary-file cleanup were checked. Real analyses were run with R 4.6.2 and limma 4.0.0 for all five treatment-versus-Control contrasts on both workbooks. Of the supplied rows, 8,069 proteins and 6,648 phosphosites passed the common model filters; calculated log2 fold changes matched independent differences in pooled sample means. All ten volcano PDFs rendered successfully.

Synthetic heatmap tests checked pooled means, row Z scores and layout using a fixed row-order/dendrogram fixture. SciPy remains unavailable in the authoring environment, so actual SciPy clustering and the complete end-to-end plotting command have **not** been verified here. The helper uses official limma functions directly; it does not approximate empirical Bayes in Python.

Method references: [limma user guide](https://bioconductor.org/packages/release/bioc/vignettes/limma/inst/doc/usersguide.pdf), [limma package paper](https://doi.org/10.1093/nar/gkv007).
