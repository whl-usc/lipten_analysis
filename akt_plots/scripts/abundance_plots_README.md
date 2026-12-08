# Abundance plots with limma

Version 1.0.0 is the consolidated release; the script contains one version entry covering the major analysis and output features.

Read one processed log2-abundance XLSX and plot treatment-versus-Control volcanoes and individual-sample heatmaps. **Analyze 6M and 12M separately by default. Volcanoes show paired age panels; heatmaps retain individual replicates grouped by genotype, age, and numeric replicate number.** Add `--combine_ages` only when you want the previous pooled-age analysis.

Keep `abundance_plots.py` and `limma_analysis.R` together. Run Python; it calls R internally and deletes temporary CSVs automatically.

## Install once

Install [R](https://cran.r-project.org/), then run in R:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("limma")
```

Install Python packages in your plotting environment:

```bash
python3 -m pip install -r requirements.txt
```

`Rscript` must be on your command path. Arial must be installed to reproduce the requested typeface.

## Run

```bash
python3 abundance_plots.py 27B_Protein_Abundances_PostQC.xlsx \
    --comparison Control LiPten LiPtenA1 LiPtenA2 \
    --comparison Control LiA1 LiA2 \
    --output_dir protein_output \
    --output_suffix pdf \
    --save_results
```

This runs separate 6M and 12M analyses, with paired volcano panels and individual-sample heatmaps grouped by genotype and age. To combine ages, add `--combine_ages` to the same command. Use a different output directory if you want to retain both modes' result CSVs, because the two CSV filenames are fixed.

For phosphosites, use `PTEN_phospho_INPUT_matrix_for_downstream.xlsx` with a separate output directory. The sheet is detected automatically (`Abundances` or `Input_Matrix_Imputed`); `--sheet NAME` overrides it. No significance workbook is required.

Sample headers accept `-` or `_`, such as `WT-6M-1` or `WT_12M_1`. WT becomes Control and Lipten labels become LiPten. Both ages must be represented for every requested genotype. Unique protein/site identifiers are required; phosphosites remain separate rows.

## Age modes and statistics

**Default:** subset samples to 6M, then independently subset to 12M. For each age, fit `~0 + Genotype` to individual replicates and compare each treatment with Control of the same age. Fit and moderate variances separately at each age. There is no cross-age comparison or age-by-genotype interaction test.

**With `--combine_ages`:** fit one `~0 + Genotype` model to all requested 6M and 12M replicates. This pools ages without age adjustment or an interaction term, reproducing the previous script's model. Unequal age proportions or opposing age-specific responses can influence or be hidden by this pooled analysis.

In either mode:

- Use `limma::lmFit`, treatment-minus-Control contrasts via `contrasts.fit`, then `eBayes(trend=FALSE, robust=FALSE)`. Only requested genotypes enter the model. All requested genotypes contribute to residual variance estimates within that analysis. A treatment repeated across heatmap sets is tested/plotted only once per age analysis.
- Require at least two finite observations in every modeled genotype within that analysis. Exclude nonpositive/nonfinite residual variance or zero residual degrees of freedom before moderation. Untested rows retain missing statistics in the optional results CSV.
- Apply BH adjustment across all testable features separately for each contrast within each age analysis (or within the single pooled analysis), before visual cutoffs. This is not a joint adjustment across contrasts or ages.
- Default hits require adjusted P <= 0.05 and absolute log2FC >= 0.5. Positive log2FC indicates higher treatment abundance. These are moderated tests against zero followed by an effect-size filter, not limma `treat` tests against a minimum effect size.

Inputs must already be log2-transformed and normalized. No new transformation, normalization, or imputation is applied. Source-imputed values remain; nonfinite values become missing. Samples are assumed independent. The global input contains processed log2 abundances; the supplied phosphosite matrix contains processed log2 protein-normalized ratios. Effects refer to the supplied scale.

Separating ages alone does not guarantee reproducing older exports: preprocessing, feature filters, included genotypes, model settings and thresholds must also match. Changing the requested genotype set can change moderated statistics because different samples/features contribute to the model and variance moderation.

## Figures

For the two requested genotype sets, the default produces **five volcano figures and two heatmap figures**, with 6M/12M volcano panels and individual-sample heatmaps grouped by genotype and age. With `--combine_ages`, volcanoes show a single pooled-age panel and heatmap feature selection uses pooled-test results; heatmaps still retain every sample and its actual age. Heatmaps require eligible features. Figure filenames distinguish paired ages (`6M_12M`) from pooled ages (`6M_12M_pooled`).

The two age panels of each volcano share x/y limits and retain separate significance counts and labels. Volcanoes compare LiPten, LiPtenA1, LiPtenA2, LiA1 and LiA2 with Control. Every tested feature is shown, including nonsignificant features. Axes are log₂FC and −log₁₀(adjusted P). Pure RGB blue (`#0000FF`, 0/0/255) is Down, pure RGB red (`#FF0000`, 255/0/0) is Up, and grey (`#B3B3B3`) is nonsignificant. Significant points are opaque so their fill colors remain the requested pure RGB values; nonsignificant points retain reduced opacity. Exact zero adjusted P values are clipped only for display.

Volcano labels identify up to three significant features **in total per age panel** by default. `--label_top 8` selects at most eight labels per panel across Up and Down combined, rather than eight in each direction. A paired 6M/12M figure can therefore contain up to eight labels in each panel (16 across the figure). Rank all significant features together by adjusted P, raw P, then decreasing absolute log2FC to break ties; this does not guarantee equal numbers of Up and Down labels. Protein labels use gene names when available, with `_MOUSE` suffixes removed from each semicolon-separated member and members joined by `/` (for example, `HVM36_MOUSE;HVM37_MOUSE;HVM38_MOUSE` becomes `HVM36/HVM37/HVM38`). Repeated members are shown once in the label. This display formatting applies to heatmaps and volcano annotations; original feature IDs in statistical results remain unchanged, and no feature rows are merged. Phosphosite labels retain their site identifiers. Duplicate displayed names include a shortened feature ID. Labels search the full panel for available space, with thin connector lines and a preference for fewer covered points and shorter displacement. Labels stay inside the panel, cannot overlap one another, and avoid other labels' connectors. When a selected label cannot fit, it is omitted with a warning; lower-ranked features do not replace it. Point coordinates, statistical results and significance counts are unaffected. `--label_top 0` disables labels.

Each heatmap column is one input sample. Columns follow the requested genotype order, then 6M before 12M within genotype, then numeric replicate number. No samples are averaged. For example:

```text
Control                         LiPten                         ...
6M replicates | 12M replicates   6M replicates | 12M replicates
```

The four-genotype set contains 38 samples and the three-genotype set 29 in the supplied workbooks. Individual replicate tick labels are hidden for a cleaner heatmap; all sample columns and their original genotype/age/numeric replicate order are retained. Annotation strips and their legends identify each sample's group; text headings above the strips are omitted. The genotype strip uses the colorblind palette; the age strip and legend use black for 6M and grey for 12M. Both strips are present even with `--combine_ages`, which affects statistical testing and feature selection rather than sample averaging.

For each genotype set, select the union of treatment-versus-Control hits at either age, or hits from the pooled test with `--combine_ages`. Require complete finite values across the displayed samples and positive variance, then retain the 40 most variable eligible proteins/sites by default. This missing-value filter is for heatmap display only: it does not alter limma tests, volcanoes or exported significance counts, and adds no imputed values. Existing imputations in the input remain. Console messages report significant candidates, complete varying features, displayed rows and sample counts.

Rank eligible features by variance of the individual supplied log2 sample values, then compute row Z scores across all plotted samples using population SD (`ddof=0`), without averaging replicates. Compared with the older mean heatmaps, colors, the top-variable feature list and clustering can change because within-group variation is now retained.

Cluster rows using Euclidean distance and average linkage on these sample-level Z scores. Do not cluster columns; preserve genotype/age/replicate order. White separators mark genotypes, and thin white separators mark the age transition within a genotype. All samples share one symmetric color scale and row order. The heatmap uses the same pure RGB endpoints as the volcano plots: blue `#0000FF` for negative Z scores through exact white `#FFFFFF` at zero to red `#FF0000` for positive Z scores. There is one dendrogram on the left, feature labels on the right and no region grouping.

Formatting follows the earlier PCA figures: 6 pt Arial; bold axis titles and legend headers; regular ticks and legend entries; 0.5 pt lines; white backgrounds; left-aligned legends on the right. Volcano panels are square with top/right spines removed. Paired-age volcano figures are 6.5 x 2.7 inches; pooled volcano figures are 3.2 x 2.7 inches. Heatmaps use a compact canvas sized to their contents, up to 6.5 inches wide, with sample columns up to 0.13 inches wide and 0.13-inch row heights. Genotype and age strips touch each other and the matrix; dendrogram tips touch the matrix edge. Replicate tick labels and text above the strips are omitted, while protein labels and color legends are retained. Outer margins are reduced. The Z-score color scale has a 0.5-point black outline. Genotype colors use Seaborn's colorblind palette. PDF/SVG retain editable text; PNG/TIFF use RGB at 1000 dpi, with lossless LZW TIFF compression.

Figure names and captions identify the analysis, for example:

```text
volcano_LiPten_vs_Control_6M_12M.pdf
heatmap_Control_LiPten_LiPtenA1_LiPtenA2_6M_12M.pdf
volcano_LiPten_vs_Control_6M_12M_pooled.pdf
```

## Optional unique-protein analysis

Run this mode alone, or add these flags to a standard comparison command:

```bash
python3 abundance_plots.py 27B_Protein_Abundances_PostQC.xlsx \
    --unique_comparison LiPten LiPtenA1 LiPtenA2 \
    --unique_age 12M \
    --output_dir unique_12M \
    --save_results \
    --write_methods
```

The three names after `--unique_comparison` are **reference, first treatment, second treatment**. `--unique_age 6M|12M` is required explicitly. Labels accept the same WT/Lipten aliases as standard comparisons. No standard `--comparison` is required for a unique-only run.

Only samples of the selected age enter a new genotype-only limma fit. By default, Control is included in the model and heatmap for visual context, followed by the reference and both treatments. Only two contrasts are calculated: each treatment minus the specified reference. To omit the extra Control context, set `--control` to the unique reference (for example, `--control LiPten`). Included genotypes contribute to residual variance estimates, so changing the context/model genotypes can change moderated statistics.

The existing adjusted-P and absolute log2FC cutoffs apply, with BH correction across all tested features per contrast before selecting sets. Four sets are defined:

| Set | Rule |
| --- | --- |
| Treatment 1 unique Down | Down in contrast 1; tested and not DE in contrast 2 |
| Treatment 1 unique Up | Up in contrast 1; tested and not DE in contrast 2 |
| Treatment 2 unique Down | Down in contrast 2; tested and not DE in contrast 1 |
| Treatment 2 unique Up | Up in contrast 2; tested and not DE in contrast 1 |

The other contrast must fail the combined DE criteria in **either** direction. Shared DE, opposite-direction DE, and absent/untestable results in the other contrast are excluded. These are threshold-defined unique lists, not evidence that the two treatment effects differ; a direct treatment-versus-treatment contrast would test that additional claim.

Up to four heatmaps are created, one per nonempty set, using individual samples from the chosen age. Control/reference/treatment blocks, compact spacing, flush strips/dendrogram, cleaned protein labels, the genotype annotation and pure RGB blue-white-red scale follow the standard heatmap style. The selected age is stated in the title. Unique heatmaps show **all complete, varying proteins by default**, without a top-40 cap. Set `--top_n N` explicitly to limit them. Each unique set is shown in one heatmap, with figure height increasing by 0.13 inches per displayed row to preserve text size. No pagination is used. The title names the treatment, increased/decreased direction, age, reference contrast, and the other contrast that failed DE criteria. The genotype strip is retained; the redundant single-age strip and age legend are omitted. Standard heatmaps still retain their black/grey age strips. Very long heatmaps produce large raster images; PDF/SVG retain vector output. The existing missing-value filter remains in place; `Total_Unique` counts all selected features before these display restrictions. Empty sets are reported with zero counts and no empty figure file.

With `--save_results`, two extra CSVs go under `results/`:

- `unique_differential_results.csv`: all features for both contrasts in native limma format, plus `Unique_Set`. A feature's assigned set appears on both contrast rows so both statistics can be inspected. Unselected features have a blank set.
- `unique_protein_summary.csv`: four rows with `Contrast`, `Age`, `Direction`, `Total_Unique` and `Heatmap_Displayed`, including zero-hit sets.

With `--write_methods`, a separate `unique_methods.txt` records the exact age, model, genotypes, contrasts, thresholds and unique-set definition. Standard result/methods files are not overwritten by the unique mode. `--combine_ages` applies only to standard `--comparison` analyses; unique selection is always restricted to `--unique_age`.

## Options and tables

- `--comparison GENOTYPE ...`: repeat for each standard heatmap set; every set includes Control.
- `--unique_comparison REFERENCE TREATMENT1 TREATMENT2`: optional unique-set analysis.
- `--unique_age 6M|12M`: required age for the unique-set analysis.
- `--combine_ages`: pool both ages; without this flag, analyze ages separately.
- `--output_suffix pdf|png|svg|tiff`: one format; default PDF.
- `--output_dir output`: root directory. Figures go in `plots/`; enabled tables and methods go in `results/`.
- `--p_threshold 0.05`, `--logfc_threshold 0.5`: adjusted-P and effect-size cutoffs.
- `--top_n N`: optional explicit heatmap row limit. Standard heatmaps default to 40; unique heatmaps default to all complete eligible proteins in a single height-adjusted figure.
- `--label_top 3`: maximum significant labels in total per age panel, combining Up/Down; `0` disables them. Selected labels that cannot fit without collisions are omitted with a warning.
- `--control WT`: reference genotype (WT and Control are equivalent).
- `--sheet NAME`: optional worksheet override.
- `--save_results`: save `differential_results.csv` and `significance_summary.csv`.
- `--write_methods`: save one `methods.txt` describing the selected mode, R/limma versions, model, filters, cutoffs, labels, contrasts, sample ordering and clustering.

`differential_results.csv` combines all requested contrasts and analyzed ages into one file. Columns are `FeatureID`, `logFC`, `AveExpr`, `t`, `P.Value`, `adj.P.Val`, `Direction`, `Age`, `Contrast`, `N_Treatment`, `N_Control`, and `Tested`.

`logFC` is the fitted log2 treatment-minus-Control effect. `AveExpr` is limma's average supplied log2 value over all samples in that model: within one age by default, or across both ages in pooled mode. `t` is the moderated t statistic; `P.Value` is the raw test P value, and `adj.P.Val` is its BH adjustment. `AveExpr` and `t` come directly from limma. Direction is Up/Down only when both cutoffs pass; other tested features are Not significant, and excluded features are Not tested. Age and Contrast are added metadata.

`significance_summary.csv` contains `Contrast`, `Age`, `Down`, `Up`, and `Total_Sig`, with one row per contrast and age analysis, including zero-hit contrasts. `Total_Sig = Down + Up`; cutoffs match the volcanoes. Age is `6M` or `12M` by default and `6M+12M pooled` only with the flag. For the example command there are ten summary rows by default, or five with the flag.

Outputs are organized under the chosen root (default `output`):

```text
output/
    plots/
        volcano_*.pdf
        heatmap_*.pdf
    results/
        differential_results.csv     # --save_results
        significance_summary.csv     # --save_results
        methods.txt                  # --write_methods
```

The `results/` folder is created only when a results/methods flag is enabled. Existing files from previous layouts are not moved automatically. Use a fresh output directory to avoid mixing older and newer runs. Default output is figures only; the example enables the two CSVs explicitly. A heatmap without eligible rows is skipped with a warning. No intermediate significance files are retained.

## Validation status

Volcano labeling with `--label_top 8` was checked on 20 real-data age panels across both assays and all five Control comparisons. Each panel showed the globally ranked top eight significant features, or fewer when fewer passed the cutoffs, with no text overlap or out-of-panel labels. Scatter coordinates were unchanged. Representative labels were also checked at 72, 180 and 300 dpi. Dense coincident points, zero/one/eight-label limits, unplaceable long names and the methods wording were checked separately.

Unlimited unique displays were checked on the cached real 12M protein results: all 1,439 complete selected proteins were retained in four single-page, full-height PDF figures. Explicit limits, comparison/direction/age titles, height scaling and omission of unique age annotations were checked. Standard heatmaps retain their 40-row default.

Unique-mode selection was checked for shared DE, opposite-direction DE, boundary cutoffs, absent/untestable comparisons, and failure of either DE cutoff in the other contrast. Real R/limma unique analyses were run for global protein data at 6M and 12M, and phosphosite data at 12M. Checks cover same-age sample boundaries, exactly two reference contrasts, fold-change orientation, four disjoint sets, full both-contrast exports and displayed counts. A combined standard+unique run preserved standard exports, including when standard comparisons excluded the unique-mode genotypes. Unique heatmap layouts were rendered using the same fixed dendrogram fixture described below.

Fresh R/limma fits were checked on both workbooks in separate-age and pooled modes. Detailed results and summary CSVs match the pre-refactor implementation, including row order and native column schemas. Boundary cutoffs, zero effects and untested features were also checked. Shared classification, display-label and legend helpers replace repeated plotting/export logic; methods writing is separated from the main analysis flow. The R analysis helper is unchanged.

Heatmap checks cover all 38/29 individual columns, genotype/age/replicate order, direct sample-level Z scores, missing-value filtering, variance ranking, label/color-strip alignment and one-row layouts. Exact RGB blue/red endpoints and exact white at zero were verified on the actual plotted colormap. Volcano coordinates, colors, limits and legend counts remain unchanged; label selection and positions follow the total-per-panel collision rules described above.

Heatmap rendering used a deterministic dendrogram fixture because SciPy is unavailable in the authoring environment. Actual SciPy clustering and an unmodified end-to-end plotting run remain unverified here. The R helper calls official limma functions directly.

Method references: [limma user guide](https://bioconductor.org/packages/release/bioc/vignettes/limma/inst/doc/usersguide.pdf), [limma package paper](https://doi.org/10.1093/nar/gkv007).
