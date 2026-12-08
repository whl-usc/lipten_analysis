#!/usr/bin/env Rscript

# Contact: wlee9829@gmail.com
# Date:    2026_12_05
# Script:  limma_analysis.R
# Called by abundance_plots.py; requires Bioconductor limma.

################################################################################
# Import packages
if (!requireNamespace("limma", quietly = TRUE)) {
    stop('Install limma in R: BiocManager::install("limma")')
}

################################################################################
# Read the temporary inputs
folder <- commandArgs(trailingOnly = TRUE)[1]
abundances <- read.csv(file.path(folder, "abundances.csv"), row.names = 1,
                       check.names = FALSE, na.strings = c("", "NA"))
samples <- read.csv(file.path(folder, "samples.csv"), row.names = 1,
                    check.names = FALSE)
contrasts <- read.csv(file.path(folder, "contrasts.csv"), stringsAsFactors = FALSE)
abundances <- as.matrix(abundances[, rownames(samples), drop = FALSE])
storage.mode(abundances) <- "double"
samples$Genotype <- factor(samples$Genotype, levels = unique(samples$Genotype))

################################################################################
# Fit the individual replicates supplied by Python with a genotype-only model.
# Python supplies one age at a time by default, or both ages with --combine_ages.
# Use numeric contrast coefficients so genotype labels need not be valid R names.
design <- model.matrix(~0 + Genotype, data = samples)
colnames(design) <- levels(samples$Genotype)
if (nrow(abundances) < 2) stop("At least two input features are required.")
counts <- sapply(levels(samples$Genotype), function(group) {
    rowSums(is.finite(abundances[, samples$Genotype == group, drop = FALSE]))
})
keep <- apply(counts >= 2, 1, all)
if (sum(keep) < 2) stop("Fewer than two features have two observations in every requested genotype.")
fit <- limma::lmFit(abundances[keep, , drop = FALSE], design)
# Constant residuals cannot provide an empirical variance estimate.
usable <- is.finite(fit$sigma) & fit$sigma > 0 & fit$df.residual > 0
fit <- fit[usable, ]
if (sum(usable) < 2) stop("Fewer than two features have positive residual variance.")
contrast_matrix <- matrix(0, ncol(design), nrow(contrasts),
                          dimnames = list(colnames(design), contrasts$Treatment))
for (i in seq_len(nrow(contrasts))) {
    contrast_matrix[contrasts$Treatment[i], i] <- 1
    contrast_matrix[contrasts$Control[i], i] <- -1
}
fit <- limma::contrasts.fit(fit, contrast_matrix)
fit <- limma::eBayes(fit, trend = FALSE, robust = FALSE)

################################################################################
# Return all rows; BH adjustment precedes any significance or fold-change cutoff
results <- lapply(seq_len(nrow(contrasts)), function(i) {
    tested <- limma::topTable(fit, coef = i, number = Inf, adjust.method = "BH", sort.by = "none")
    ids <- rownames(abundances)
    index <- match(ids, rownames(tested))
    data.frame(FeatureID = ids, Treatment = contrasts$Treatment[i], Control = contrasts$Control[i],
               log2FC = tested$logFC[index], AveExpr = tested$AveExpr[index], t = tested$t[index],
               PValue = tested$P.Value[index],
               AdjustedP = tested$adj.P.Val[index],
               N_Treatment = counts[, contrasts$Treatment[i]], N_Control = counts[, contrasts$Control[i]],
               check.names = FALSE)
})
write.csv(do.call(rbind, results), file.path(folder, "results.csv"), row.names = FALSE, na = "")
write.csv(data.frame(R = as.character(getRversion()), limma = as.character(utils::packageVersion("limma"))),
          file.path(folder, "versions.csv"), row.names = FALSE)
