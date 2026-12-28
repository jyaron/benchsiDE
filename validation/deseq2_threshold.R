# benchsiDE validation: the DESeq2 fold-change threshold test.
# Run from the repository root:  Rscript validation/deseq2_threshold.R
# Writes validation/deseq2_threshold_reference.json, which tests/deseq2.spec.js compares with the application.
#
# The application's "test the threshold" option with DESeq2 is
#   results(dds, contrast, lfcThreshold = T, altHypothesis = "greaterAbs", alpha = FDR threshold)
# of DESeq2 1.42 and later: p = pnorm(-|LFC| + T, sd = SE) + pnorm(-|LFC| - T, sd = SE), the Wald statistic
# unchanged, Cook's-distance handling and independent filtering as in the standard results.
# Data, filter and covariates are those of validation/reference.R (GSE63310, edgeR::filterByExpr on all
# nine samples, reference level Basal, blk alternating b1/b2 in column order).
suppressMessages({ library(edgeR); library(DESeq2); library(jsonlite) })
cnt <- as.matrix(read.delim("demo/GSE63310_counts.tsv", row.names = 1, check.names = FALSE))
des <- read.delim("demo/GSE63310_design.tsv")
grp <- factor(des$celltype[match(colnames(cnt), des$sample)])
blk <- rep(c("b1", "b2"), length.out = ncol(cnt))
m <- cnt[filterByExpr(cnt, group = grp), ]
N <- nrow(m); idx <- c(1:25, seq(1000, N, by = 997)); f12 <- function(x) as.numeric(format(x, digits = 15))
fit <- function(cols, design) {
  cd <- data.frame(g = factor(as.character(grp[cols]), levels = intersect(c("Basal","LP","ML"), unique(as.character(grp[cols])))), blk = factor(blk[cols]))
  suppressMessages(DESeq(DESeqDataSetFromMatrix(m[, cols], cd, design), quiet = TRUE)) }
thr <- function(dds, contrast, T, alpha) {
  r <- results(dds, contrast = contrast, lfcThreshold = T, altHypothesis = "greaterAbs", alpha = alpha)
  ok <- !is.na(r$padj) & r$padj <= alpha
  list(threshold = T, alpha = alpha, stat = f12(r$stat[idx]), lfc = f12(r$log2FoldChange[idx]), p = f12(r$pvalue[idx]),
       hits = c(sum(ok & r$log2FoldChange > 0), sum(ok & r$log2FoldChange < 0)), na = c(sum(is.na(r$pvalue)), sum(is.na(r$padj)))) }
all9 <- seq_len(ncol(m)); pair2 <- c(which(grp == "Basal"), which(grp == "LP"))
d3 <- fit(all9, ~g); d2 <- fit(pair2, ~g); db <- fit(all9, ~g + blk)
ref <- list(source = "Rscript validation/deseq2_threshold.R", DESeq2 = as.character(packageVersion("DESeq2")), n_kept = N, compared_genes = idx - 1,
  full_1       = thr(d3, c("g", "LP", "Basal"), 1, 0.05),
  full_0585    = thr(d3, c("g", "LP", "Basal"), 0.585, 0.05),
  full_2_a10   = thr(d3, c("g", "LP", "Basal"), 2, 0.1),
  full_ml_lp_1 = thr(d3, c("g", "ML", "LP"), 1, 0.05),
  pair_1       = thr(d2, c("g", "LP", "Basal"), 1, 0.05),
  full_blk_1   = thr(db, c("g", "LP", "Basal"), 1, 0.05))
writeLines(toJSON(ref, digits = I(15), auto_unbox = TRUE, pretty = FALSE), "validation/deseq2_threshold_reference.json")
for (k in names(ref)[-(1:4)]) cat(k, ref[[k]]$hits, ref[[k]]$na, "\n")
