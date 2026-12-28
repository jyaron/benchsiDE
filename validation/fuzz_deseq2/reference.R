# Random configurations of the DESeq2 option: the R reference (DESeq2 1.50.2).
# Usage: Rscript reference.R [part] [parts] [from] [to]     -> work/ref_<part>.jsonl
# For every configuration: the non-excluded samples of the fitted groups (all groups, or the two compared) with no
# missing covariate value; design matrix = intercept, groups (reference = the first fitted group in the application's
# group order), covariates (more than two distinct numeric values: centred and scaled; otherwise categorical);
# columns that are linear combinations of earlier columns are removed (refused when a group column is among them);
# the design is passed as a formula unless columns were removed; DESeq(); results(contrast = B - A, alpha = FDR threshold), with lfcThreshold and altHypothesis "greaterAbs" when
# the threshold test is on. Genes: those the application kept (work/<load>.kept.txt).
suppressMessages({ library(DESeq2); library(jsonlite) })
a <- commandArgs(TRUE); part <- if (length(a) >= 1) as.integer(a[1]) else 0; parts <- if (length(a) >= 2) as.integer(a[2]) else 1
W <- "work"; spec <- fromJSON(file.path(W, "configs.json"), simplifyVector = FALSE)
outF <- file.path(W, sprintf("ref_%d%s.jsonl", part, if (length(a) >= 3) paste0("_", a[3]) else "")); done <- character(0)
if (file.exists(outF)) done <- vapply(readLines(outF), function(l) fromJSON(l)$id, "")
isna <- function(v) is.na(v) | trimws(v) == "" | toupper(trimws(v)) == "NA"
from <- if (length(a) >= 3) as.integer(a[3]) else 1; to <- if (length(a) >= 4) as.integer(a[4]) else length(spec$configs)   # optional range of configurations
for (ci in seq_along(spec$configs)) { if ((ci - 1) %% parts != part || ci < from || ci > to) next
  c0 <- spec$configs[[ci]]; if (c0$id %in% done) next
  L <- Filter(function(l) l$name == c0$load, spec$loads)[[1]]
  M <- as.matrix(read.delim(file.path(W, paste0(c0$load, ".matrix.tsv")), row.names = 1, check.names = FALSE))
  D <- read.delim(file.path(W, paste0(c0$load, ".design.tsv")), colClasses = "character", na.strings = character(0), check.names = FALSE)
  kept <- readLines(file.path(W, paste0(c0$load, ".kept.txt"))); info <- fromJSON(file.path(W, paste0(c0$load, ".load.json")))
  M <- M[kept, , drop = FALSE]; samp <- info$samp + 1
  cov <- unlist(c0$cov); D <- D[!(D$sample %in% unlist(c0$excl)), ]
  grpOrder <- info$groups[info$groups %in% D[[L$factor]]]
  fitG <- if (c0$fit == "all") grpOrder else c(c0$A, c0$B)
  D <- D[D[[L$factor]] %in% fitG, ]; for (cn in cov) D <- D[!isna(D[[cn]]), ]
  fitG <- fitG[fitG %in% D[[L$factor]]]
  out <- list(id = c0$id); nA <- sum(D[[L$factor]] == c0$A); nB <- sum(D[[L$factor]] == c0$B)
  res <- tryCatch({
    if (nA < 2 || nB < 2) stop("fewer than 2 samples in a group")
    D <- D[order(match(D[[L$factor]], fitG)), ]; g <- factor(D[[L$factor]], levels = fitG)
    X <- model.matrix(~g); colnames(X) <- c("Intercept", paste0("group:", fitG[-1]))
    for (cn in cov) { v <- D[[cn]]; lv <- sort(unique(v), method = "radix"); if (length(lv) < 2) stop("constant covariate")
      num <- suppressWarnings(all(is.finite(as.numeric(lv))))
      if (num && length(lv) > 2) { X <- cbind(X, as.numeric(scale(as.numeric(v)))); colnames(X)[ncol(X)] <- cn }
      else for (l in lv[-1]) { X <- cbind(X, as.numeric(v == l)); colnames(X)[ncol(X)] <- paste0(cn, ":", l) } }
    q <- qr(X, tol = 1e-7); keep <- sort(q$pivot[seq_len(q$rank)]); dropped <- colnames(X)[-keep]; if (q$rank == ncol(X)) dropped <- character(0)
    if (any(grepl("^group:|^Intercept$", dropped))) stop("confounded with the groups")
    X <- X[, keep, drop = FALSE]; if (nrow(X) - ncol(X) < 1) stop("no residual degrees of freedom")
    cnt <- M[, D$sample, drop = FALSE]; storage.mode(cnt) <- "integer"
    # the design as a formula, as DESeq2 is normally run (for a two-level design without covariates, results() then keeps genes whose
    # Cook's outlier lies in the group with the lower counts); a design from which columns were removed can only be given as a matrix,
    # unless every covariate column was removed, which leaves ~ g
    cd <- data.frame(row.names = D$sample, g = g); form <- "~ g"
    if (ncol(X) > length(fitG)) { if (length(dropped)) design <- X else {
      for (k in seq_along(cov)) { v <- D[[cov[k]]]; lv <- sort(unique(v), method = "radix"); num <- suppressWarnings(all(is.finite(as.numeric(lv))))
        cd[[paste0("c", k)]] <- if (num && length(lv) > 2) as.numeric(scale(as.numeric(v))) else factor(v, levels = lv); form <- paste0(form, " + c", k) }
      design <- as.formula(form); stopifnot(ncol(model.matrix(design, cd)) == ncol(X), max(abs(model.matrix(design, cd) - X)) < 1e-12) } } else design <- ~ g
    dds <- suppressMessages(DESeq(DESeqDataSetFromMatrix(cnt, cd, design = design), quiet = TRUE))
    con <- rep(0, ncol(X)); names(con) <- colnames(X); ib <- paste0("group:", c0$B); ia <- paste0("group:", c0$A)
    if (ib %in% names(con)) con[ib] <- 1; if (ia %in% names(con)) con[ia] <- -1
    r <- if (isTRUE(c0$treat) && c0$thr > 0) results(dds, contrast = con, alpha = c0$fdr, lfcThreshold = c0$thr, altHypothesis = "greaterAbs") else results(dds, contrast = con, alpha = c0$fdr)
    ok <- !is.na(r$padj) & r$padj <= c0$fdr & abs(r$log2FoldChange) >= c0$thr
    idx <- which(ok); calls <- ifelse(r$log2FoldChange[idx] > 0, idx - 1, -idx)
    list(design = if (is.matrix(design)) "matrix" else form, calls = as.list(calls), noP = sum(is.na(r$pvalue)), noQ = sum(is.na(r$padj)), lfc = r$log2FoldChange[samp], stat = r$stat[samp], p = r$pvalue[samp], q = r$padj[samp],
         priorVar = attr(dispersionFunction(dds), "dispPriorVar"), fitType = attr(dispersionFunction(dds), "fitType"), m = nrow(X), terms = as.list(colnames(X)), dropped = as.list(dropped), samples = as.list(D$sample))
  }, error = function(e) list(err = conditionMessage(e)))
  cat(toJSON(c(out, res), digits = I(15), auto_unbox = TRUE, na = "null"), "\n", sep = "", file = outF, append = TRUE) }
cat("part", part, "done; DESeq2", as.character(packageVersion("DESeq2")), "\n")
