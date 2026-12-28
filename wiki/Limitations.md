# Limitations

## Statistical scope

- **Small groups.** With 3 or fewer samples in a group, FDR control is approximate: in benchsiDE's calibration on random 3-versus-3 splits of healthy skin, 10–25% of splits gave at least one gene at FDR ≤ 0.05. The app shows a warning at this size.
- **Discovery screen.** CAMERA with estimated inter-gene correlation is calibrated but has low power at small group sizes, and the screen does not use DE covariates.
- **Covariate adjustment** is available for the moderated t, voom and DESeq2. Welch's test is unadjusted.
- **DESeq2 is the default Wald analysis only.** No likelihood-ratio test and no fold-change shrinkage (`lfcShrink`); of the alternative hypotheses of `results()` only `greaterAbs` (the threshold test); a local dispersion fit is replaced by the mean fit, and the fit uses the genes kept by the expression filter ([Differential expression](Differential-Expression.md#deseq2)). edgeR's quasi-likelihood methods are not implemented.
- **DESeq2 called genes in most null splits of human skin** (97–100 of 100 random splits of one group at 3 samples per group, 75–89 at 5, 47–55 at 10; the moderated t: 14–21, 3–5, 2–7). The application states this with every DESeq2 result ([Differential expression](Differential-Expression.md#deseq2-on-null-data)).
- **Comparisons between datasets and the meta-analysis use the moderated t.** Every dataset, the session included, is fitted by the moderated t there, whatever test is selected in the Differential Expression tab; DESeq2, voom and the Welch t are not available for comparisons between datasets.
- **DESeq2 runs in the page's main thread.** The first fit of a dataset takes from about 2 s (the demo) to a few minutes (paired cohorts of 50 to 65 samples); it runs in slices behind a progress bar, so the page stays responsive, and no other analysis runs meanwhile.
- **No mixed models.** Repeated measures are handled by fixed-effect blocking only.
- **GSEA** permutes sample labels when about 7 samples per group are available and no covariate is selected. Otherwise it permutes genes, reports no FDR, and the table is a ranking only. Permutation p-values have a floor of 1/(permutations + 1).

## Discovery

- Gene families are defined by symbol stems, which group paralogs of unrelated function in some cases.
- HGNC groups are applied to non-human data by symbol, an approximation.
- With small groups, few or no modules survive FDR; the nominal tier is exploratory.

## Cross-dataset

- Orthology is built in for human, mouse, rat and pig. Other species require a custom map.
- The rat and pig gene-set libraries are human MSigDB sets transferred through orthologs. They are not curated for those species, and genes without a human ortholog are in no set.
- Gene names accepted as given pair a gene with a human gene on the strength of a provider's annotation, not of recorded orthology.
- Comparisons are between within-dataset statistics; batch-corrected integration of raw data is outside the tool's scope.

## Scale

Normalization and differential expression complete in seconds for typical bulk RNA-seq matrices. Above about three million matrix cells (genes × samples), the Discovery screen, GSEA and k-means become noticeably slower, and the application displays a warning. Very large matrices can exceed browser memory.

## Annotation releases

Embedded annotation, ortholog tables and gene-set libraries are fixed at their download dates (recorded in the labels). Newer releases can be supplied as files.

## Figures

Behaviour was verified in a JavaScript engine and in automated browser tests of layout; the appearance of every figure in every browser was not inspected. A print-size export of a heatmap with a label for every row can be taller than a page.

## Further limits

- **Meta-analysis on small studies.** With the degrees-of-freedom adjustment, false shared genes on null data are reduced but not eliminated: in benchsiDE's calibration (three datasets of 3 versus 3 healthy-skin samples, six replicates), genes at meta FDR ≤ 0.05 remained in 3 of 6 replicates under random effects (2–28 genes) and in 6 of 6 under fixed effect (1–28 genes). Use the random-effects model and treat shared signatures from small studies as candidates.
- **Hub across datasets.** Preservation and rewiring are calibrated empirically within each dataset (100 random sets, 1,000 random pairs), so the smallest attainable p is about 0.01 and 0.001; the DE-matched baselines match on log₂FC decile only, not on expression level or variance. Rewiring needs 6 or more samples per group and assumes approximately bivariate-normal log expression. Consensus hubs depend on the gene universe and on β; robust rank aggregation assumes the datasets are independent.
- **Sample traits.** Associations are correlational, and no dataset with a recorded per-sample clinical severity score was available for a real positive control (validation used recorded age, shuffles and planted effects). For a trait that varies within subjects, the mixed model uses one consensus intra-block correlation (limma duplicateCorrelation); with few subjects this can understate the correlation for some genes.
