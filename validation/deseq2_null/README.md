# DESeq2 on null data, and limma against DESeq2 on the example cohorts

Run on 16 December 2026 with the 1.0.0 working build (`dist/benchside-offline.html`) in headless Chromium, and with DESeq2 1.50.2 in R 4.5.3 for the check in section 2. The count matrices are the NCBI-generated GEO count files of GSE54456, GSE121212, GSE186063 and GSE83645; they are not distributed here. Design files are in `tests/engine/designs/`.

## 1. DESeq2 on the null splits of the calibration study

The splits are those of `validation/freeze/CALIBRATION_FREEZE.md`: for each of four pools of healthy or non-lesional skin and each group size n = 3, 5 and 10, 100 random splits of 2n samples of one pool into two groups (`numpy.random.default_rng([sum(map(ord, pool)), n, seed, 77])`, seeds 0 to 99; samples in `pools.json`). No gene should differ between the groups of a split. Each split was loaded into the application with its defaults (filterByExpr, TMM) and fitted by the moderated t and by DESeq2; a gene is called at adjusted p ≤ 0.05, with no fold-change threshold. The moderated t reproduced the frozen table in all 12 cells (splits with a call and total genes), which shows that the splits are the same.

| Pool | n | Moderated t: splits with a call / 100 (genes) | DESeq2: splits with a call / 100 (genes) | DESeq2: median genes per split (90th percentile) | Mean fraction p < 0.05, moderated t / DESeq2 | Mean fraction p < 0.001, moderated t / DESeq2 |
|---|---|---|---|---|---|---|
| GSE121212_CTRL | 3 | 17 (116) | 98 (4,124) | 20 (116) | 0.0473 / 0.0475 | 0.0009 / 0.0045 |
| GSE121212_CTRL | 5 | 4 (94) | 75 (2,157) | 4.5 (43) | 0.0453 / 0.0502 | 0.0008 / 0.0031 |
| GSE121212_CTRL | 10 | 4 (6) | 47 (1,252) | 0 (22) | 0.0517 / 0.0577 | 0.0008 / 0.0025 |
| GSE121212_PSOnl | 3 | 21 (279) | 100 (6,281) | 26.5 (163) | 0.0477 / 0.0495 | 0.0012 / 0.0053 |
| GSE121212_PSOnl | 5 | 5 (29) | 89 (4,689) | 7 (118) | 0.0489 / 0.0560 | 0.0011 / 0.0044 |
| GSE121212_PSOnl | 10 | 7 (743) | 55 (4,321) | 1 (55) | 0.0547 / 0.0626 | 0.0014 / 0.0038 |
| GSE186063_nonles | 3 | 14 (757) | 98 (15,308) | 17 (348) | 0.0491 / 0.0560 | 0.0015 / 0.0071 |
| GSE186063_nonles | 5 | 5 (43) | 83 (6,280) | 5 (91) | 0.0466 / 0.0545 | 0.0009 / 0.0041 |
| GSE186063_nonles | 10 | 4 (5) | 48 (2,136) | 0 (34) | 0.0546 / 0.0622 | 0.0010 / 0.0029 |
| GSE54456_normal | 3 | 21 (4,408) | 97 (23,299) | 36 (638) | 0.0680 / 0.0750 | 0.0022 / 0.0098 |
| GSE54456_normal | 5 | 3 (3,185) | 81 (12,947) | 5 (135) | 0.0551 / 0.0637 | 0.0014 / 0.0058 |
| GSE54456_normal | 10 | 2 (2,274) | 53 (6,566) | 1 (17) | 0.0544 / 0.0631 | 0.0010 / 0.0032 |

The 99th percentile of Binomial(100, 0.05) is 11. DESeq2 exceeded it in every cell: 97–100 of 100 splits with a call at 3 per group, 75–89 at 5 and 47–55 at 10, against 14–21, 3–5 and 2–7 for the moderated t. The fraction of genes with p < 0.05 was close to nominal for both tests; the fraction with p < 0.001 was 2.5 to 9.8 times the nominal value for DESeq2. The parametric dispersion trend was used in all 1,200 fits. Per-split results: `null_splits_deseq2.csv`.

## 2. The same splits in R

Six splits were fitted in R (`edgeR::filterByExpr`, `DESeq2::DESeq`, `results(alpha = 0.05)`). Genes kept, genes called and genes without a p-value were equal to the application's in all six (`null_R_check.json`).

| Pool | n | Seed | Genes kept | Called at adjusted p ≤ 0.05 | Without p |
|---|---|---|---|---|---|
| GSE54456_normal | 3 | 0 | 19,758 | 110 | 23 |
| GSE54456_normal | 3 | 1 | 19,639 | 62 | 38 |
| GSE54456_normal | 5 | 0 | 19,391 | 2 | 37 |
| GSE54456_normal | 10 | 0 | 19,075 | 16 | 0 |
| GSE121212_CTRL | 3 | 0 | 18,507 | 0 | 2 |
| GSE186063_nonles | 3 | 0 | 19,413 | 8 | 36 |

The calls on null data are therefore those of DESeq2 itself and not of the transcription.

## 3. Which genes are called

For seeds 0 to 9 of every cell (120 splits, 92 with a call, 7,049 genes) the called genes and their counts were recorded (`null_called_genes.csv`). 3 of them were among 24 X-inactivation or Y-linked genes, so sex imbalance between the groups does not explain the calls. 5 splits had more than 200 calls each and hold most of the genes. In the other splits (2,271 genes), 43.3% of the called genes had a difference between the group means below 2-fold once the highest sample of the higher group was left out. The genes called most often were JCHAIN, ERAP2, HEPHL1, CEACAM6, FASN, CALML3 and SPRR2D (6 to 8 of the 92 splits each).

## 4. Moderated t against DESeq2 on the four psoriasis cohorts of the example

Each cohort was loaded as the session with the settings of the example (FDR ≤ 0.05, |log₂FC| ≥ 1; patient or pair as a blocking factor in the three paired cohorts). GSE121212 was fitted on its two psoriasis groups with patient as the blocking factor; with the moderated t this gives the same genes as the fit with all groups (1,420 up, 1,825 down).

| Cohort | Genes kept | Moderated t up / down | DESeq2 up / down | Called by both | Only moderated t | Only DESeq2 | Jaccard | Spearman, log₂FC | Canonical genes called, moderated t / DESeq2 | DESeq2 fit, s |
|---|---|---|---|---|---|---|---|---|---|---|
| GSE121212 | 23,168 | 1,420 / 1,825 | 1,526 / 2,775 | 3,177 | 68 | 1,124 | 0.727 | 0.9934 | 20 / 20 | 178 |
| GSE186063 | 21,112 | 997 / 1,429 | 1,102 / 1,716 | 2,401 | 25 | 417 | 0.845 | 0.9971 | 20 / 20 | 124 |
| GSE54456 | 19,518 | 1,293 / 1,513 | 1,347 / 1,647 | 2,737 | 69 | 257 | 0.894 | 0.9956 | 20 / 20 | 11 |
| GSE83645 | 20,956 | 1,026 / 1,120 | 1,124 / 1,180 | 2,052 | 94 | 252 | 0.856 | 0.9932 | 20 / 20 | 7 |

No gene was called in opposite directions. Of the 2,050 genes called only by DESeq2, 1,919 (94%) had moderated-t FDR ≤ 0.05 and |log₂FC| < 1: the fold change on log-CPM with a prior count is smaller than the DESeq2 estimate for genes with low counts in one group. Fit times are for one run on a two-core cloud machine and are approximate.

## 5. The meta-analysis of the example with the session fitted by each test

Session GSE54456 with GSE121212, GSE186063 and GSE83645 as comparison datasets; REML with the Hartung–Knapp test; genes measured in at least three cohorts; meta FDR ≤ 0.05 and |pooled log₂FC| ≥ 1. Comparison datasets are fitted by the moderated t whichever test is selected; in the build this was run with, only the session changed with the selected test. Since then the application fits the session by the moderated t as well in every comparison between datasets, so the row for the moderated t is what it reports whichever test is selected.

| Session fitted by | Session up / down | Genes tested | Meta FDR ≤ 0.05 | Signature (up / down) | Shared with the moderated-t signature | Canonical genes in the signature |
|---|---|---|---|---|---|---|
| moderated t (as in the manuscript) | 1,293 / 1,513 | 19,401 | 7,016 | 1,773 (926 / 847) | 1,773 | 20 of 20 |
| voom | 1,340 / 1,653 | 19,401 | 6,847 | 1,757 (915 / 842) | 1,717 | 20 of 20 |
| DESeq2 | 1,347 / 1,647 | 19,401 | 6,861 | 1,762 (913 / 849) | 1,706 | 19 of 20 |

With the session fitted by DESeq2, IL17A leaves the signature (pooled log₂FC 4.20, meta FDR 0.070; with the moderated t 3.23 and 0.017).

## Not done

- The mouse dataset of the example (GSE143688) was not refitted with DESeq2.
- GSE121212 with all six groups and patient as a blocking factor was not fitted with DESeq2 (about 100 model columns).
- The non-skin pool of the calibration study (GSE57945) was not run.
- No simulation with planted effects was run for DESeq2, so its power and its false-discovery proportion with true effects present are not measured here.

## Files

`null.js`, `nullgenes.js`, `per_dataset.js`, `meta.js`: Playwright drivers (paths as on the machine of the run). `null_table_deseq2.csv`, `null_splits_deseq2.csv`, `null_called_genes.csv`, `null_mechanism.json`, `null_R_check.json`, `section4_per_cohort.csv`, `meta_summary.json`, `meta_sig_*.csv`: results.
