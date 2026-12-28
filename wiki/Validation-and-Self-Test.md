# Validation and self-test

## How benchsiDE is validated

Each statistical routine is compared with its reference implementation on inputs that anyone can obtain. The results are recorded in [VALIDATION.md](../VALIDATION.md), with the maximum deviation observed for each check. Four kinds of check are provided:

1. **In-app self-test.** 23 components on a deterministic synthetic dataset (below).
2. **External validation on public data.** The demo dataset in the repository (GEO GSE63310) is analyzed by the application and by R. `validation/reference.R` produces the reference values, and `tests/validation.spec.js` compares them with the application's results (106 checks, 36 of them for DESeq2).
3. **Randomized comparison with R.** Analysis settings drawn at random are run in the application and in an independent R implementation on public datasets (`validation/fuzz/README.md`; for the DESeq2 option, `validation/fuzz_deseq2/README.md`).
4. **Engine checks.** The application's script is run outside a browser on public datasets (`tests/engine/`, 33 checks): every tab and analysis, every export, and the features that do not change statistics (loading, annotation, matching between species, figures).

| Component | Reference |
|---|---|
| TMM normalization | edgeR `calcNormFactors` |
| filterByExpr | edgeR `filterByExpr` |
| Moderated t, moderated F, covariate models, TREAT | limma `lmFit`, `eBayes`, `treat` |
| Random-effects meta-analysis | metafor `rma` |
| voom | limma `voom` (3.66) |
| DESeq2 (Wald test, Cook's distances, independent filtering) | DESeq2 `DESeq`, `results` (1.50.2) |
| CAMERA, FRY | limma `camera`, `fry` |
| MDS | limma `plotMDS` |
| Batch removal (display) | limma `removeBatchEffect` |
| RRHO | Bioconductor RRHO |
| Hypergeometric test, regression, density | R `stats`, scipy, statsmodels |
| Power model | RNASeqPower |

## In-browser self-test

**Validate statistics** runs the suite in your browser:

1. A deterministic synthetic dataset is regenerated from a seeded pseudo-random generator.
2. The dataset is processed by the same functions that the tabs use.
3. The 23 components are compared with reference values computed in R, scipy and statsmodels and embedded in the application.
4. The panel lists every compared value with its reference and tolerance, the reference package versions and the browser engine.

**Download evidence (JSON)** saves the full record. The analysis state is saved before the test and restored afterwards.

## Continuous integration

The repository's test suite runs the self-test, the demo-dataset analysis with pinned results, the external validation, and tests of the network policy and page layout in Chromium, Firefox and WebKit on every commit (54 tests). The engine checks run on macOS on every commit.

## Platform note

TMM's trimming depends on exact ranks of log-ratios. Differences in the last bits of floating-point sums between platforms can change a tie and shift a factor slightly. The implementation reproduces R's summation order.
