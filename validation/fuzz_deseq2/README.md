# Random configurations of the DESeq2 option against DESeq2 in R

Run on 16 December 2026 with a 1.0.0 working build (`dist/benchside-offline.html`) in headless Chromium, and with DESeq2 1.50.2 in R 4.5.3. The fixed comparisons of `validation/reference.R` test six designs someone chose; this folder tests designs drawn at random (seed 20261216).

## Design

Five inputs: GSE63310 (9 samples, 27,179 genes in the file); GSE83645 (25 samples, 8,000 genes in the file); GSE54456_sub24 (24 samples, 8,000 genes in the file); GSE186063_sub30 (30 samples, 8,000 genes in the file); GSE121212_sub36 (36 samples, 8,000 genes in the file). GSE63310 is the repository's demo. The four human matrices are the NCBI-generated GEO count files; GSE54456, GSE186063 and GSE121212 were reduced to random subsets of samples (12, 10 and 6 per group), and each human matrix to 8,000 randomly drawn genes with at least one count, to bound the running time. Five synthetic covariates were added to each design: continuous, three-level, continuous with missing values, identical to the groups, and confounded with one group.

For each input, 30 configurations were drawn: the two groups compared; all groups or the two groups in the fit; 0, 1 or 2 covariates from the real and synthetic ones; the threshold test (35%) with |log₂FC| 0.5, 1 or 1.5, or a cut-off of 0, 0.58, 1 or 2; FDR 0.01, 0.05 or 0.10; 0 to 3 excluded samples.

The R reference (`reference.R`) builds each model from the design table: the non-excluded samples of the fitted groups without a missing covariate value; the first fitted group as reference level; covariates with more than two distinct numeric values centred and scaled, the others categorical; columns that are linear combinations of earlier columns removed. The design is passed to `DESeq()` as a formula, and as a matrix only when columns were removed. It fits the genes the application kept (`<load>.kept.txt`), so the expression filter is not part of this comparison. A gene is called at adjusted p ≤ FDR and |log₂FC| ≥ the value drawn; with the threshold test the adjusted p is that of `results(lfcThreshold = , altHypothesis = "greaterAbs")`.

## Results

150 configurations: 147 fitted by both, 3 refused by both, none refused or failed on one side only.

| Input | Fitted by both | Refused by both | Other |
|---|---|---|---|
| GSE63310 | 29 | 1 | 0 |
| GSE83645 | 30 | 0 | 0 |
| GSE54456_sub24 | 30 | 0 | 0 |
| GSE186063_sub30 | 29 | 1 | 0 |
| GSE121212_sub36 | 29 | 1 | 0 |

The three refusals: fewer than two included samples in a group after the exclusions; fewer than two after leaving out samples with a missing covariate value; a covariate that is constant within the fitted samples.

Of the 147 configurations fitted by both, 51 used the threshold test, 86 had covariates, 26 had covariate columns removed as not estimable, 68 had excluded samples and 76 fitted all groups.

| Quantity | Result |
|---|---|
| Samples and model columns | equal in 147 and 147 of 147 |
| Genes called (with direction) | identical in 147 of 147; 179,244 calls in R, 0 only in the application, 0 only in R |
| Genes without a p and without an adjusted p | counts identical in 147 of 147 |
| Dispersion trend type | equal in 147 of 147 (0 not parametric) |
| log₂ fold change, largest absolute difference | 2.8e-03 |
| Wald statistic, largest absolute difference | 1.7e-03 |
| p, largest relative difference | 7.4e-03 |
| Adjusted p, largest relative difference | 7.4e-03 |
| Dispersion prior variance, largest relative difference | 3.6e-05 |

Statistics were compared on about 400 genes per configuration, spread over the matrix (59,847 gene comparisons; 0 with a p on one side only, 0 with an adjusted p on one side only); calls and the counts of genes without a p were compared on all genes. Per configuration: `comparison.csv`.

The log₂ fold change differed by more than 10⁻⁴ in a compared gene of 13 configurations, the Wald statistic by more than 10⁻³ in 1 and p by more than 0.1% in 3; the median over configurations of the largest relative difference in p was 2.4 × 10⁻⁸. The largest difference in log₂ fold change (−0.7207 in the application, −0.7179 in R; p = 0.67 in both) was in GSE83645 with Site and zCont as covariates. Differences of this size are consistent with the different fallback optimizer for genes whose standard iteration fails (wiki, Differential expression, "DESeq2", item 3). No call changed.

## Defect found

In the first run a two-group configuration without covariates differed in 1 call and in 3 genes without a p-value. The cause was in the reference, which passed every design as a matrix: for a two-level formula design `results()` keeps genes whose Cook's outlier lies in the group with the lower counts, and it cannot apply that rule to a matrix. The reference now passes a formula whenever no column was removed. The same reading showed a defect in the application: with two groups and a covariate removed as not estimable, the model is `~ group` but the two-level rule was not applied. This is fixed (CHANGELOG, "DESeq2: fold-change threshold test"), and both sides were run again from the start; the numbers above are from that run.

## How to run

```
python3 validation/fuzz_deseq2/gen_configs.py tests/engine/data tests/engine/designs demo 20261216   # needs tests/engine/fetch_data.py
node validation/fuzz_deseq2/run_app.js dist/benchside-offline.html kept    # the genes the application keeps
node validation/fuzz_deseq2/run_app.js dist/benchside-offline.html         # every configuration in the application
(cd validation/fuzz_deseq2 && Rscript reference.R)                         # the same in R
python3 validation/fuzz_deseq2/compare.py
```

`gen_configs.py`, `run_app.js`, `reference.R` and `compare.py` write to `validation/fuzz_deseq2/work/`, which is not kept in the repository; `configs.json`, `comparison.csv` and `summary.json` here are copies from the run reported above.
