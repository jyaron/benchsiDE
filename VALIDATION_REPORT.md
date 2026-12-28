# benchsiDE validation report (1.0.0)

This report summarizes the end-to-end validation of benchsiDE on public data. Detailed results for each part are in `validation/study/`: VAL_DE.md (differential expression against limma, edgeR and DESeq2), VAL_ENR.md (gene-set tests, Discovery, clustering), VAL_XDS.md (cross-dataset comparison and meta-analysis), VAL_CAL.md (false-positive calibration on null data and positive controls) and VAL_UNT.md (Gene Explorer, Patterns, QC, power, input handling, sessions, exports). The study tested 0.22.0-beta.

## Release 1.0.0

Release 1.0.0 contains the changes made after the signature-transfer study below: loading of sequencing-service deliveries, the sample-name syntax, pig annotation, ortholog matching and homology families among human, mouse, rat and pig, gene-set libraries for rat and pig, gene names used as given, the enrichment table download, out-of-date notices, the choice of k with an elbow plot, and figure export at print size. These change how data are read, how genes are matched and how figures are drawn; they do not change a statistical routine, and they were not compared with R. They are covered by the engine checks (`tests/engine/`, 33 checks, listed in `tests/engine/README.md`), which run the application's script on public and synthetic data:

- The ortholog tables, the pig annotation and the rat and pig gene-set libraries are rebuilt from their sources by `scripts/build_orthology.py`, which reproduces the embedded tables. A human dataset relabelled with rat orthologs gives the human enrichment result with the rat library.
- A synthetic sequencing-service delivery loaded from its files gives the library sizes of its count columns, and groups read by the sample-name syntax give the identical analysis to the same grouping supplied as a design file.
- The caption saved with the summary figure names the gene-set test that was run and describes the heatmap as drawn.
- Two sweeps run every tab and analysis and click every export button on public datasets: no error, no undefined or non-finite value on the page, in a plot or in an exported file, and each statistic drawn on a figure is in its data export.

Continuous integration runs the browser tests (54 tests: self-test, external validation, network policy and layout, in Chromium, Firefox and WebKit on both builds) and the engine checks on every push. Two limits apply: the rat and pig gene-set libraries are human sets transferred through orthologs and are not curated for those species, and the print-size figure layout was verified in the engine by its layout values, not by inspection of rendered figures in each browser.

## Release candidate 1.0.0-rc.3

Signature transfer with homology families and pooled replication: scores agree with an independent recomputation to 3e-15, Hedges' g and the pooled estimate with metafor 5.0.1 to 3e-13; replication calls stayed within the binomial bound in three null settings (random mouse signatures in four human psoriasis cohorts, 200 replicates each at two signature sizes; the real imiquimod signature in 100 sets of healthy-skin splits). Details: `validation/rc3/SIGNATURE_TRANSFER.md`.

## Release candidate 1.0.0-rc.2

Covariates with voom and the TREAT test were added and checked against limma in 80 configurations on two public datasets, including the analysis of the limma/Glimma/edgeR workflow article, and calibrated on 300 null splits of healthy skin (`validation/rc2/RC2_DE.md`). The external validation has 70 checks.

Randomized comparison with R (`validation/fuzz/README.md`): 1,146 randomly drawn differential-expression configurations on 13 inputs (three seeds), with the application's summary, methods text, CSV header and captions checked against the fitted model; 125 comparison-dataset configurations; 31,650 over-representation tests; FRY in 791 configurations; 400 random designs for the Gene Explorer tests; 3,000 meta-analysis cases in six model and test variants against metafor. All fitted configurations gave identical calls; FRY differs from limma only in designs where limma's own FRY result changes when the samples are reordered, and by comparable amounts. The defects this found are listed there and in the CHANGELOG. The README also maps every result-producing path to its checks.

## Release candidate 1.0.0-rc.1

The frozen 1.0.0-rc.1 build was checked again in full: R parity (1,096 checks, `validation/freeze/PARITY_FREEZE.md`), null calibration and binomial-thinning simulation (499 checks, including a non-skin null pool, GSE57945; `CALIBRATION_FREEZE.md`) and regression against the 0.23.0 baseline (227 checks; `REGRESSION_FREEZE.md`). The results are summarized in VALIDATION.md ("Release candidate 1.0.0-rc.1"). Interaction contrasts were checked against limma on GSE143688 (`INTERACTION.md`), REML and Hartung-Knapp meta-analysis against metafor (`META_REML_HK.md`), and every literal-valued check in the earlier study was traced (`CHECK_PROVENANCE.md`). The sections below describe the earlier study.

## Data

GSE54456 (90 psoriasis, 81 normal skin), GSE121212 (psoriasis and atopic dermatitis, lesional and non-lesional, paired by patient), GSE186063 (lesional and non-lesional; pairs inferred from GEO metadata and labelled as inferred), GSE83645 (5 patients, uninvolved skin and lesional sites), GSE41745 (2 lesional, 3 non-lesional after one sample missing from the count matrix), and GSE63310 (mouse mammary cell types; the external-validation dataset).

## Checks

| Part | Checks |
|---|---|
| DE vs R | 1481 |
| Cross-dataset | 343 |
| False-positive calibration | 787 |
| Gene-set tests | 652 |
| Previously untested analyses | 140 |

The external validation (48 checks against R on GSE63310; 59 since the hub-neighbourhood, hub-across-datasets and sample-trait checks were added) and the in-app self-test (19 components; 21 from 1.0.0-rc.1) pass in full.

## Feature status

| Analysis | Status | Basis |
|---|---|---|
| Filtering (filterByExpr, CPM) | Validated | edgeR parity; external validation |
| TMM normalization, edgeR log-CPM | Validated | edgeR parity |
| Moderated t (limma-trend), full design or two groups | Validated | limma parity on GSE63310 and four psoriasis datasets; FDR approximate at ≤ 3 per group (warning shown) |
| voom | Validated | limma parity, with and without covariates (contrasts.fit workflow; from 1.0.0-rc.2) |
| Covariates and blocking factors | Validated | limma parity including paired designs; moderated t and voom |
| TREAT (fold-change threshold test) | Validated | limma treat() parity in 40 configurations; calibrated on 300 null splits (from 1.0.0-rc.2) |
| DESeq2 Wald test and threshold test (from 1.0.0) | Agrees with R; more false calls than the limma tests on skin data | DESeq2 1.50.2 parity in six fixed designs, six threshold-test configurations and 147 random configurations; on null splits and on planted effects it called more genes without an effect than the moderated t and voom (stated with every DESeq2 result; VALIDATION.md) |
| Welch t (per gene) | Validated | scipy and R t.test parity; constant genes untestable as in R (from 1.0.0-rc.1) |
| Moderated F (Patterns) | Validated | limma parity |
| ORA | Validated | scipy parity; anti-conservative for co-regulated lists (stated) |
| FRY | Validated | limma parity, including covariates and full design; with very many covariate columns p depends on the design parametrisation, as in limma |
| GSEA, sample permutation | Validated | calibrated on null splits; conservative; reported at FDR ≤ 0.25 |
| GSEA, gene permutation | Exploratory | not calibrated; ranking only, no FDR reported |
| CAMERA / Discovery screen | Validated, low power | limma parity; calibrated; no module at FDR ≤ 0.05 on six psoriasis contrasts |
| Discovery, more than two groups | Exploratory | permutation test with a p-value floor |
| Meta-analysis, REML + Hartung-Knapp (default from 1.0.0-rc.1) | Validated, low power with 2–4 datasets | metafor parity; within the null bound in all 12 configurations (2–5 datasets, 3–10 per group) and FDR controlled under heterogeneous effects; power 0–0.1% with 2–3 datasets (stated in the app) |
| Meta-analysis, DerSimonian-Laird or REML with z test; fixed effect | Validated, exploratory | metafor parity; above the null bound with 4–5 datasets of 3 per group (fixed effect at 3 per group throughout) and FDR 8–30% when true effects differ between datasets |
| Consensus vote count | Descriptive | no pooled test |
| t and log₂FC correlation between datasets | Validated | numpy parity |
| RRHO map | Descriptive | RRHO package parity; p-values assume independent genes |
| Signature transfer | Validated | positive control separates groups; direction required |
| Mouse–human orthologs | Validated | MGI one-to-one pairs |
| Orthologs and homology families with rat and pig (from 1.0.0) | Checked | tables reproduced from MGI and Ensembl Compara by script; engine checks |
| Gene-set libraries for rat and pig (from 1.0.0) | Descriptive | human MSigDB sets transferred through orthologs; not curated for the species; marked in the app |
| Gene names used as given (from 1.0.0) | Descriptive | pairing rests on the provider's annotation; marked in the app |
| Interaction contrasts (from 1.0.0-rc.1) | Validated | limma parity on GSE143688, 12 fits (t 4.6e-13; counts exact) |
| Hub module preservation | Validated | WGCNA parity in 15 hub × dataset combinations |
| Heatmap clustering, k-means, silhouette auto-k | Descriptive | row-order invariant; silhouette as cluster::silhouette |
| Gene Explorer tests (ANOVA, Kruskal-Wallis, Welch/Holm) | Validated | scipy/statsmodels parity |
| Co-expression r, slope, p, FDR | Validated | R parity |
| Power calculator | Validated | RNASeqPower parity; pilot CV now biological CV |
| QC (MDS, RLE, densities, saturation) | Validated / descriptive | limma plotMDS parity; densities vs R KDE |
| Excel/Prism export | Checked | 185 plot exports in four configurations (1.0.0-rc.1 regression) |
| Browser behaviour | Checked in part | from 1.0.0-rc.1, self-test, external validation, network policy and layout in Chromium, Firefox and WebKit in continuous integration; in the earlier study, self-test 19/19 in Chrome 154 (macOS) |

*Validated*: agrees numerically with the reference implementation and behaves as expected on null and positive-control data. *Descriptive*: the output is a display or summary without a calibrated test. *Exploratory*: a test whose error rate is not controlled; results are labelled in the app.

## Real-browser check

The in-app self-test was run by the author in Chrome 154 on macOS with the GSE54456 matrix loaded: all 19 components reproduced their references (111 ms). The automated browser runs could not be performed in the validation environment.

## Not assessed

Behaviour in other browsers (Firefox, Safari, Edge) and the browser run of the external validation and of the full analysis workflow; edgeR quasi-likelihood (used for comparison only, not implemented; DESeq2 was added as an option after this study and is validated separately, see VALIDATION.md, "DESeq2"); Discovery on designs with more than two groups beyond the permutation floor; every plot's Excel export. Each part's own limits are listed in its report.

## Reproducing

The R reference script for the external validation is `validation/reference.R`; `validation/compare.js` runs the comparison in the page and is used by `tests/validation.spec.js` in CI. The study's scripts are referenced from each report in `validation/study/`.
