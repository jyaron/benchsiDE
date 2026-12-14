# Tests

The Playwright suite runs in Chromium, Firefox and WebKit, on the online build and the offline build (102 tests, 34 in each browser).

| File | Content |
|---|---|
| `selftest.spec.js` | The in-app numerical self-test (23 components compared with embedded edgeR, limma, DESeq2, metafor, scipy and statsmodels references); the demo dataset (GSE63310) analysed with TMM normalization and voom under both filter modes, against results pinned from an independent R analysis; the **Validate statistics** button |
| `validation.spec.js` | The external validation: the demo dataset analysed by the application and compared with the R reference values in `validation/gse63310_reference.json` (106 checks, 36 of them for DESeq2; see `VALIDATION.md`) |
| `discovery.spec.js` | Discovery: CAMERA p-values with the estimated and with the fixed inter-gene correlation equal limma's on five modules of the demo dataset; the fixed setting shows its warning and the estimated-correlation p in cards and CSV, and is named in captions and methods text and saved with the session; the module heatmap orders samples by group and labels its axis; the heatmap at a capped height names every row. |
| `deseq2.spec.js` | The DESeq2 option as the user sees it: offered for counts only, where it is the starting test; the genes called and the genes without a p or an adjusted p equal those of DESeq2 in R on the demo; a second contrast reuses the fit; the note, the methods text and the CSV export (Wald statistic, `NA` where DESeq2 gives none); the threshold test is not offered; the session keeps the test; genes that switch on are called, and large changes that are not called are named; the depth flag is raised when the first principal component follows library size and not on the demo |
| `privacy.spec.js` | The Content-Security-Policy: no request other than the page and the pinned plotting library; a network request made from the page is refused |
| `layout.spec.js` | On every tab and at three window widths, each control is on the same line as the text that names it; a group dragged in the sample bar takes the position at which it is dropped; the signature replication plot exports at print sizes; a figure's axes can be exchanged, exported and restored; a dataset keeps its colour across figures; an exported SVG has no path closed twice; the sample labels of the PCA plot stay inside the plot; the Group Patterns view draws a panel per pattern, a heatmap grouped by pattern and a sortable gene table; a plot's figure is saved with a caption file, and at print size colour bars are small and the network fills the figure; the covariates to adjust for are compact chips; the course volcano places each gene at its largest change, its counts equal those of the contrast engine, a bar opens one comparison, the gene map holds every clustered gene, and the PCA of an ordered design carries the path through the group means; a click on the hub plot selects the gene, the selected genes can be the hubs of the network, and the table can list the candidates |
| `autopilot.spec.js` | Autopilot from declaration to files: the calls and the robustness counts equal those of the contrast engine; the figures cannot be made before the quality-control flags are acknowledged; changed choices are marked in the captions and the decision log; k-means rows for the heatmap are offered and recorded; the gene panels carry the declared test's statistics; the Discovery figure is made only when a module reaches FDR 0.05 and the question is otherwise listed as not answered with the counts; the gene step offers stated rules, fills the list by each rule, records the rule and lists what to check for each gene; every panel has its declared size in millimetres; the PowerPoint file has a page-sized slide per figure with one picture per panel at its printed size, letters as text boxes in Arial and the caption in the notes; the archive holds the tables and the log; the session's display settings are restored and no request is made |
| `freeze.spec.js` | Regression tests of features added up to the 1.0.0 release candidates |

`engine/` holds the engine checks, which run the application's script outside a browser on public datasets; see `engine/README.md`.

Run locally:

```bash
npm install
npx playwright install --with-deps
python3 scripts/build_offline.py
npm test
```

The self-test references were generated with edgeR, limma, DESeq2, scipy and statsmodels on the deterministic synthetic dataset that the self-test regenerates in the browser (seeded pseudo-random generator, integer arithmetic). The package versions are recorded in the self-test evidence file.

## Timing benchmark

For comparisons with other tools on a user's own files, the line above the dashboard after **Analyze** gives the time to read and parse the dropped files and from **Analyze** to the first display, excluding the time spent on the review step.


`npm run bench` runs `tests/bench/benchmark.spec.js` in Chromium, Firefox and WebKit, one browser at a time, on the offline build. It times a fixed analysis (load and normalize, moderated t, voom, FRY, GSEA with 1,000 permutations, hub screen, plot rendering) on deterministic synthetic datasets of 20,000 genes and 6, 24, 96 and 192 samples: one warm-up and 5 timed repetitions each. Results are written to `bench-results/`: a JSON file per browser and a `_runs.csv` with every run of every step (warm-up flagged), in milliseconds as measured. `BENCH_REPS` and `BENCH_SIZES` (for example `BENCH_SIZES=6,24`) change the defaults. The same benchmark runs in any browser from **Validate statistics → Timing benchmark…**, which also exports the datasets for use in other tools. Timings on shared CI runners are not reproducible and are not reported.
