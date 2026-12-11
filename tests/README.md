# Tests

The Playwright suite runs in Chromium, Firefox and WebKit, on the online build and the offline build (54 tests, 18 in each browser).

| File | Content |
|---|---|
| `selftest.spec.js` | The in-app numerical self-test (21 components compared with embedded edgeR, limma, metafor, scipy and statsmodels references); the demo dataset (GSE63310) analysed with TMM normalization and voom under both filter modes, against results pinned from an independent R analysis; the **Validate statistics** button |
| `validation.spec.js` | The external validation: the demo dataset analysed by the application and compared with the R reference values in `validation/gse63310_reference.json` (70 checks; see `VALIDATION.md`) |
| `privacy.spec.js` | The Content-Security-Policy: no request other than the page and the pinned plotting library; a network request made from the page is refused |
| `layout.spec.js` | On every tab and at three window widths, each control is on the same line as the text that names it; a group dragged in the sample bar takes the position at which it is dropped; the signature replication plot exports at print sizes; a figure's axes can be exchanged, exported and restored; a dataset keeps its colour across figures; an exported SVG has no path closed twice; the sample labels of the PCA plot stay inside the plot; the Group Patterns view draws a panel per pattern, a heatmap grouped by pattern and a sortable gene table; a plot's figure is saved with a caption file, and at print size colour bars are small and the network fills the figure |
| `freeze.spec.js` | Regression tests of features added up to the 1.0.0 release candidates |

`engine/` holds the engine checks, which run the application's script outside a browser on public datasets; see `engine/README.md`.

Run locally:

```bash
npm install
npx playwright install --with-deps
python3 scripts/build_offline.py
npm test
```

The self-test references were generated with edgeR, limma, scipy and statsmodels on the deterministic synthetic dataset that the self-test regenerates in the browser (seeded pseudo-random generator, integer arithmetic). The package versions are recorded in the self-test evidence file.

## Timing benchmark

For comparisons with other tools on a user's own files, the line above the dashboard after **Analyze** gives the time to read and parse the dropped files and from **Analyze** to the first display, excluding the time spent on the review step.


`npm run bench` runs `tests/bench/benchmark.spec.js` in Chromium, Firefox and WebKit, one browser at a time, on the offline build. It times a fixed analysis (load and normalize, moderated t, voom, FRY, GSEA with 1,000 permutations, hub screen, plot rendering) on deterministic synthetic datasets of 20,000 genes and 6, 24, 96 and 192 samples: one warm-up and 5 timed repetitions each. Results are written to `bench-results/`: a JSON file per browser and a `_runs.csv` with every run of every step (warm-up flagged), in milliseconds as measured. `BENCH_REPS` and `BENCH_SIZES` (for example `BENCH_SIZES=6,24`) change the defaults. The same benchmark runs in any browser from **Validate statistics → Timing benchmark…**, which also exports the datasets for use in other tools. Timings on shared CI runners are not reproducible and are not reported.
