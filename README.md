# benchsiDE

Differential expression and cross-dataset analysis of RNA-seq counts in the web browser, in a single HTML file.

- Application: <https://www.benchside.org>
- User guide: [docs/user-guide.md](docs/user-guide.md) (also at <https://www.benchside.org/guide.html>)
- Knowledgebase: [wiki/Home.md](wiki/Home.md) (also on the repository wiki)
- Validation record: [VALIDATION.md](VALIDATION.md) and [VALIDATION_REPORT.md](VALIDATION_REPORT.md)
- Changes: [CHANGELOG.md](CHANGELOG.md)

Current version: 1.0.0 (2026-12-28).

benchsiDE performs normalization, differential expression, gene-set testing, module discovery, co-expression analysis and cross-dataset comparison in the browser. Expression data are read locally and are not transmitted; the page's security policy refuses network connections. Each statistical routine is checked against its reference implementation, and a self-test can be rerun in any browser from the application header.

## Properties

| Property | Detail |
|---|---|
| Local computation | No server component and no upload. A Content-Security-Policy forbids the page from opening network connections. The offline build makes no network requests. |
| Checked statistics | TMM normalization and filterByExpr (edgeR); moderated t, moderated F, voom, covariate models, TREAT, CAMERA and FRY (limma); the DESeq2 Wald analysis (DESeq2); random-effects meta-analysis (metafor); RRHO; hypergeometric, Kolmogorov–Smirnov and regression tests (scipy, statsmodels). Checked on a synthetic dataset, on the public demo dataset GSE63310, on further public datasets and by randomized comparison with R; see [VALIDATION.md](VALIDATION.md). |
| In-browser verification | **Validate statistics** regenerates a deterministic dataset and compares 23 components with embedded reference values, listing every compared value and its tolerance. |
| Reproducibility | Seeded randomness throughout; version-stamped session files; self-contained HTML reports; methods text generated from the settings used, with citations; DESeq2 script export for R. |

## Quick start

1. Open <https://www.benchside.org>, or download `index.html` or `benchside-offline.html` from the latest [release](https://github.com/jyaron/benchsiDE/releases).
2. Drop an expression matrix (genes in rows, samples in columns) onto card 1, and optionally a design file onto card 2. The files of a sequencing-service delivery (for example Plasmidsaurus: expression matrix with its summary tables) can be dropped together.
3. Choose the species (human, mouse, rat or pig have built-in annotation), review the detected settings and groups, and click **Analyze**.

The demo dataset is built into the page: **Load example data** on the start screen loads it, and **Take the guided tour** walks through the page with it. The included demo dataset (`demo/GSE63310_counts.tsv`, `demo/GSE63310_design.tsv`; mouse mammary epithelium, GEO GSE63310) is the dataset of the published limma-voom workflow. Tutorial A of the user guide walks through it with the expected results at each step.

## Features

| Area | Content |
|---|---|
| Input | Counts, normalized or log-scale values; symbols, Ensembl or Entrez identifiers; built-in annotation for human, mouse, rat and pig; design file in either orientation, or groups read from the sample names (automatic, or by a sample-name syntax in which the user assigns the parts of the names); sequencing-service deliveries with separate sample tables; time factors and two-factor designs recognised; design check for confounded factors |
| Quality control | Library size, detected genes, PCA with loadings, MDS, dendrogram, sample correlation, RLE, expression density, library complexity, sample identity (sex) check, biotype composition, power estimation |
| Normalization and filtering | TMM or library-size CPM; filterByExpr or CPM threshold; display-only batch removal |
| Differential expression | Moderated t and voom with covariates (categorical, continuous, blocking), Welch t; fold-change threshold test (TREAT; DESeq2 lfcThreshold); moderated F; interaction contrasts; two-factor comparison at each time point; all-pairs contrasts, UpSet and Venn with gene lists passed to the heatmap and enrichment; sortable results table; diagnostic plots |
| Gene Explorer | Single-gene plots with pairwise statistics; multi-gene comparison with significance marks from the DE model or Welch tests; the same gene in comparison datasets |
| Gene-set testing | Over-representation, GSEA (sample permutation, or preranked for ranking only), FRY; MSigDB Hallmark, GO (BP, CC, MF) and Reactome for human and mouse, the same sets transferred through orthologs for rat and pig (marked as such), or any GMT file; enrichment across all contrasts; download of every tested set |
| Patterns and heatmaps | Genes that differ between groups clustered by the shape of their profile (k-means), with a panel and a description per pattern, a heatmap grouped by pattern, a sortable gene table and enrichment of a pattern; a map of the clustered genes (PCA); one volcano for a whole time course with the genes called at each time point; heatmap clusters; k chosen by the user or automatically (silhouette), with a plot of k |
| Co-expression | Gene–gene correlation with slope and p; WGCNA-style hub connectivity; network views, exportable to Cytoscape; sample traits |
| Discovery | Module screen over gene families, HGNC gene groups and gene-set libraries; CAMERA (two groups) or seeded permutation (more groups) |
| Cross-dataset | Any number of datasets within memory, each analysed on its own; matching by symbol, by one-to-one orthologs among human, mouse, rat and pig, or by a custom map; homology families for genes without a one-to-one ortholog; random- and fixed-effect meta-analysis (REML with Hartung–Knapp by default) with heterogeneity and leave-one-out; fold-change and t concordance, RRHO, forest plots; signature replication in other datasets; hub preservation |
| Autopilot | One declared comparison and a set of questions (what changes, which processes, which genes, how it unfolds, whether it replicates, whether it holds up): quality-control flags that must be acknowledged, recorded choices, one figure per question at print size, a PowerPoint file with movable panels and editable panel letters, tables, captions and a decision log |
| Output | Figures as SVG or PNG, as shown or at print size (millimetres, type in points); data workbooks arranged for GraphPad Prism; composite figures; CSV and Excel tables; HTML report; session files; methods text. Results computed on request are marked out of date when the samples, groups or contrast change. |

## Repository layout

| Path | Content |
|---|---|
| `index.html` | The application (loads Plotly.js from its CDN, pinned by an integrity hash) |
| `scripts/build_offline.py` | Builds `dist/benchside-offline.html` with Plotly.js embedded (checksum-pinned) |
| `scripts/embed_pptxgen.py` | Embeds PptxGenJS (PowerPoint and zip writer, checksum-pinned) in `index.html` |
| `scripts/embed_demo.py` | Embeds the demo dataset in `index.html` for **Load example data** and the guided tour |
| `scripts/build_guide.py` | Builds `dist/benchside-guide.html` from `docs/user-guide.md` |
| `scripts/build_orthology.py` | Rebuilds the pig annotation, the ortholog tables, the rat and pig members of the homology families and the rat and pig gene-set libraries from their sources |
| `scripts/publish_wiki.sh` | Copies `wiki/` to the repository wiki |
| `docs/` | User guide |
| `wiki/` | Knowledgebase source |
| `demo/` | Public demo dataset |
| `validation/` | R reference script and comparison runner for the external validation; records of the validation studies; randomized comparison with R (`validation/fuzz/`; DESeq2: `validation/fuzz_deseq2/`); DESeq2 on null data and on planted effects (`validation/deseq2_null/`, `validation/deseq2_planted/`) |
| `tests/` | Playwright test suite (Chromium, Firefox, WebKit) |
| `tests/engine/` | Engine checks: the application's script run outside a browser on public datasets (35 checks) |
| `benchmark/` | Timing benchmark records |

## Running the tests

Browser tests:

```bash
npm install
npx playwright install --with-deps
python3 scripts/build_offline.py
npm test
```

Engine checks (macOS; they use the JavaScriptCore shell of the operating system, and Python with numpy, pandas, scipy and statsmodels):

```bash
python3 tests/engine/fetch_data.py
python3 tests/engine/run_checks.py
```

Both run in continuous integration on every push.

## Authors

Sepideh Nezhadi, Kaushal Rege and Jordan R. Yaron (corresponding author).

## Citation

See `CITATION.cff` (GitHub shows it under **Cite this repository**). Cite the version used, which the application shows in its header and in the methods text. A manuscript is in preparation.

## License

The benchsiDE code is released under the GNU General Public License, version 3 or (at your option) any later version (GPL-3.0-or-later; see [LICENSE](LICENSE)). Its statistical routines are derived from limma, edgeR, metafor and R, which are GPL software. It is distributed without any warranty. Embedded third-party resources retain their own terms; see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
