# Engine checks

These checks run the application's script in Apple's JavaScriptCore shell (`jsc`, present on every Mac) with a minimal stub page and a stub Plotly that records every plot specification. They test computation, the generated plot specifications and the export files. They do not test rendering, layout or browser behaviour; those are covered by the Playwright tests in `tests/`.

1. `python3 tests/engine/fetch_data.py` downloads the public GEO count matrices listed in `datasets.json` into `tests/engine/data/` (not committed) and verifies their checksums.
2. `python3 tests/engine/run_checks.py` runs every check; `--only NAME` runs one. Each line reports PASS or FAIL with the values compared.

Design files in `designs/` were built from the GEO sample annotations; their provenance is described in `datasets.json`.

## Checks

| Check | What it tests |
|---|---|
| `core` | External validation (106 checks, including DESeq2) and self-test (23 components) in the engine; no error on any tab |
| `interaction` | Interaction contrasts against stored limma results on GSE143688 |
| `cross_dataset` | Meta-analysis default, model-based intervals, homology-family dot plot over all datasets, meta-analysis ORA vs hypergeometric |
| `figures_and_qc` | Angled-label margins, very-low-depth exclusion, module heatmap layout, volcano selection, Prism export, session round trip |
| `discovery_text` | Captions of Discovery figure exports name the test; the covariate note appears when DE covariates are selected |
| `rc_fixes` | Defects found in the 1.0.0-rc.1 check, kept fixed |
| `covariates_treat` | 1.0.0-rc.2: voom with covariates and TREAT against limma (contrasts.fit workflow), plus the user-facing text; with voom and TREAT selected, the session's entry in comparisons between datasets is the ordinary moderated t of the same design (one test across datasets) and the selected test is left as it was |
| `venn_labels` | Long contrast names are wrapped and anchored away from each other, so that the set labels cannot overlap |
| `angled_labels` | Slanted group labels lean towards the side with room, so a long last group name is not hidden at the edge |
| `signature_transfer` | Mouse imiquimod signature scored in two human psoriasis cohorts (two datasets: the Hartung-Knapp pooled test on 1 df is expected not to reach p <= 0.05, which the check also confirms): scores recomputed independently, Hedges' g against the formula used by metafor escalc("SMD"), pooling through the metafor-validated meta-analysis, family rescue of genes without a one-to-one ortholog, verdicts, and determinism of the seeded random signatures |
| `export_full_names` | Figure data exports give full pathway and group names, not the shortened or wrapped labels drawn on the axis |
| `relabel_reorder` | Renaming and reordering groups (session and comparison datasets), hiding the sample list, reordering datasets |
| `compare_stats` | Multi-gene comparison: brackets from the DE model equal the DE table; Welch/Holm brackets; Statistics sheet; up to 30 genes; volcano selection survives redraws |
| `sample_names_design` | Repeated column names, group guessing from names, time factor chosen as the grouping, sample toggles recompute |
| `two_factor` | Combined grouping (Treatment x Day): per-level contrasts equal the DE tab's contrast; the interaction F with one contrast equals t^2 of the Interaction card (checked against limma); a crossed time design defaults to the combination |
| `export_series_names` | Every drawn figure's data export names its series; ridgeline Prism sheet = one column per gene set with all its genes |
| `gene_lists_detable` | Venn region -> heatmap / enrichment (identical to the same genes pasted), DE table sorted over all significant genes |
| `enrichment_dot_export` | ORA dot plot: no zero-overlap sets drawn; export in drawn order with overlap, p, FDR and genes; GSEA leading edges |
| `app_sweep` | Every tab and analysis on two public datasets: no exceptions, no NaN/undefined in the page or in plotted values, statistics drawn on a figure are in its data export, and every figure exports data |
| `stale_results` | After a sample is excluded: results that need Run are marked out of date until rerun; inexpensive ones recompute |
| `enrichment_table_export` | The enrichment results table downloads (CSV and Excel) hold every tested set, not only the 60 shown, for ORA, GSEA and FRY, with no NaN; ORA fold enrichment = overlap / expected; the workbook opens as a valid xlsx |
| `export_audit` | Every export button, after every analysis has been run (group and gene-set names containing commas and quotes): each file is written without error, parses as CSV with one value per column, holds no NaN/undefined/markup; every figure's Excel export is a valid workbook; after a sample is excluded, exports of results that need a Run click are refused and inexpensive results are recomputed before export |
| `kmeans_k` | Heatmap and expression patterns: a k chosen by the user is used; auto k is unchanged (mean silhouette, k = 2-10); the elbow plot's within-cluster sum of squares and mean silhouette equal independent computations from the clusters drawn; the elbow plot shows 0 on both axes and its data export names both series |
| `group_order` | Group order set by dragging (orderAfterDrop + setGroupOrder) equals the same order reached with the arrows; no statistic changes; the contrast is kept; the order is saved in the session; comparison datasets likewise; numeric (time) groups are not reordered |
| `axes_cluster_enrichment` | Category axes have no zero line through the first category; the enrichment dot plot shows 0 and pads its rows; heatmap cluster enrichment against all filtered genes equals the Enrichment-tab test of the same gene list, and against the clustered genes a cluster holding >= 90% of them is reported as untestable |
| `service_delivery` | A sequencing-service delivery (count + CPM columns per sample, summary tables naming the samples): count columns used, CPM ignored; samples named and ordered by number; design built from the labels; DE identical to the same counts loaded as a plain matrix with a design file; any one summary table suffices; the matrix alone loads with a warning; a summary table on the design zone re-reads the matrix; the same for comparison datasets |
| `cross_species_pig_rat` | Built-in pig annotation decodes reference, breed-assembly and Entrez IDs; comparison datasets of rat and pig are matched to a human session only through one-to-one orthologs (session counts relabelled, so fold changes agree); homology families are used only for the pair of species compared; placeholder names are decoded |
| `gene_sets_rat_pig` | Rat and pig libraries are the human MSigDB sets mapped to orthologs: same set names, every one-to-one ortholog of a human member is in the mapped set, the mapping is stated where the library is loaded, in the results line, the methods text and the table notes; on a human dataset relabelled as rat, enrichment with the rat Hallmark library reproduces the human result |
| `cross_species_named_genes` | A session gene whose name is not a symbol of the session species has no ortholog: the comparison dataset's gene of the same name is shown, marked as not a verified ortholog, with the reason and the homology family |
| `accept_gene_names` | Names in a matrix that are human symbols but not symbols of its species (provider annotation): off by default; when accepted (session, after analysis, or for one comparison dataset) such a gene is matched one to one to the human gene, joins its homology family and its gene sets, and is reported as such; other matches are unchanged |
| `sample_name_syntax` | Sample names made of parts: the user chooses which parts define the groups, at data loading and for comparison datasets; applied by default only when the automatic reading gives no usable groups; a design file takes over |
| `print_size_export` | Figure export at print size: size in mm, type in points, panel fitted to the number of groups, brackets re-stacked, screen figure unchanged, PNG resolution and SVG size recorded in the file |
| `summary_figure_caption` | Summary figure: panel d is the enrichment dot plot only for a current over-representation or GSEA result (not FRY, which draws no dot plot, and not a result that is out of date); the caption names the test that was run and describes the heatmap as drawn (gene source and row order) |
| `default_test` | The test a dataset starts with: the moderated t for raw counts (voom and DESeq2 offered) and for other input (voom and DESeq2 not offered); a test chosen by the user is kept when the data are analysed again; a new matrix starts with the moderated t again; the session records the test |
| `group_removal_axis` | Excluding every sample of a group removes it from the x axis of the gene plot, the multi-gene comparison, the expression patterns and the module score, and from a two-factor design's levels; categorical axes close up, numeric axes keep their values |

The checks run on macOS in continuous integration (`.github/workflows/ci.yml`, job `engine`). Checks that compare with reference statistics use scipy and statsmodels.
