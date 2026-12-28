# Gene-set testing

Three tests are offered. They answer different questions, so they can disagree without contradiction.

| Test | Hypothesis type | Question | Uses |
|---|---|---|---|
| ORA (over-representation) | Competitive | Are the significant genes over-represented in the set, relative to all kept genes? | The current DE hit list (up, down or both) |
| GSEA | Competitive | Are the set's genes concentrated at one end of the genome-wide ranking? | All genes ranked by moderated t; significance by sample-label permutation (1,000 permutations for small libraries), which keeps gene–gene correlation. Results are shaded at FDR ≤ 0.25, the GSEA convention. With fewer than about 7 samples per group, or with covariates, the app falls back to gene permutation; because that null gives false sets on data with no true difference, no FDR is reported and the table is a ranking only. |
| FRY | Self-contained | Is the set, as a whole, differentially expressed between the groups? | Per-sample expression of the set's genes |

A competitive test compares the set with the other genes; a self-contained test compares the set with no change. A self-contained test can be significant for a set that is no more affected than the average gene, which is often the case when a large fraction of the transcriptome responds.


**FRY with many covariate columns.** FRY's robust standardization, as in limma, uses the largest squared residual effect, which depends on the basis chosen for the residual space. With a large design (for example 100 columns for a patient covariate in 144 samples), p-values therefore depend on the design parametrisation: in GSE121212, reordering the covariate columns changed limma's own FRY p-values by up to 0.17 (relative), and benchsiDE's differ from limma's by a similar amount. With few covariates, FRY agrees with limma to 2 × 10⁻¹⁰.

## ORA

One-sided hypergeometric test of the overlap between the hit list and each set. The universe is the filtered genes annotated in at least one set of the loaded library (the convention of limma's goana/kegga and clusterProfiler). For heatmap clusters the same universe is the default and the clustered genes are an option; for pattern clusters it is the clustered genes. The test assumes independent genes and is anti-conservative for lists of co-regulated genes; FRY and CAMERA account for gene–gene correlation. FDR by Benjamini–Hochberg across the tested sets.

## GSEA

Weighted Kolmogorov–Smirnov running enrichment score with weight p = 1 (hits weighted by |t|), computed on the moderated t ranking. Significance is by permutation of the sample labels when at least 1,000 distinct labelings exist (about 7 samples per group) and no covariate is selected; the FDR is then the GSEA estimator. Sample permutation recomputes the limma-trend moderated t for every labeling, whichever test is selected in the Differential Expression tab (the result is labelled "sample permutation, moderated t"). With a covariate in the model, under the moderated t or voom, the labels cannot be permuted without breaking the adjustment, so the genes are permuted instead. Otherwise, or with **permute: genes**, the genes are permuted with a seeded generator (1,000 permutations for up to 200 sets, 500 for up to 1,000 sets, 250 above that); no FDR is reported in that mode and the table is a ranking by NES and nominal p. The normalized enrichment score (NES) divides by the mean of same-sign null scores. The smallest attainable p-value is 1/(permutations + 1). The leading edge is the set of member genes up to the running-score extremum.

## FRY

The fast rotation test of limma (`fry`, default settings), a closed-form approximation to ROAST. It reports a directional p-value (coordinated shift up or down) and a mixed p-value (any perturbation, including mixed directions). Two-group fits match limma to machine precision. In fits with several groups, limma's own FRY p-values change when the same samples are listed in a different order, and benchsiDE differs from limma by amounts of that size; the result line and the methods text name the model and covariates used.

## Libraries

Built-in: MSigDB Hallmark, GO Biological Process, Cellular Component and Molecular Function, and Reactome (MSigDB v2024.1), for human and mouse. MSigDB has no rat or pig collections; the rat and pig libraries are the human sets with each member replaced by all of its rat orthologs (MGI) or pig orthologs (Ensembl Compara). They are not curated for those species, genes without a human ortholog are in no set, and the library menu, every result line, the results table and the methods text say that the library is orthology-mapped. A warning is shown when the species of the library differs from that of the data. Any GMT file can be loaded instead.

## Results table

The table on screen shows the first 60 sets. **Download table (CSV)** and **Download table (Excel)** give every tested set with full-precision statistics and the overlap or leading-edge genes, with a sheet of genes per set and a notes sheet (query, test, library and citation, size limits, universe, version). The library and settings are recorded when the analysis runs.

## Set size limits

Only sets with between 5 and 2,000 members present in the filtered data are tested by default. Change the limits with **set size**.

## Supporting displays

| Display | Content |
|---|---|
| Ridgeline | log₂FC distribution within each top set |
| Barcode plot | Positions of set members in the ranking, with the enrichment worm (limma `tricubeMovingAverage`) |
| Set-vs-rest ECDF | Cumulative distributions of the statistic for members and non-members, with the Kolmogorov–Smirnov distance |
| Jaccard heatmap | Pairwise overlap of top sets, to identify redundant results |
| Leading-edge matrix | Which genes drive which GSEA sets |

## Enrichment across contrasts

With three or more groups, **Enrichment across all contrasts** runs FRY independently for every contrast, with BH correction within each contrast, and draws a sets-by-contrasts heatmap. Click a cell for the barcode plot of that set in that contrast. The CSV export contains all sets.

| Setting | Choices |
|---|---|
| contrasts | **all pairs** (default), or **each group vs** one reference group, for example every treatment against the control |
| rows | **top sets by FDR** (default: the 25 sets with the smallest FDR in any contrast; the number can be changed), or **my term groups** |
| cells | **signed −log₁₀ FDR (FRY)** (default), or **NES (GSEA, gene permutation)** |
| print values | writes the value in each cell |

**My term groups.** Write the sets to show in the box, one name per line, under lines that start with `#` and give a group title:

```
# Lipid metabolism
fatty acid metabolic process
triglyceride biosynthetic process

# Wound healing
wound healing
tissue remodeling
```

A name can be the full name of the set (`GOBP_WOUND_HEALING`) or the name without the library prefix and with spaces; case is ignored. **Add as a group** fills in every set whose name contains the words you type (at most 40), for you to prune. Lines that match no set of the loaded library within the size limits are listed under the figure. A set listed twice is shown once.

The FDR of a set does not depend on which rows are shown: it is always computed over all sets of the library in the size window. Rows chosen by hand are a view of the result, not a ranked result. State in the legend how the sets were chosen and how many were tested; the figure caption written by the application gives both.

**NES.** The normalized enrichment score is the weighted running score on the ranking of each contrast (the moderated t; the Wald statistic under DESeq2), divided by the mean same-sign score of 1,000 random gene sets of the same size. It is the value of the GSEA table with **permute: genes**. Gene permutation ignores the correlation between genes, so NES ranks sets and is not a calibrated test (see *GSEA* above). For that reason the figure takes its significance marks from FRY: an asterisk where the FRY FDR is at or below 0.05 in the same direction as the NES. FRY is a self-contained test and GSEA a competitive one, so a set can have a large NES without an asterisk, and the reverse.

## Cluster enrichment

On the Heatmap tab, when rows are ordered by k-means, each cluster is tested by ORA against the loaded library. By default the background is all filtered genes annotated in the library, which shows what each cluster is enriched for; with the clustered genes as background, the test shows what distinguishes the clusters from one another, and a cluster that holds nearly all clustered genes cannot be tested. The export records the background. Because the clusters were selected from the data, these results are descriptive.

## References

Subramanian A et al. (2005) PNAS 102:15545. Wu D et al. (2010) Bioinformatics 26:2176. Wu D and Smyth GK (2012) Nucleic Acids Res 40:e133.
