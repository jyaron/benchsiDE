# Autopilot

**Autopilot** (header) takes one comparison, a set of questions you tick, and makes one figure per question. It saves the figures as a PowerPoint file in which every panel can be moved, as image files, and with the tables, captions, methods text and a decision log.

Autopilot adds orchestration, not statistics. Every panel is a plot of the tabs, drawn by the same code with the declared settings and laid out again at its size on the page. The only computations of its own are the two robustness counts described below, which repeat the comparison with the contrast engine of the Differential Expression tab.

## The four steps

| Step | What happens |
|---|---|
| 1. Declare | You choose the two groups, the FDR and \|log₂FC\| thresholds, the questions, the gene-set library with the sizes of the sets tested (10 to 500 genes by default), the heatmap of the top genes (25 to 200 genes; rows ordered by hierarchical clustering or grouped into k-means clusters, with k chosen by silhouette or set from 2 to 8) and the figure format. The window states which group a positive log₂ fold change refers to; if the group named as the reference reads like a treatment and the other like a control, it says so and offers **Swap the two groups**. The test, covariates and variance model are those set in the Differential Expression tab and are shown; to change them, close the window and change them there. Nothing has been computed yet. |
| 2. Check | The analyses run. The window then shows the number of genes called and the quality-control flags. If there is a flag, the figures cannot be made until you tick that you have read the flags. To act on a flag instead (exclude a sample, change the test), close the window, make the change and start again. |
| 3. Choose | You choose what is shown: the gene sets of each enrichment panel and the genes of the gene panels (see *Choosing the genes of the gene panels*). The entries ticked at the start are the defaults: for over-representation the sets with the smallest p; for GSEA the four sets with the largest positive and the four with the largest negative normalized enrichment score among those at FDR ≤ 0.05, because many sets share the smallest p a permutation test can give. |
| 4. Figures | Every panel is drawn at its printed size. The window shows each figure with its draft caption and the decision log, and offers the downloads. |

## The questions

| Question | Figure | Offered when |
|---|---|---|
| What changes? | Volcano plot, MA plot, heatmap of the top genes of the comparison (50 unless changed in step 1) | always |
| Which processes? | Over-represented gene sets among the genes up and among the genes down, GSEA of all genes, and the running scores of four GSEA sets (the two largest scores in each direction) | a built-in library exists for the species, or a GMT file is loaded |
| Which genes should be shown? | One panel per gene (up to nine), each with a bracket carrying the log₂FC and FDR of the comparison | always |
| How does it unfold? (for unordered groups: How do the other groups compare?) | Patterns across the groups, the course volcano and the genes called in each comparison, each group against the reference group of the declared comparison ([Patterns and clustering](Patterns-and-Clustering.md)) | three or more groups with two or more samples each |
| Does it replicate? | Fold-change agreement with each of the first two comparison datasets, the meta-analysis volcano and a forest plot of the chosen genes | a comparison dataset is loaded, with its two groups chosen in the Compare datasets tab |
| Do gene families move together? | The [Discovery screen](Discovery-Screen.md) on the samples of the two declared groups, with gene families and curated gene groups as modules (the gene-set library is not screened here; the processes question tests it). A figure is made only if at least one module reaches FDR ≤ 0.05: the module volcano with up to six modules named, and the scores of the modules at FDR in every sample, with the samples ordered and labelled by group. If no module reaches FDR ≤ 0.05, no figure is made; the question is listed as not answered with the number of modules tested, the number at p ≤ 0.01 and the number expected by chance, and the same sentence goes into the decision log. Table: `modules.csv` | always |
| Is it coordinated? | Connectivity against differential expression, and a network of the most connected differentially expressed genes | always; not ticked by default, because hub ranking from few samples is a screen |
| Is the data fit to compare? (supplementary) | Library sizes, PCA, sample correlation, p-value histogram | always |
| Does it hold up? (supplementary) | The comparison under the other tests (and without the covariates), the number of calls across thresholds, and the share of the calls kept when each sample is left out | always |

A question whose analysis gives nothing to show (for example no gene set chosen) is left out and named under **Not made**.

## Statistics on the gene panels

Each gene panel carries the declared test: a bracket from the reference group to the tested group with the log₂ fold change and the adjusted p (FDR) above it. The caption gives log₂FC, the test statistic, p and FDR for every panel, and the same numbers are saved as `gene_panels.csv`. The other groups are drawn without a test. The pairwise Welch brackets of the Gene Explorer are not drawn in Autopilot, so that a panel does not show two kinds of test.

## The heatmap

"What changes?" ends with a heatmap of the genes with the smallest p. Every gene is named: with 100 or 200 genes the rows are lower than a line of type, so the names stand in two or three columns beside the rows, each joined to its row by a hairline. In step 1 you choose how many genes and how the rows are ordered. With k-means the genes are grouped into k clusters of similar profile across the samples, the clusters are marked beside the rows, and the members of each cluster are saved as `heatmap_clusters.csv` with their log₂FC and FDR. The choice is written into the decision log.

## Choosing the genes of the gene panels

A gene panel shows the samples behind one point of the volcano plot. Genes picked after the results are seen are a selection, and a reader needs to know how they were picked. Step 3 therefore offers stated ways to fill the list, records which one was used, and writes it into the caption and the decision log.

| Way of choosing | How | Recorded as |
|---|---|---|
| Genes named before the experiment: the gene knocked out or treated, known markers of the model, the genes of the hypothesis | Type the names, whether or not the genes are called. State in the paper that they were chosen in advance; Autopilot cannot know that | named by the investigator after the results were seen |
| **Smallest p** (the default) | The 3 called genes up and the 3 down with the smallest p | the default |
| **Largest change** | The 3 called genes up and the 3 down with the largest \|log₂FC\| among those without a note in the table below (enough counts, no single sample or split group behind the change) | rule: largest \|log₂FC\| among the called genes that pass the checks of the gene table |
| **From the gene sets ticked above** | For each gene set ticked for the enrichment panels, in order, its called gene with the smallest p, until 9 genes | rule: the called gene with the smallest p in each gene set shown |
| **Selected on the volcano plot** | The genes selected by box or lasso in the Differential Expression tab (the 9 with the smallest p) | genes selected by the investigator on the volcano plot |
| **Multi-gene comparison list** | The list collected in the Gene Explorer | the investigator's multi-gene comparison list |

Editing the list after a button was used turns the record into "named by the investigator". A rule chosen after the results were seen is still a choice made after the results were seen, and the caption says so; it differs from picking by eye in that a reader can apply it.

The table under the list gives, for each gene, the log₂FC and FDR of the declared comparison, whether it is called, and the mean raw count of each group, with what to check before showing it:

| Note | Meaning |
|---|---|
| not called at the declared thresholds | the panel will show a gene that the analysis does not call; right for a gene named in advance, misleading otherwise |
| few counts in both groups | the mean count is below 10 in both groups; the fold change rests on very few reads |
| the samples of a group disagree | in a group with a mean of at least 10 counts, the standard deviation of the raw counts exceeds the mean: some samples have many reads and others almost none |
| no adjusted p in DESeq2 | the gene is below the independent-filtering threshold or was flagged as a count outlier |
| one sample holds most of a group's counts | more than 60% of the group's counts come from one sample; look at the panel before using it |

## Quality-control flags

The flags are those of the Overview & QC tab (low depth, a group with one sample, correlation outliers, sequencing-service metrics) and those of the comparison:

| Flag | Raised when |
|---|---|
| Small groups | the smaller group has three samples or fewer |
| No gene called | no gene passes the declared thresholds |
| p-values near one | more than 20% of the p-values lie above 0.9 |
| Unadjusted covariates | covariates are selected with the Welch t, which does not adjust for them |
| Large changes not called | genes with \|log₂FC\| ≥ 4 and almost no counts in one group are not called by the declared test; the genes are named ([Differential expression](Differential-Expression.md#genes-that-switch-on-or-off)) |
| Depth drives the main axis of variation | the first principal component of the most variable genes follows library size ([Quality control](Quality-Control.md)). The hub figure then carries a caution in its caption, because it screens the same genes |
| Calls depend on single samples | leaving out one sample keeps less than half of the calls (only when **Does it hold up?** is ticked) |
| Gene-set analysis failed | none of the three gene-set analyses gave a result |

The acknowledged flags are written into the decision log, the first slide and the caption of the quality-control figure.

## Robustness

**Does it hold up?** repeats the declared comparison and counts the genes called at the declared thresholds:

1. With each other test available for the data (voom, moderated t, DESeq2, Welch t), and without the covariates if any are selected. When the declared analysis tests the threshold, the moderated t and voom do so with TREAT and DESeq2 with its own threshold test; the Welch t uses the threshold as a cut-off, and the figure says so. The figure shows, for each alternative, the genes it shares with the declared analysis and the genes only it calls.
2. With each sample of the two groups left out in turn. Normalization and the gene filter are not recomputed, as when a sample is unticked in the sample bar. A sample is not left out if its group would be left with one sample.

These counts describe how much the list depends on the choices; they are not a test, and no analysis is chosen by its result.

## The decision log

`decision_log.txt` lists, with times, what was declared before any result was shown, the result of the run, the flags and their acknowledgement, the choices made afterwards (each marked as the default or as changed by the investigator) and the figures made. A new declaration made after the results of an earlier run in the same session were seen is marked as such. A chosen gene set or gene is also named as the investigator's choice in the caption, and the full gene-set tables are saved with the figures.

## The files

**Save PowerPoint (.pptx)** writes one slide per figure on a US Letter page in portrait (8.5 × 11 in), at the printed size:

| Item | In the file |
|---|---|
| Panel | a separate picture (PNG at the chosen resolution), at its size in millimetres |
| Panel letter | a separate text box, Arial bold, two points larger than the type of the panels |
| Slide title | the figure label and the question; editable |
| Caption | in the notes of the slide |
| First slide | the data, the declared comparison, the number of genes called and the acknowledged flags |

A figure taller than the page is reduced to fit, with its type reduced in proportion.

**Save everything (.zip)** holds the PowerPoint file and:

| Path | Content |
|---|---|
| `figures/` | one composed figure per question (PNG) |
| `panels/` | every panel as its own image |
| `tables/` | differential expression of all genes, the gene-set tables with the shown sets marked, the robustness counts, the samples |
| `captions.txt`, `methods.txt` | draft captions; the methods text of the analyses used |
| `decision_log.txt` | the decision log |
| `session.json` | the session, to return to the analysis with the same data file |

## Format

| Setting | Values |
|---|---|
| Width | 174 mm (default), 160 or 180 mm; half-width panels share a row |
| Type | 7, 8 (default) or 9 pt Arial in every panel |
| Panel letters | a, b, c or A, B, C |
| Resolution | 300 (default) or 600 dpi |

Composed figures and panels are raster images. For a vector version of a single panel, save it from its tab as SVG ([Figures and exports](Figures-and-Exports.md)).

In the enrichment panels the direction is written in the title ("Genes up in *B*"), names longer than about 24 characters are wrapped onto two lines, and the panel is as tall as its rows need. On the PCA of the quality-control figure the samples are labelled only when there are 12 or fewer. Group names that do not fit under a gene panel are slanted. In the leave-one-out panel the sample names are written without a beginning and ending common to all of them, and the caption says which. Axis titles and captions name the statistic of the declared test (Wald statistic for DESeq2, moderated t for the limma tests, Welch t). Gene-set names of the MSigDB form (`HALLMARK_TNFA_SIGNALING_VIA_NFKB`) are written without the collection prefix and in lower case, except short words and words with digits, which are mostly gene names ("TNFA signaling via NFKB"). The tables keep the original names.

## What Autopilot leaves behind

The Differential Expression tab is left on the declared comparison and thresholds, and the gene-set library chosen for the run stays loaded. Display settings (export size, volcano or MA plot, heatmap source, selected hubs) are put back as they were.

## Limits

- The captions are drafts written from the figures and settings; check them against the figures.
- Autopilot does not judge whether the experiment's design supports the comparison (confounded batches, pseudo-replication). The flags cover what can be read from the data.
- The PowerPoint and archive writers are PptxGenJS and JSZip, embedded in the file; no request is made to any server.
