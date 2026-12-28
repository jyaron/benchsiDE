# benchsiDE User Guide

This guide takes you from an expression matrix to reportable results, one step at a time. Each tutorial names the exact controls you will use. Concepts, statistical definitions and troubleshooting are covered in more depth in the [Knowledgebase](../wiki/Home.md).

Version covered: 1.0.0. The application is at <https://www.benchside.org>; source code and releases are at <https://github.com/jyaron/benchsiDE>.

## Contents

1. [Before you start](#1-before-you-start)
2. [Preparing your input files](#2-preparing-your-input-files)
3. [Tutorial A: your first analysis with the demo dataset](#3-tutorial-a-your-first-analysis-with-the-demo-dataset)
4. [Tutorial B: a two-group experiment with a batch covariate](#4-tutorial-b-a-two-group-experiment-with-a-batch-covariate)
5. [Tutorial C: a time course](#5-tutorial-c-a-time-course)
6. [Tutorial D: gene-set testing](#6-tutorial-d-gene-set-testing)
7. [Tutorial E: the Discovery screen](#7-tutorial-e-the-discovery-screen)
8. [Tutorial E2: sample traits](#8-tutorial-e2-sample-traits-clinical-scores-ihc-counts-and-other-per-sample-measurements)
9. [Tutorial F: comparing datasets and species](#9-tutorial-f-comparing-datasets-and-species)
10. [Tutorial G: figures, reports, sessions and methods text](#10-tutorial-g-figures-reports-sessions-and-methods-text)
11. [Tutorial H: verifying the statistics in your own browser](#11-tutorial-h-verifying-the-statistics-in-your-own-browser)
12. [Checklist before you report results](#12-checklist-before-you-report-results)

---

## 1. Before you start

### 1.1 What you need

- A current version of Chrome, Firefox, Safari or Edge. Nothing needs to be installed.
- An expression matrix: genes in rows, samples in columns. Raw counts are preferred.
- Optionally, a design file that assigns each sample to a group.

### 1.2 Choose how to run benchsiDE

| Option | When to use it | How |
|---|---|---|
| Hosted page | Everyday use | Open <https://www.benchside.org>. The page loads once; all computation then runs locally. |
| Downloaded file | Reproducible, version-pinned work | Download `index.html` from a GitHub release and open it by double-clicking. |
| Offline build | Air-gapped machines, controlled-access data | Download `benchside-offline.html` from a GitHub release. It contains the plotting library and makes no network requests. |

### 1.3 Confirm that your data stays local (optional)

1. Open the browser developer tools (F12, or Cmd+Option+I on macOS) and select the **Network** tab.
2. Load your data and run an analysis.
3. Observe that no request carries your data. With the offline build you can disconnect from the network entirely.

Both builds also carry a Content-Security-Policy that the browser enforces: the page may not open any network connection, and may load nothing from another server except, in the hosted build, the plotting library from its CDN, pinned by an integrity hash. The offline build allows no server at all. Any blocked attempt appears in the browser console as a policy violation. See the [Privacy and architecture](../wiki/Privacy-and-Architecture.md) page.

---

## 2. Preparing your input files

### 2.1 Expression matrix

- Tab-separated (`.tsv`, `.txt`) or comma-separated (`.csv`).
- First column: gene identifiers. Accepted: gene symbols, Ensembl gene IDs (`ENSG…`, `ENSMUSG…`, `ENSRNOG…`; version suffixes such as `.12` are tolerated), or NCBI/Entrez gene IDs (plain integers). The standard GEO files named `*_raw_counts_*_NCBI.tsv` load without modification.
- Remaining columns: one per sample, with the sample name in the header row. Extra annotation columns (gene name, biotype) are detected by their content and set aside.
- Values: raw counts are best, because they enable TMM normalization, filterByExpr and voom. CPM/TPM/FPKM and log-scale values are also accepted.

Example (first rows of the included demo file):

```
EntrezID   GSM1545535  GSM1545536  GSM1545538  ...
497097     1           2           342         ...
27395      431         771         1368        ...
```

### 2.2 Design file (optional but recommended)

Either orientation is accepted.

Samples in rows:

```
sample       celltype   batch
GSM1545535   LP         b1
GSM1545536   ML         b1
GSM1545538   Basal      b2
```

Factors in rows:

```
            GSM1545535  GSM1545536  GSM1545538
celltype    LP          ML          Basal
batch       b1          b1          b2
```

Rules:

- The file is tab- or comma-separated. Sample names must match the matrix column headers; a value suffix kept from the matrix (`_count`, `_cpm`, `_tpm`) is ignored.
- The first factor is used for grouping by default, except that a time factor is used when there is one: a column named as a time (for example `Day`, `Time`, `Hours`, `Week`, `dpi`) whose values are numbers with at least three distinct values. The review step states which factor is used. Select a different one under **Group by factor**. Other factors become available as covariates; with two factors, the combined factor (for example `Strain × Day`) gives one group per combination. When a time factor is crossed with one other factor (every combination present), the combined factor is the default.
- Each sample column should have its own name. If names repeat (for example `m5, m5, m5, m5+baf, m5+baf, m5+baf`), the repeats are numbered in file order (`m5_1`, `m5_2`, `m5_3`, `m5+baf_1`, …) and the review step says so. Without a design file, columns with the same name are put in one group. A design file may repeat the names in the same order, or use the numbered names.
- Any line-ending convention (Windows, Unix, classic Mac) is accepted.

If you have no design file, benchsiDE infers groups from sample names: identical names form a group; otherwise sample-number and replicate parts are removed (`WT_1`, `WT_2` → `WT`; `S3_KO_rep1` → `KO`). Check the groups on the review step and correct them there if needed.

### 2.2a Files from a sequencing service (Plasmidsaurus and similar)

A Plasmidsaurus RNA-seq delivery has three files: the expression matrix (`<run>-expression-matrix.tsv`), the mapping statistics (`<run>-mapping-stats-reads.csv`) and the gene-biotype summary (`<run>-gene-biotype-5plus_reads-summary.csv`). The matrix has two columns per sample, `<run>_<n>_count` and `<run>_<n>_cpm`; the summary tables give each sample's label as `<n>_<label>` (for example `1_WT+Dox`).

1. Drop the matrix and at least one of the two summary tables on card 1 together (select several files in the file dialog, or drag them at once). The tables can also be dropped on card 2 after the matrix.
2. benchsiDE uses the count columns and ignores the CPM columns, names the samples by their labels, orders them by sample number, and builds a design from the labels. Labels such as `WT-Dox`, `WT+Dox`, `Dox-`, `Dox+` are also read as the absence or presence of an agent (here Dox), so you can group by the agent, by the rest of the label, or by both.
3. Check the groups in card 3 before clicking **Analyze →**. The mapping statistics are listed per sample under **Sequencing service report**, and a sample with an unusually low fraction of uniquely mapped reads is flagged in the QC flags.

If the samples were submitted without names, the tables list them as `sample_1`, `sample_2`, …; the samples then keep their matrix names (`<run>_1`, …), the mapping statistics are still reported, and you enter the groups or load a design file, which may use either name.

Which files are needed: the matrix is required. One summary table is enough to name and group the samples; the mapping statistics add the per-sample mapping QC. With the matrix alone the samples load as `<run>_1`, `<run>_2`, … in one group; add a design file or enter the groups in card 3. The **Sequencing service** menu above card 1 recognises such files automatically; choose **none** if a matrix of your own happens to look like one.

The same files can be added as a comparison dataset in the Compare tab: select the matrix and a summary table together under **Add dataset (matrix)**, or add the table afterwards with **Design for last added**.

### 2.2b Sample names made of parts (sample-name syntax)

Sample names often carry several pieces of information, for example `WT_P3_+Dox` (cell line, passage, treatment). When no design file is loaded and the names can be split into parts, step 3 shows a **Sample-name syntax** panel:

1. **Groups.** Choose between the automatic reading and "from the parts of the sample names, as set below".
2. **Separator.** The character that separates the parts (underscore, hyphen, dot, space, bar, comma, semicolon, or any other text).
3. **Parts.** The table lists each part with the values it takes. Set each part to *part of the group*, *design column only* (kept for adjustment as a covariate, not part of the group) or *not used*, and give it a column name. For a part such as `KO-1`, `KO-2`, tick "without the number at its end" to treat the clones as one group (`KO`).
4. **Join.** How the group parts are written together in the group name (`WT+Dox`, `WT_+Dox`, `WT +Dox`).

The groups and their sizes are shown under the table and update with every change. A group with a single sample cannot be tested; the panel says so and names the remedy.

The syntax is selected automatically only when the automatic reading gives no usable groups (every sample alone, or all samples together) and the parts of the names give groups of at least two samples; the panel then says so. The suggestion puts a part that marks a treatment as present or absent (`+X`, `-X`) in the group, with as many other parts as still leave at least two samples per group. Check it before analysing. Loading a design file replaces the syntax. The choice is kept while the same sample names are loaded again, and the methods text states how the groups were read.

For a sequencing-service delivery the parts are those of the sample labels in the summary table. For a comparison dataset (Compare tab), the same panel is at the top of **Edit groups** in the dataset's row; it is offered when the dataset was added without a design file of your own.

### 2.3 Gene-set libraries (optional)

Built-in libraries (from MSigDB v2024.1, CC BY 4.0): Hallmark, GO Biological Process, GO Cellular Component, GO Molecular Function and Reactome, each for human and mouse. The same five libraries are offered for rat and pig. MSigDB has no rat or pig collections, so these are the human sets with each gene replaced by its rat orthologs (MGI) or pig orthologs (Ensembl Compara). They are not curated for those species, rat or pig genes without a human ortholog are in no set, and the app says so wherever such a library is used. Choose the library of your data's species; a warning appears if they differ. You can also load any `.gmt` file.

### 2.4 Annotation and identifier maps (optional)

For human, mouse, rat and pig, built-in annotation converts Ensembl and Entrez IDs to gene symbols. For pig this includes the Ensembl IDs of the breed assemblies (for example Large White, ENSSSCG00025...). A placeholder in the matrix's gene-name column ("--", "NA", empty) is ignored and the gene is named from its identifier. For other species, or for probe IDs, supply a two-column TSV (identifier, symbol).

---

### 2.5 Large datasets

benchsiDE runs entirely in the browser, so computation time grows with the size of the data. As a guide, GEO GSE54456 (171 samples, 19,518 genes after filtering) takes about 5 s to analyze, and FRY on GO Biological Process (7,608 sets) takes about 7 s on a recent laptop. Long computations show a progress bar with the current step, elapsed time and an estimate of time remaining; the page remains responsive while they run. A DESeq2 fit is one of them: about 2 s for the demo and 7 to 178 s for the four psoriasis cohorts of Tutorial F (25 to 171 samples) in Chromium; other contrasts of the same fit reuse it. Chrome, Edge, Firefox and Safari are supported; a 64-bit browser with at least 8 GB of system memory is recommended for datasets of this size.

After **Analyze →**, the line above the dashboard gives the load time in your browser: reading and parsing each file, and the analysis up to the first display (time spent on the review step is not counted). **copy** puts these timings and your browser details on the clipboard. For a standard comparison, **Validate statistics → Timing benchmark…** runs a fixed analysis on synthetic datasets of increasing size; the same datasets can be exported to time other tools on the same computer.

## 3. Tutorial A: your first analysis with the demo dataset

The repository includes a public dataset (GEO GSE63310: mouse mammary basal, luminal progenitor (LP) and mature luminal (ML) cells, three replicates each). The numbers quoted below were reproduced independently in R (edgeR and limma), so you can use them to confirm that each step went as intended.

### Step 1. Open the application

Open benchsiDE. The start screen shows a card for the example data and numbered cards: **1 · Expression matrix**, **2 · Experimental design** and **2b · Species & gene symbols**.

**Shortcut.** The demo dataset is built into the page. **Load example data** on the first card does Steps 2 to 5 in one click (matrix, design, mouse annotation, analysis with the default settings) and opens the Overview tab; continue at Step 6. **Take the guided tour** does the same and then walks through the page stop by stop, saying at each what it shows, why it matters and how to read it. The tour can be closed at any stop and reopened with **Guided tour** in the header, where it starts at the tab on screen. It changes no setting of the analysis. Steps 2 to 5 below load the same files by hand, which is how you will load your own data.

### Step 2. Load the matrix

Drag `demo/GSE63310_counts.tsv` onto card 1, or click the card and select the file. A summary appears showing 9 samples and the detected input type (raw counts).

### Step 3. Load the design

Drag `demo/GSE63310_design.tsv` onto card 2. The sample-to-group table fills with Basal, LP and ML.

### Step 4. Set the species

On card 2b, choose **Mouse** in the species selector and click **Use built-in annotation**. The Entrez IDs are converted to gene symbols. If some identifiers have no entry, a link lets you download the unmapped IDs for inspection.

### Step 5. Review the setup

Card **3 · Review & analyze** shows the settings that will be used. Check each one:

1. **Design type**: leave **Auto-detect**. Cell types are categories, so the design is treated as categorical. For time courses or dose series choose **Time course / dose–response (ordered numeric)**.
2. **Normalization**: **TMM (edgeR method)**.
3. **Values are**: **auto-detect** should read raw counts.
4. **Filter**: **edgeR filterByExpr (recommended for counts)**.
5. **Group table**: confirm each sample's group. To reassign several samples at once, type a pattern into **match**, click **select matching**, enter a group name under **assign selected to**, and click **Apply**. **Reset to inferred** restores the original assignment.

### Step 6. Analyze

Click **Analyze →**. With filterByExpr, 16,624 genes are retained. All tabs are populated, and the sample bar below the header lists every sample with a checkbox.

### Step 7. Inspect quality control (Overview & QC tab)

Work down the cards:

1. **Library size** and **Detected genes per sample**: look for samples with unusually low values.
2. **PCA**: samples should cluster by cell type. Click **PC loadings (driver genes)** to see which genes drive each component.
3. **Sample dendrogram**, **Sample–sample correlation** and **MDS**: three independent views of sample similarity. A true outlier appears in all three.
4. **RLE** and **expression density per sample**: after normalization, boxes should be centred on zero and density curves should overlay.

Warnings about low depth or outlier samples appear at the top of the tab.

### Step 8. Exclude a sample (if needed)

Untick a sample in the sample bar. Every statistic in every tab recomputes immediately. Analyses started with a Run button (enrichment, hub genes, discovery, traits, comparison datasets) are not rerun automatically; after a change of samples, groups or the DE contrast they show an out-of-date notice until they are run again. Tick it again to restore it. Each group block also has an **all** checkbox. For this demo, keep all nine samples.

With many samples the sample bar takes much of the screen. **Hide samples** hides it and shows one line with the number of samples included in each group; **Show samples** brings it back. The arrow before a group name collapses that group's samples only. The pencil after a group name renames the group (press Enter to apply): the samples and all statistics stay the same, and the new name is used everywhere. To move a group, drag it by its handle (⠿) and drop it before or after another group, or use the arrows at either end of the group block; the order is used in every plot. Groups that are numbers (a time course or doses) stay in numeric order. A group cannot be renamed to the name of another group, because that would merge them; merge groups in the design editor before analysis.

### Step 9. Run differential expression (Differential Expression tab)

1. Set the baseline group (left selector) to **Basal** and the comparison group (right selector) to **LP**.
2. Set the FDR selector to **0.05** and the **|log₂FC| ≥** threshold to **1**.
3. Leave the method on **moderated t**, the test every dataset starts with (limma-trend). For raw counts, as in the demo, **voom** and **DESeq2** are offered beside it; you can change the test at any time, and your choice is kept.
4. Read the result: 2,763 genes up and 3,305 down in LP relative to Basal (variance estimated from all three groups, the default; with **two groups only** it is 2,780 and 3,357). With 3 samples per group the note under the plot says that FDR control is approximate at this size.
5. Switch between **Volcano** and **MA plot**. Set **label top** to the number of genes to annotate, and choose whether to rank them by **p-value**, **|log₂FC|** or **π score**.
6. To list a group of genes, set **drag to** to **select (box)** or **select (lasso)** and drag over them on the volcano or MA plot (Shift adds to the selection; double-click clears it). The table below the plot lists the selected genes with log₂FC, group means, p, FDR and the significance call; click a column header to sort. The selection is kept when you switch between volcano and MA plot. From the selection you can export a CSV, copy the gene symbols, draw a heatmap of the selected genes, or compare up to 10 of them in Gene Explorer.
7. Open the **p-value histogram (diagnostic)** panel to check the model assumptions (under voom, also the **voom mean–variance trend** panel).
8. Click **Export full table (CSV)** to save all genes with log₂FC, t, p and FDR.
9. Optional: click **voom**, limma's method for counts: 2,781 genes up and 3,301 down (with **two groups only**, 2,810 and 3,338). Click **DESeq2** for the negative binomial model of the counts: a progress bar runs for about two seconds, and the result is 2,799 up and 3,243 down, the numbers DESeq2 1.50.2 gives in R for the same kept genes (with **two groups only**, 2,748 and 3,273). The note under the plot gives the size factors, the dispersion trend and the number of genes without an adjusted p (15 here, flagged as count outliers by Cook's distance; they are `NA` in the export). The three tests agree on most genes; they differ most for genes with almost no counts in one group, which DESeq2's count model calls more readily. If a voom or moderated-t result leaves such genes uncalled, the note under the plot names them. The DESeq2 note also states what the method did on public skin data: on random splits of one group, in which no gene should differ, it called at least one gene in 97–100 of 100 splits at 3 samples per group, 75–89 at 5 and 47–55 at 10 (the moderated t: 14–21, 3–5 and 2–7), and with planted effects it found more of them and made more false calls. Treat a gene called by DESeq2 alone as a candidate to confirm, and choose the test before looking at which genes it calls. Click **moderated t** to return.


**Variance from all groups.** With more than two groups, the default (*variance from: all groups*) fits every group and compares the two chosen groups by a contrast, as limma does. This uses all samples to estimate the variance and is usually more powerful. Choose *these two groups only* if other groups are known to be much more variable.

### Step 10. Look at individual genes (Gene Explorer tab)

Click any gene in the top-genes table. The Gene Explorer opens with per-group values. Use the toggles to switch between **log₂** and **linear** scale and between **± SEM** and **± SD**. Choose **pairwise vs first group** or **all pairs (sig. only)** to add Holm-corrected pairwise tests to the plot. **← back** returns you to the previous view.

The **bar / box / violin** toggle sets how each group is drawn; the sample points are shown on every type. Bars show the mean ± SEM or SD; boxes show the median and quartiles with whiskers to the most extreme sample within 1.5 × IQR; violins show a kernel density estimate with the median and quartiles. With fewer than about 5 (box) or 8 (violin) samples per group these summaries rest on very few values, and the caption says so.

**+ Add to comparison** collects genes for the multi-gene comparison below the plot. It is drawn as grouped bars by default, or as grouped box or violin plots, or as profile lines through the group means. **Group by** sets the arrangement: by condition (genes side by side within each condition) or by gene (conditions or time points side by side within each gene). **z-score each gene** puts genes with different expression levels on one axis. The comparison holds up to 30 genes. **Statistics** adds significance brackets when the plot is grouped by gene: for the DE contrast, each group against the first, or all pairs of groups. The test is the DE tab's model, with FDR across all genes (the values equal the DE table), or a Welch t-test per gene with Holm correction across the pairs shown. Brackets can be labelled with stars or with the adjusted values; the caption states the test. **Export this figure** saves the figure as shown, brackets included, and its Excel export has a Statistics sheet. The Excel export of this plot is a Prism Grouped table in the arrangement shown, with the samples as replicate sub-columns.

### Step 11. Compare all contrasts

In the Differential Expression tab, click **Run all pairs (current method)**. The table and UpSet plot show the hits for every pairwise contrast. **Fold-change violins** draws, for each contrast, violins of the log₂ fold changes of the genes called up and down, with their numbers, over grey points of the tested genes; choose all pairs or each group against one reference group. Select two or three contrasts and click **Draw Venn** for exact region counts; click a region to list its genes. Under the list, **Heatmap**, **Enrichment** (over-representation against all kept genes, with the library loaded in the Enrichment tab) and **Compare in Gene Explorer** use exactly that region's genes; **Copy genes** and **Export list (CSV)** save them. The list stays available as a source in the Heatmap and Enrichment tabs.

### Step 12. Save your work

Click **Save session** in the header. Keep the session file with your data; loading it later restores every setting.

---

## 4. Tutorial B: a two-group experiment with a batch covariate

Use this workflow when samples were processed in batches, or when a known variable (sex, RNA quality) should be adjusted for.

### Step 1. Include the covariate in the design file

```
sample   condition   batch   RIN
S1       Ctrl        b1      7.8
S2       Ctrl        b2      8.4
S3       Treated     b1      7.1
S4       Treated     b2      8.0
```

### Step 2. Load and analyze

Load the matrix and design, confirm on the review step that the grouping factor is `condition`, and click **Analyze →**.

### Step 3. Check whether the batch effect is visible

On the Overview & QC tab, look at the PCA. To see the data with the batch effect removed, set **display batch-adjusted** to the batch factor. This setting changes the display only; no statistic uses adjusted values.

### Step 4. Fit the adjusted model

1. In the Differential Expression tab, keep **Moderated t (eBayes)**, the starting test, or choose **voom** or **DESeq2** (raw counts only). Covariate adjustment is available for all three; the Welch t shows an explicit unadjusted warning.
2. Tick the covariate(s) under **adjust for**; each design column is a chip, and a chip in use is outlined. A numeric covariate with more than two distinct values (such as RIN) is fitted as a continuous slope; a categorical covariate is fitted as indicator terms. A ticked numeric chip shows this choice (**continuous** or **categorical**), so an identifier typed as numbers, such as a patient number, can be set to categorical. With more than eight columns, the ones not in use are behind **+ n more**.
3. The note under the plot states which covariates were fitted and the residual degrees of freedom.

If a covariate is confounded with the groups (for example, every control in batch 1 and every treated sample in batch 2), benchsiDE refuses to fit the model and explains why. No statistical method can separate the two effects in that case.

**Example: reproducing the limma/Glimma/edgeR workflow.** Law et al. (F1000Research 5:1408, 2016) analyse the demo dataset with sequencing lane as a covariate and TREAT. Add a `lane` column to the design file (GSM1545535, GSM1545536 and GSM1545538: L004; GSM1545539 to GSM1545542: L006; GSM1545544 and GSM1545545: L008), load the demo, and in the Differential Expression tab choose **voom**, adjust for **lane**, set FDR to **0.05** and |log₂FC| to **1**, and tick **test the threshold (TREAT)**. In Compare all contrasts, a Venn diagram of LP vs Basal and ML vs Basal then shows 3,647, 3,831 and 2,782 genes, the values limma 3.66 gives for the article's code (the article, computed with an earlier Bioconductor release, reports 3,648, 3,834 and 2,784). This analysis is part of the repository's external validation.

### Step 4b. Test the fold-change threshold (TREAT)

The default rule calls a gene when FDR is at or below the chosen level and the estimated |log₂FC| reaches the threshold. Ticking **test the threshold (TREAT)** instead tests whether |log₂FC| is greater than the threshold (McCarthy & Smyth 2009), as limma's `treat()`. This is stricter and is the approach recommended by the limma authors when a minimum fold change matters. The table, volcano plot, CSV, Venn diagram and methods text then report TREAT p-values and FDR, and say so.

With **DESeq2** selected the box reads **test the threshold (DESeq2 lfcThreshold)** and runs DESeq2's own threshold test (`results(lfcThreshold = , altHypothesis = "greaterAbs")`, DESeq2 1.42 and later). On the demo (LP vs Basal, FDR 0.05, |log₂FC| > 1) it calls 1,610 genes up and 2,003 down, against 2,799 and 3,243 with the threshold as a cut-off on the estimate.

The **Design check** (review step, and under the sample list after analysis) shows this before you fit anything. It tabulates each factor against the groups and lists, for each pair of groups, whether the factor can be adjusted for or is confounded. For a confounded comparison you can:

1. restrict the samples to one level of the factor with the **Include samples with …** checkboxes under the sample list;
2. group by a combined factor (for example `Type × Diag`) in the review step and compare within one level;
3. compare only groups in which the factor varies, with the factor under **adjust for**; or
4. report the comparison as confounded.

Example: in GEO GSE186063 every normal-skin sample is from an ankylosing spondylitis patient, and lesional and non-lesional samples are from psoriasis and psoriatic arthritis patients. Diagnosis can be adjusted for in lesion vs non-lesion, but a comparison of lesion with normal skin is also a comparison of diagnoses.


Each covariate has a **continuous / categorical** selector. Patient, subject, donor and pair columns are categorical by default, even when they are numbered, so they are fitted as blocking factors. Use continuous only for measurements such as age or RIN.

### Step 5. Paired designs

For paired samples (the same subject before and after treatment, or lesional and non-lesional biopsies from each patient), add a column identifying the subject and select it under **adjust for**. This fits subject as a blocking factor. If the design file has no subject column, add one on the review step: open **Edit the design**, type the column name, click **Add column**, and fill in each sample's subject.

---

## 5. Tutorial C: a time course

### Step 1. Encode time as a number

In the design file, use numeric labels such as `0`, `2`, `4`, `7`, `14`. On the review step, set **Design type** to **Time course / dose–response (ordered numeric)**. The review step previews how the choice will be used.

### Step 2. Analyze and read trends

After **Analyze →**, gene plots use a true numeric time axis, group means are connected, and Spearman trend statistics are reported. With a categorical design none of these appear, because ordering categories would be meaningless.

### Step 3. Find genes that change at any time point (Group Patterns tab)

Click **Compute** under **Genome-wide moderated F (any group differs)**. This single test uses all samples and is the appropriate first test in a multi-group design. (Opening **Patterns across groups** runs it for you.)

### Step 4. Group genes by temporal profile

**Patterns across groups** clusters the genes that change by the shape of their profile over time.

1. **Genes.** By default the genes that differ most between groups are clustered (moderated F, FDR ≤ 0.05; the 500, 1,000 or 2,000 with the largest F). **Most variable genes** is the alternative; it also lets in genes that are only noisy.
2. **Number of patterns.** Six by default; choose any k from 2 to 12. **auto (silhouette)** takes the k with the largest mean silhouette. On a time course that is often 2 (up against down after the first time point); the note says so, and a larger k splits the two by when genes change. Open **How the number of patterns was chosen** to see the within-cluster sum of squares (it always falls as k grows; look for the k after which it falls little) and the mean silhouette (higher is better separated; below about 0.3 the profiles form a continuum) for every k.
3. **Read the panels.** Each panel is one pattern: the line is its centre, the band the middle half of its genes, and the title its size and a description such as "up at Day 2, back by Day 14". Patterns are numbered by when they peak.
4. **Read the heatmap.** Every clustered gene is a row, grouped by pattern, with one column per time point. Switch **heatmap shows** to **change from the first group (log₂)** to see how large the changes are, not only their shape.
5. **Work with the genes.** Click a panel (or choose a pattern in the list) to show its genes with the time points at which each is highest and lowest, its range and its FDR. Click a column heading to sort and a row to open the gene. **Enrichment of this pattern** tests the pattern's genes for over-represented gene sets against all the clustered genes; **Export genes (CSV)** saves every gene with its pattern.

### Step 5. See the whole course in one volcano

**Change over the groups**, under the patterns, replaces one volcano per time point with two plots.

1. **Course volcano.** Each gene is drawn once: across, the log₂ fold change of the time point at which it is farthest from the first one; up, the moderated F test across all time points. Colour shows the time point of the largest change. Click a legend entry to hide or show one time point's genes, and a point to open the gene.
2. **Counts.** The bars give the number of genes up and down at each time point against the first, by the settings of the Differential Expression tab. Click a bar to draw that time point's ordinary volcano below; **Open this comparison in Differential Expression** takes it to that tab.
3. **When genes change.** Set **Compare each group with** to **the group before it** to compare consecutive time points. For groups without an order, set it to the control group, so that every other group is compared with the control.
4. **Colour by pattern** to see where the patterns of Step 4 fall on the volcano.

The fold change shown is the largest of several, so it overstates a gene's typical effect; report fold changes from single comparisons. The F test is the limma-trend moderated F without covariates whatever test the comparisons use.

Two further views help with a time course. In **Patterns across groups**, set **beside the panels** to **map of the genes (PCA)**: clouds that stand apart are distinct patterns, and a continuous band means the borders between patterns are arbitrary. On the Overview & QC tab the PCA joins the group means in time order with arrowheads, which shows whether the samples return towards the start.

### Step 6. Contrast individual time points

In the Differential Expression tab, compare each time point with baseline, then use **Run all pairs (current method)** and **Compare two contrasts** to see which responses persist and which resolve.

With few replicates at baseline, genome-wide FDR can be unattainable even for large effects. See [Statistical power](../wiki/Statistical-Power.md) in the Knowledgebase.


### Step 7. Two strains (or genotypes, treatments) over time

With a design file that has a strain column and a day column, samples are grouped by the combination (`Strain × Day`), one group per strain and day. The review step and the Differential Expression tab have buttons to switch between the combination and either factor alone; switching recomputes filtering, normalization and every statistic and keeps sample inclusion.

- **Gene Explorer:** the gene is drawn with day on the x axis and one line per strain (means ± SEM or SD, with the samples). The labels compare the strains at each day: with the DE model, the Differential Expression tab's test, model and covariates with FDR across all genes, equal to that day's contrast in the DE table; or a Welch t-test at each day, Holm-corrected across the days. The table under the plot lists log₂FC, p and adjusted p at each day, and the data export has a Prism Grouped sheet (rows: days; data sets: strains) and a Statistics sheet. **one bar per group** returns to the bar chart of the eight groups.
- **Differential Expression tab, card "Two-factor design":** choose the two strains and click **Run**. For each day it gives the numbers of genes up and down in one strain compared with the other, with the test, FDR and |log₂FC| set above, and a bar chart of those numbers. It also tests the interaction: the genes in which the strain difference changes across days, by a moderated F test (limma-trend) of the strain difference at each day minus the strain difference at the first day. The gene table shows log₂FC at each day and the interaction FDR; **Export full table (CSV)** saves all genes, and **Send genes to multi-gene comparison** opens them in the Gene Explorer. The card recomputes when samples are ticked or unticked or the test settings change.

---


### Step 8. Interaction: does a response differ between conditions?

For a factorial design (for example treatment × genotype, or treatment × time point), combine the two factors into one grouping under **Review → group by**, so that each group is one combination such as *Aldara_WT*. In the Differential Expression tab, the **Interaction** card tests the difference of differences (B2 − A2) − (B1 − A1):

1. Set the reference condition, for example Control_WT → Aldara_WT, and the compared condition, Control_KO → Aldara_KO.
2. Choose the test, whether the variance is estimated from all groups, and any covariates (for example Day), and click **Run**.
3. Read the table: the interaction log₂FC is the change in the response, and the two simple effects show whether a gene responds in one condition only. A positive value means the response is larger in the compared condition.

An interaction is estimated less precisely than a single comparison, so it needs larger groups; the card warns when a group has fewer than three samples.

## 6. Tutorial D: gene-set testing

### Step 1. Choose a library (Enrichment tab)

Under **1 · Gene-set library (GMT)**, choose a built-in library for your species or drop your own `.gmt` file.

### Step 2. Choose the question you are asking

| Method | Question | Input |
|---|---|---|
| **ORA (gene list)** | Are my significant genes over-represented in this set? | The current DE hit list |
| **GSEA** | Are the genes of this set concentrated at the top or bottom of the ranking? | All genes ranked by the moderated t-statistic; significance from permuting sample labels |
| **FRY (self-contained)** | Is the set as a whole differentially expressed? | Per-sample expression of the set's genes |

**GSEA significance.** By default GSEA permutes the sample labels (Subramanian et al. 2005). This keeps the correlation between genes, so the FDR is valid for sets whose members are co-regulated. It needs at least 1,000 distinct labelings (about 7 samples per group) and no covariates; otherwise, or if you choose **permute: genes**, the app uses gene permutation (preranked); it then reports no FDR, and the table is a ranking by NES and nominal p only. On random splits of normal skin, gene permutation reported 12–37 of the 50 Hallmark sets at FDR ≤ 0.05; sample permutation reported none. Sample permutation is conservative when a set is strongly co-regulated, so results are shaded at FDR ≤ 0.25, the threshold the GSEA documentation uses; FRY and CAMERA (Discovery tab) remain the recommended tests for inference.

FRY is usually the most sensitive of the three when replicates are few. FRY finding signal where ORA or GSEA do not is expected, not a contradiction: the tests answer different questions (see [Gene-set testing](../wiki/Gene-Set-Testing.md)).

### Step 3. Run and read the results

Click **Run enrichment**. The table lists each set with its statistic, p-value and FDR. Supporting plots follow:

1. **Ridgeline**: the distribution of log₂FC within each top set.
2. **Barcode plot** and **set-vs-rest ECDF**: click **bc** in a table row, or a ridgeline row, to draw them for that set.
3. **Jaccard heatmap**: overlap between the top sets. Click a cell to list shared genes.
4. **Leading-edge matrix** (GSEA): which genes drive which sets.

Each method has its own table and plots:

| Method | Table columns | Plots |
|---|---|---|
| ORA | size, overlap, ratio, p, FDR, overlapping genes | lollipop chart, ridgeline, Jaccard heatmap |
| GSEA | size, NES, p, FDR (sample permutation only), leading-edge genes | lollipop chart, running-score plot, ridgeline, Jaccard heatmap, leading-edge matrix |
| FRY | size, direction, p and FDR (directional), p and FDR (mixed) | ridgeline, Jaccard heatmap |

The table on screen shows the first 60 sets. **Download table (CSV)** and **Download table (Excel)**, directly above it, save every tested set with all statistics at full precision, and for ORA and GSEA the overlap or leading-edge genes of each set. The Excel file adds a Genes sheet (one row per set and gene) and a Notes sheet with the query, the test, the library and its citation, the size limits and the universe; the CSV starts with the same notes as lines beginning with #.

FRY's directional p asks whether the set's genes change together in one direction; the mixed p asks whether they change in either direction. A set can have a large directional p and a very small mixed p when its genes change strongly in opposite directions. With many samples or a strong treatment, FRY finds most sets significant; that is a property of a self-contained test, and CAMERA or GSEA show which sets change more than the other genes.

### Step 4. Test every contrast at once

With three or more groups, click **Enrichment across all contrasts**. The heatmap shows signed −log₁₀ FDR for each set in each pairwise contrast (red: up, blue: down). The settings beside the button choose the columns (all pairs, or each group against one reference group), the rows (the sets with the smallest FDR, or sets you list under your own group titles) and the cell value (FRY, or the GSEA normalized enrichment score by gene permutation with asterisks from FRY); the wiki page *Gene-set testing* describes them. Click a cell to open the barcode plot for that set and contrast. **Export matrix CSV** saves all sets, not only the 25 displayed.

---

## 7. Tutorial E: the Discovery screen

The Discovery screen looks for groups of related genes that move together even when few of them pass a per-gene test.

### Step 1. Read the explanation

Open **How discovery works and how to read the results** at the top of the Discovery tab.

### Step 2. Choose candidate modules

Candidate modules can be gene families (genes sharing a symbol prefix), sets from the loaded GMT library, and HGNC gene groups. Set the size limits and the number of permutations.

### Step 3. Run

Click **Run discovery**. For two-group designs, each module is tested with CAMERA, which adjusts for correlation between genes. **Inter-gene correlation** chooses how: *estimated per module* (the default, calibrated) or *fixed at 0.01* (limma's default; more modules pass, but modules whose members are correlated are over-called, and the result carries a warning and the estimated-correlation p beside each module). For designs with more groups, seeded permutation tests are used and the inter-gene correlation is displayed for each module.

### Step 4. Read the result correctly

- A module tagged **hidden module** is significant as a module while fewer than 25% of its members are individually significant.
- When no module survives FDR, which is common with small groups, the results are shown as a nominal tier and labelled accordingly. Treat these as ranked hypotheses to test in new data, not as findings.
- Each card offers **Panel figure (top 9)** and **Heatmap (all N)** exports. **CSV** exports the full result table.

---

## 8. Tutorial E2: sample traits (clinical scores, IHC counts and other per-sample measurements)

1. Add the measurement as a column of the design file, one value per sample (blank or NA where it was not measured), or add it in the review step with **Edit the design → Add column**.
2. Open the **Sample traits** tab and choose the trait. Choose a transformation if needed: log₂(x + 1) for counts, logit for percentages, rank when a few samples have extreme values.
3. If the trait differs between groups (PASI is 0 in healthy controls), tick **adjust for group** or keep one group only (for example lesional samples). Otherwise the genes found are mostly those that differ between the groups.
4. If a subject contributes several samples, choose the subject column under **repeated samples per**. Leave the analysis on **auto**: subject-level traits are analysed on subject means, and traits measured per sample with a mixed model.
5. Click **Test association**. Click a gene in the table or volcano plot to see expression against the trait with the fitted slope. Genes marked in the Cook's D column depend on one sample.
6. The arrow next to a gene, or **Open in Gene Explorer** under the plot, opens the gene in Gene Explorer; **← back** returns to the Traits tab.
7. With a gene-set library loaded (Enrichment tab), **Gene sets (CAMERA)** tests whole sets. **Module × trait matrix** tests hub neighbourhoods, gene sets or Discovery modules against every trait at once, and shows how the traits correlate with each other. Click a cell, or a gene-set name, to list its genes with links to Gene Explorer.

## 9. Tutorial F: comparing datasets and species

The Compare datasets tab relates your session (dataset A) to any number of other datasets. There is no fixed limit on the number of datasets; the limit is memory. Each dataset uses about 8 bytes per gene per sample (roughly 30 MB for 20,000 genes × 170 samples). The slot list shows the total, warns above 1.5 GB, and refuses a dataset that would take the total above 3 GB. Each dataset is filtered, normalized and tested on its own; raw values are never merged across datasets.

### Step 1. Add a dataset

1. Set **species of next dataset** (same as session, human, mouse, rat or pig). For a matrix whose provider named genes by human symbols, tick **use its gene names as given** (see Step 2).
2. Click **Add dataset (matrix)** and select the file.
3. Optionally click **Design for last added** and select its design file.

The slot reports how many genes matched. If the count is low, the message names the identifier types on both sides and the remedy. A dataset that shares samples with the session or with another dataset (the same file loaded twice, in full or in part) is marked with a red notice; it is left out of the meta-analysis by default and out of the pooled signature replication and the across-dataset family and hub analyses, and should be removed.

Each dataset has a name field. A GEO file such as `GSE54456_raw_counts_GRCh38.p13_NCBI.tsv` is named `GSE54456` by default. Type any other name (for example `Li et al. 2014`) and press Enter; it is used in every plot, table, export and the methods text. The session's own dataset is named in the field above the slots (default "A (this session)"), and that name is saved with the session.

**Edit groups** opens the dataset's groups. In the first row, rename a group by typing a new name and pressing Enter, and change the group order by dragging a group by its handle (⠿) or with the arrows; the order is used in the contrast menus and in the dataset's plots. The table below assigns individual samples to groups. The arrows next to **Remove** move the dataset up or down in the list; comparison plots, tables and exports follow that order.

Each dataset has a colour swatch beside its name. The dataset is drawn in that colour in every figure that colours by dataset, whatever other datasets are loaded; click the swatch to change it. Colours are saved with the session.

### Step 2. How genes are matched

- Same species: by gene symbol, case-insensitive.
- Different species (human, mouse, rat, pig): by strict one-to-one orthologs, which handles renamed genes (for example Trp53 and TP53). Human, mouse and rat use MGI vertebrate homology; pig uses Ensembl Compara. Set the dataset's species in the **species** menu before adding it.
- **Custom ID map**: a two-column file that overrides both, for other species or special cases.

### Step 3. Compare a pair

Choose X and Y and click **Compare pair**. You will see:

1. The fold-change scatter, coloured by quadrant, with ranked lists of shared and discordant genes.
2. t-statistic and rank–rank concordance, and a Fisher test of hit-list overlap.
3. An RRHO map of rank–rank overlap.
4. A Bland–Altman plot.

**Export matched table** saves every matched gene with its statistics in both datasets.

### Step 4. Summarize across all datasets

Click **Compute across all datasets** for the correlation matrix and consensus table. Type a gene symbol in the **forest plot** field and click **Draw** for its effect in every dataset. The axis always includes 0, so effect sizes are compared on a common scale. Gene Explorer also shows the selected gene in every comparison dataset, each with its own groups and statistics.

### Step 5. Meta-analysis: shared signatures

The meta-analysis card combines the datasets' own results into one pooled estimate per gene. It does not merge expression values. Every dataset, the session included, is fitted by the moderated t (limma-trend) for the comparisons between datasets, whatever test is selected in the Differential Expression tab; the card says so when another test is selected there.

1. Tick the datasets to include and set each dataset's contrast in its slot. If a comparison dataset's design file has several columns, the slot lets you choose which column defines the groups and which to **adjust for / pair by**. For paired samples (lesional and non-lesional skin from the same patients), tick the patient column: the fold change and its standard error then come from the within-patient comparison, as in the session's own analysis. Without it, a paired dataset is analyzed as unpaired and its standard errors are larger (1.6-fold in a simulated 8-patient example), which gives it less weight in the pooled estimate.
2. Choose the model and the test. The default is **random effects with REML** and the **Hartung–Knapp** test, the appropriate choice when datasets differ in platform, tissue, cohort or species and when there are few datasets: on null data it kept false positives at the nominal rate with two to five small datasets, where the DerSimonian–Laird model with the z test did not. DerSimonian–Laird, the z test and a fixed-effect model (one common effect) remain available.
3. Choose whether a gene must be matched in all datasets or in at least *k*.
4. Set the shared-signature criteria: meta FDR and minimum |pooled log₂FC|; optionally, that the 95% prediction interval excludes 0 and a maximum I² (both off by default).
5. Click **Run meta-analysis**.

Results:

| Output | Content |
|---|---|
| Meta volcano | pooled log₂FC against −log₁₀ meta p; colour = I²; the shared signature is outlined |
| Heatmap | the signature genes (up to 100, ranked by |pooled log₂FC| or by meta p): log₂FC in each dataset and pooled; * = FDR ≤ 0.05 in that dataset |
| Table | pooled log₂FC with 95% confidence and prediction intervals, p, FDR, I², τ², direction agreement and each dataset's log₂FC; sortable by any column |
| Leave-one-dataset-out | the signature recomputed with each dataset omitted, and how much of it is retained |
| Exports | all tested genes (CSV); the signature as up and down gene sets (GMT), which can be loaded as a gene-set library |

A gene enters the shared signature only if it is significant after pooling, has a pooled effect at least the chosen size, and changes in the same direction in every dataset. With the prediction-interval option, the 95% prediction interval, the range expected for the effect in a new comparable study, must also exclude 0. This asks whether the direction replicates while allowing the size of the change to differ between studies. I² is not a good default filter: large studies measure fold changes so precisely that a log₂ fold change of 9 in one study and 7 in another (512-fold and 128-fold) counts as heterogeneous, so an I² limit removes the largest, best-established effects (for psoriasis, S100A7–9, SERPINB3/4, PI3). Click any gene for its forest plot, which then shows the pooled estimate as a diamond. With two or three datasets, I² and τ² are imprecise; read the leave-one-out table before relying on the signature.

**Power with few datasets.** The Hartung–Knapp test refers each pooled estimate to a t distribution on k − 1 degrees of freedom, where k is the number of datasets, and the FDR is controlled across thousands of genes. In benchsiDE's simulations it detected almost no true effects with two or three datasets, 5–37% with four and 26–57% with five, while keeping false discoveries near the nominal rate even when effects differed between datasets. The z test detected far more but did not control the FDR when effects differed between datasets. The summary states this whenever two to four datasets are combined. With two or three datasets, report the pooled estimates and the per-dataset results; if you need a signature for exploration, choose **test: z (normal)** and say so in the methods.

**Samples behind the result.** Each dataset's checkbox shows its group sizes. After the run, a table lists for each dataset the samples compared, other samples used only for the variance estimate, samples left out for a missing covariate value, the number of subjects when a patient or pair column is adjusted for, the dataset's median share of the pooled weight, and the number of genes it contributed. The gene table and CSV give the number of samples behind each gene's pooled estimate.

**Leave-one-dataset-out.** For each omitted dataset the table gives the signature recomputed without it and, in the last column, the number of signature genes whose pooled estimate keeps its direction at nominal p ≤ 0.05. The last column does not depend on the correction across genes, so it is the better guide when the Hartung–Knapp test loses a degree of freedom.

**More views of the result.**

- **heatmap**: 25, 50 or 100 signature genes, ranked by |pooled log₂FC| or meta p.
- **multi-gene forest**: type gene symbols, or leave the box blank for the signature genes with the largest pooled effects, choose how many, and click **Draw**. Each gene shows its estimate in every dataset and the pooled estimate with its interval; the axis is symmetric about 0.
- **table**: the shared signature or all tested genes, 50 to 500 rows.
- **pathway enrichment of**: choose the shared signature or the top N genes (ranked by meta p or by |pooled log₂FC|), and up, down or both, then click **Run in Enrichment tab**. The background is the genes tested in the meta-analysis. As with any top-ranked list, these p-values are optimistic for co-regulated genes.

### Step 6. Score homology families (cross-species)

Many genes have no one-to-one ortholog (for example the mouse Serpinb3a to Serpinb3d genes and human SERPINB3 and SERPINB4). These families are excluded from gene-level matching but are not lost:

1. Choose the two datasets in the family panel's **X** and **Y** selectors: the session and a comparison dataset, or two comparison datasets. They must be of different species.
2. Click **Score families**. Each family is scored as a module in each dataset.
3. The **family concordance scatter** shows one point per family (x: effect in dataset X, y: effect in dataset Y). Red and blue points are concordant and significant in both datasets; amber diamonds are significant in both but opposite in direction.
4. Click a point, or **plot** in a table row, for per-sample scores in both datasets.
5. **Clear** resets the panel.

**Family dot plot across all datasets.** Under the scatter, type member symbols of either species into **family dot plot** (for example `SERPINB3, S100A7, LCE3`; a prefix such as `LCE3` matches every LCE3 member), choose how many families, and click **Draw**. Leave the box blank for the families significant in the same direction in the most datasets. Every loaded human, mouse, rat or pig dataset with a two-group contrast is drawn, one coloured point per dataset; filled points are significant at the DE FDR within that dataset, open points are not. Each family is scored in each dataset on that species' own members, so raw values are never merged. Click a family for its per-sample scores in every dataset. The plot does not depend on the X and Y chosen above.

### Step 7. Hub neighbourhoods across datasets

1. In the Co-expression tab, under **Network hub genes**, choose the number of variable genes and the soft power β, and click **Find hubs**.
2. Click **neighborhood** in a hub's table row, or click a point on the connectivity plot and then **Neighborhood** under it, to open the **Hub neighbourhood** card: the hub and its strongest partners, with correlation computed across all samples or within groups.
3. Click **Across datasets**. The Compare datasets tab opens the **Hub across datasets** card. Click **Analyze this neighbourhood** to answer four questions in every comparison dataset:
   1. Is the neighbourhood preserved? WGCNA module-preservation Z-scores, and a permutation p-value against random gene sets matched for differential expression.
   2. Is it a hub in every dataset? The hub's connectivity rank in each dataset.
   3. Does it rewire between conditions? The change in each hub–partner correlation between the two contrast groups (Fisher z test), per dataset and pooled.
   4. How do the members behave in the meta-analysis? Their pooled effects, with and without the dataset in which the hubs were found.
4. **Find consensus hubs** ranks genes by their connectivity across all datasets (robust rank aggregation). **Export tables (CSV)** saves every table.

A neighbourhood found in one dataset should be judged by its preservation in the others, not by its strength in the dataset where it was found.

### Step 8. Transfer a signature

Under **Signature transfer and replication**, choose a signature from the session (up-regulated, down-regulated, or up and down with signs; a hub neighbourhood; or a Discovery module) and click **Score**.

1. For comparisons between species, leave **use homology families** ticked: genes without a one-to-one ortholog (for example *Serpinb3a/b/c*) are then scored through their family instead of being dropped. Open **Gene mapping in each dataset** to see how each gene was matched. To show how much of the result rests on such genes, score the up-regulated genes, tick **keep the previous result on the forest plot**, choose **up-regulated DE genes without a one-to-one ortholog, in a homology family** and click **Score** again: both signatures are drawn on one forest plot, each with its pooled estimate.
2. Read each dataset's line. *Replicates* means the score differs between that dataset's groups (Welch t-test) and differs more than for 1,000 random signatures transferred the same way, both at p ≤ 0.05, in the expected direction. *The score differs, but no more than for random genes* means the contrast changes so many genes that this signature is not distinguishable from a random one.
3. Read the forest plot: Hedges' g of the score in each dataset, the discovery dataset for reference, and the pooled estimate over the comparison datasets (model and test as chosen in the meta-analysis card). With two comparison datasets the pooled Hartung–Knapp test has 1 degree of freedom; rely on the per-dataset results.
4. **Export results (CSV)** and **Export gene mapping (CSV)** save the tables; the forest plot's data button saves an Excel sheet in Prism layout.

A gene with no one-to-one ortholog is not matched between species. Some providers name pig or rat genes by similarity to human proteins (for example SERPINB3 for a gene that NCBI and Ensembl list as LOC110261633, "serpin B3-like"); such names are not symbols of the species, have no ortholog record and are reported at loading. In the Gene Explorer panel for comparison datasets, the other dataset's gene of the same name is then shown, marked as not a verified ortholog, with the reason and the gene's homology family. Cross-dataset statistics (concordance, meta-analysis, signature replication) use verified orthologs and families only.

To use such names in all analyses, tick **Use the gene names in the matrix as given** in step 2b (it can also be changed after analysis), or **use its gene names as given** when adding a comparison dataset (and on the dataset's row). Each gene named by a human symbol that is not a symbol of its species is then treated as that human gene: it is matched one to one to datasets of another species where the ortholog tables give no match, joins that human gene's homology family, and is placed in the gene sets that hold that human gene in the human library. A name used for more than one gene is not used. The assignment rests on the provider's annotation, not on recorded orthology; the notes, the dataset row, the Gene Explorer, the enrichment results and the methods text say where it was used.

---

## 10. Tutorial G: figures, reports, sessions and methods text

### 10.1 Figure exports

- Saving a figure opens a preview first: check it, choose SVG or PNG and the file name, then click **Save** (or **Close** to cancel). Untick **Figure settings → Preview** to save at once.
- Open **Figure settings** in the header. **Export size** sets the size of exported figures; the same choice is in the preview window, where the figure is redrawn as you change it.
  - **As shown on screen** exports the figure as it is laid out in the browser window. Its type is sized for the screen, so in a column of a page it becomes small and the plot large.
  - **Print size** lays the figure out again at its size on the page, with the type in points (6 to 12 pt; 8 pt by default). Markers, lines and margins follow the type size. *Panel fitted to the data* sets the width from the number of bars, boxes or violins (9 mm each up to 6, 7 mm up to 12, 5.5 mm beyond) and gives the plot a height of 38 mm, more when significance brackets need it; figures of other kinds are given the single-column size. *Single column* (85 mm), *1.5 columns* (114 mm) and *double column* (174 mm) set the width, and *custom* sets width and height in millimetres (leave the height empty for an automatic height). The preview states the size in millimetres. SVG files state their size in millimetres, and PNG files (300 or 600 dpi) record their resolution, so both are placed at that size in Illustrator, Inkscape, Word or PowerPoint. The screen **Fonts** setting does not change a print-size export.
  - **Screen proportions (pixels)** are the earlier fixed shapes (single column 4:3 or 1:1; double column 7:4 or wide), with screen type.
- **Axes** chooses between grid lines and axis lines with tick marks and no grid, for every plot and export.
- **Significance** chooses how a significant comparison is marked: a straight line over the two groups (default) or a line with a tick at each end.
- All text is set in Arial, on screen and in exported figures.
- **Fonts** sets the type size: screen, paper (1.5×) or poster (2×). Margins adjust automatically.
- **Axis labels**, **Label size** and **Long labels** set the tick labels: orientation (auto, horizontal, 45°, vertical), label size, and long-label handling (wrap, full length, or shortened). With wrap or full length, labels are never cut off; the figure margin grows instead.
- The camera icon on any plot saves it as SVG, the recommended format for publication, with a caption file (a draft caption written from the figure, the data and settings, and the notes shown with it). Untick **caption file** in the Save figure window if you do not want it.
- The **Swap axes** icon beside it draws the figure with its two axes exchanged, so a tall figure (a forest plot of many genes, the homology-family dot plot) becomes wide, and the reverse. Margins, labels and the print-size export are fitted to the figure as drawn; click it again to restore the figure. See [Figures and exports](../wiki/Figures-and-Exports.md#swapped-axes).
- **Colours** (header): the group palette (default, Okabe–Ito and Tol bright, both colour-blind safe, ColorBrewer Dark2, greyscale), the up/down colours, the heatmap scale (RdBu, PuOr, PiYG, BrBG, blue–white–red) and the continuous scale (viridis, cividis, magma, inferno, greyscale). Any single group can be given its own colour. The choice applies to every plot and export and is saved with the session.
- The **Download data** icon on any plot saves an Excel workbook of the plotted values, with a sheet laid out as a GraphPad Prism table (Column, Grouped or XY) so the figure can be redrawn in the same style as your other figures. In Prism, create a table of the type named on the Notes sheet and paste or import the Prism sheet.
- **Summary figure** (header) composes four panels with a caption file: PCA, volcano or MA plot, the heatmap as currently drawn, and the enrichment dot plot when a current over-representation or GSEA result is on screen (otherwise the expression patterns). The caption states what each panel shows and the test used.
- In the Gene Explorer, add genes with **+ Add to comparison**, then choose **Export panel figure** for a multi-panel figure with statistics (one panel per gene), or **Export this figure** for the multi-gene comparison as shown, with its significance brackets.

### 10.2 Autopilot: a set of figures for one comparison

**Autopilot** (header) makes one figure for each question you tick about a comparison, and saves them as a PowerPoint file with movable panels.

1. **Declare.** Choose the two groups and the thresholds, tick the questions, and choose the gene-set library, the sizes of the gene sets tested (10 to 500 genes by default), the heatmap of the top genes (how many genes; rows by hierarchical clustering or k-means clusters) and the figure format (width, 7 to 9 pt Arial, panel letters). Read the sentence that says which group a positive log₂ fold change refers to; if the groups are the wrong way round, click **Swap the two groups**. The test and covariates are those of the Differential Expression tab; set them there first. Click **Run**.
2. **Check.** Read the number of genes called and the quality-control flags. If there are flags, tick that you have read them to continue, or close the window and deal with them (exclude a sample, change the test) before starting again.
3. **Choose.** Tick the gene sets to show in each enrichment panel, then choose the genes of the gene panels (up to nine). Three kinds of choice hold up to a reader: genes named before the experiment (the gene knocked out, known markers of the model, the genes of your hypothesis), which you type in whether or not they are called; a rule that fits in one sentence, filled in by a button (**Smallest p**, the default; **Largest change**); and genes that carry a result of another panel (**From the gene sets ticked above**, **Selected on the volcano plot**, **Multi-gene comparison list**). The table under the box gives each listed gene's log₂FC, FDR, call and mean counts, and says what to check before showing it: not called, few counts in both groups, no adjusted p, or one sample holding most of a group's counts. What is ticked or listed at the start is the default (smallest p; for GSEA the largest scores in each direction); anything you change is recorded in the caption and in the decision log, with the rule used. Each gene panel shows the declared test: a bracket between the two groups with the log₂ fold change and the adjusted p above it.
4. **Figures.** Look through the figures and their draft captions. **Save PowerPoint (.pptx)** gives one slide per figure at its printed size: every panel is a separate picture and every panel letter a text box, so panels can be moved, resized or re-lettered, and the caption is in the slide notes. **Save everything (.zip)** adds the figures and panels as images, the tables, captions, methods text, the decision log and the session.

| Question | Figure |
|---|---|
| What changes? | Volcano, MA plot, heatmap of the top genes |
| Which processes? | Over-represented sets among genes up and down, GSEA, running scores |
| Which genes should be shown? | One panel per gene |
| How does it unfold? | Patterns, course volcano, genes called in each comparison (three or more groups) |
| Does it replicate? | Agreement with comparison datasets, meta-analysis (comparison datasets loaded) |
| Is it coordinated? | Connectivity against differential expression, network of candidates (screening; off by default) |
| Is the data fit to compare? | Library sizes, PCA, sample correlation, p-value histogram (supplementary) |
| Does it hold up? | Calls under the other tests, across thresholds, and with each sample left out (supplementary) |

Autopilot leaves the Differential Expression tab on the declared comparison. The decision log separates what you declared before seeing results from what you chose afterwards; keep it with the figures.

### 10.3 Methods text

The **Auto-generated methods text** card on the Overview & QC tab describes exactly what you ran, with citations. It updates as you change settings. Click **Copy to clipboard** and paste it into your manuscript.

### 10.4 Report

**Generate report** (header) produces a single HTML file with results, figures, methods and citations.

### 10.5 Sessions

**Save session** writes a JSON file containing all settings: group assignments, names and order, design type, method, thresholds, covariates, whether gene names are used as given, clustering and Discovery settings, meta-analysis settings and the figure settings (colours, fonts, labels, export size, axes and significance style). It does not contain the expression data or the comparison datasets; add those again after loading the session. **Load session** restores them. The file records the application version, and a warning appears if you load it into a different version. **Load different data** returns to the start screen.

### 10.6 DESeq2 in R

**DESeq2 script (R)** (Differential Expression tab) downloads an R script, pre-filled with your contrast and sample selection, that runs DESeq2 on your original files. The **DESeq2** button of the tab runs the same method in the browser on the genes kept by the filter (Tutorial A, step 3).

---

## 11. Tutorial H: verifying the statistics in your own browser

### 11.1 Self-test (in the application)

1. Click **Validate statistics** in the header.
2. benchsiDE regenerates fixed synthetic datasets and runs them through the same functions the tabs use; there is no separate test-only code path.
3. The 23 components (filterByExpr, TMM, MDS, the moderated t and its empirical Bayes prior, voom, DESeq2, significant-gene calls, Benjamini–Hochberg FDR, the moderated F, CAMERA and its inter-gene correlation, FRY, over-representation p-values, a regression fit, the power model, and five meta-analysis models and tests) are compared with reference values computed in R (edgeR, limma, DESeq2, metafor, RNASeqPower), scipy and statsmodels. The badge reads **✓ all 23 components pass** when every value is within its tolerance. Click a row to see the compared values side by side.
4. Click **Download evidence (JSON)** to save the record, which includes your browser's engine string.
5. If any component fails, open an issue on GitHub and attach the evidence file.

### 11.2 Timing benchmark

**Validate statistics → Timing benchmark…** runs a fixed analysis on synthetic datasets of increasing size in your browser and reports the time for each step. Close other tabs first. The datasets can be exported to time other tools on the same computer.

### 11.3 Validation on public data (repository)

The repository's validation on public data is not run from the application. It compares the application's results on GEO GSE63310 with R results (70 checks), and is run automatically in Chromium, Firefox and WebKit on every change to the repository (the Actions tab on GitHub shows the result). To run it yourself, see [VALIDATION.md](../VALIDATION.md). The repository also runs 33 engine checks on public datasets (`tests/engine/`): every tab and analysis, every export, and loading, annotation, matching between species and figure export; and a randomized comparison with R is recorded in `validation/fuzz/README.md`. The full validation record, with parity on seven public datasets and the false-positive calibration, is in the repository's `validation/` folder.

---

## 12. Checklist before you report results

- [ ] QC reviewed; any excluded sample is justified and stated in the methods.
- [ ] Design type matches the experiment (numeric only for ordered variables).
- [ ] The DE method matches the data (the moderated t, which every dataset starts with, or voom or DESeq2 for raw counts), it was chosen before looking at the genes it calls, and the note under the volcano plot does not name large changes that were not called.
- [ ] Covariates are included where the design requires them, and are not confounded with the groups.
- [ ] Groups read from sample names (automatically or by the sample-name syntax) have been checked on the review step.
- [ ] Gene-set results state which test was used and what question it answers; for rat and pig, that the library is the human sets transferred through orthologs.
- [ ] A comparison between species states how genes were matched (one-to-one orthologs, homology families, and gene names used as given if that option was on).
- [ ] Discovery results are reported as hypotheses unless they survive FDR and are replicated.
- [ ] A meta-analysis states the model and test, the number of datasets and the samples in each; with two or three datasets, any signature from the z test is reported as exploratory.
- [ ] Figures made with Autopilot are kept with their decision log; gene sets and genes chosen by hand are described as chosen.
- [ ] The methods text has been copied from the application after the final analysis.
- [ ] The session file and application version are archived with the data.
