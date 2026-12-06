# Input formats

## Expression matrix

| Property | Requirement |
|---|---|
| Delimiter | Tab or comma; detected automatically |
| Orientation | Genes in rows and samples in columns |
| Identifier column | First column; symbols, Ensembl gene IDs (version suffix tolerated) or NCBI/Entrez integers |
| Sample columns | One per sample. Repeated names are numbered in file order (`m5_1`, `m5_2`, …) and reported. When every sample has two value columns (`<name>_count` and `<name>_cpm`, as in sequencing-service deliveries), the count columns are used and the others are ignored. |
| Annotation columns | Detected by content (for example gene name, biotype) and excluded from the numeric matrix |
| Values | Raw counts, CPM/TPM/FPKM, or log-scale values |

### Value types

The review step classifies the values as raw counts, normalized linear values or log₂ values, and the classification can be overridden with **Values are**. The classification determines which methods are available:

| Units | TMM | filterByExpr | voom | Moderated t | Welch t |
|---|---|---|---|---|---|
| Raw counts | yes | yes | yes | yes | yes |
| CPM / TPM / FPKM | no | no | no | yes | yes |
| log₂ | no | no | no | yes | yes |

Non-integer counts (for example estimated counts from Salmon) are accepted on the counts path. Classification is automatic and can be overridden with **Values are**.

## Design file

Tab- or comma-separated, in either orientation (samples in rows with factors in columns, or factors in rows with samples in columns). Sample names must match the matrix headers; a value suffix kept from the matrix (`_count`, `_cpm`, `_tpm`) is ignored. All line-ending conventions are accepted.

The first factor is used for grouping unless another is selected, with two exceptions that the review step states: a time factor (a column named as a time, such as `Day` or `Hours`, holding numbers with at least three distinct values) is preferred, and a time factor crossed with one other factor gives one group per combination (for example `Strain × Day`). Additional factors can be used as covariates.

## Without a design file

Groups are read from the sample names: identical names form a group, and sample-number and replicate parts are otherwise removed (`WT_1`, `WT_2` → `WT`).

When the names are made of parts (for example `WT_P3_+Dox`: line, passage, treatment), the **Sample-name syntax** panel on the review step lets you set the separator, which parts define the group, which are kept as design columns only (available as covariates) and which are not used, whether a number at the end of a part is dropped (`KO-1`, `KO-2` read as `KO`), and how the group parts are joined. The groups and their sizes are shown as the settings change. The syntax is applied by default only when the automatic reading gives no usable groups (every sample alone, or all samples in one group) and the parts give groups of at least two samples. A design file replaces it. The same panel is offered for comparison datasets under **Edit groups**.

## Sequencing-service deliveries

A delivery that consists of an expression matrix with separate sample tables (for example Plasmidsaurus: `<run>-expression-matrix.tsv`, `<run>-mapping-stats-reads.csv`, `<run>-gene-biotype-5plus_reads-summary.csv`) can be dropped as several files at once, at onboarding or as a comparison dataset. The samples are named and ordered from the tables, a design is built from the sample labels, and the mapping statistics are reported per sample, with a flag for a sample with an unusually low fraction of uniquely mapped reads. The matrix alone also loads; the samples are then in one group until groups are entered or a design file is added. See section 2.2a of the [User Guide](../docs/user-guide.md).

## Gene-set files (GMT)

One set per line: set name, description, then member genes, separated by tabs. Members can be symbols or identifiers; matching is case-insensitive. Sets are tested only if their number of members present in the filtered data lies within the size limits (default 5 to 2,000).

## Annotation files

Two columns, tab-separated: identifier and symbol. Common formats (HGNC, MGI, BioMart exports) are recognized automatically. Only tab is used as the delimiter, so descriptive fields that contain commas are read correctly.

## Session files

JSON files written by **Save session**. See [Sessions, reports and methods text](Sessions-Reports-and-Methods-Text.md).
