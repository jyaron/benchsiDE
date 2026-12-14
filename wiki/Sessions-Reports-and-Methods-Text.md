# Sessions, reports and methods text

## Sessions

**Save session** writes a JSON file containing the analysis state: sample inclusion, group assignments, names and order, design type, normalization, filter, DE method, contrast and thresholds, covariates, annotation choice, whether gene names are used as given, clustering and Discovery settings, meta-analysis settings, and the figure settings (colours, fonts, labels, export size, axes and significance style). The file does not contain the expression data, and it does not contain the comparison datasets. To restore, load the same data files, then **Load session**, and add the comparison datasets again.

The file records the application version. Loading a session saved by a different version displays a warning, because defaults or methods may have changed.

## Methods text

The Overview & QC tab contains **Auto-generated methods text**, which describes the analysis as performed: input dimensions, filter, normalization, methods, thresholds, covariates, gene-set tests and cross-dataset procedures, each with its citation. It also states how the groups were read when they came from the sample names, which gene-set library was used and whether it is orthology-mapped, and how genes were matched between species. It updates when settings change. Copy it after the final analysis.

## Report

**Generate report** writes a single self-contained HTML file with the settings, sample table, DE summary and top genes, figures, Discovery results, methods text and references.

## DESeq2 companion script

**DESeq2 script (R)** writes an R script for the current contrast and sample selection, for users who want to run DESeq2 in R on the original files (the DESeq2 option of the tab fits the genes kept by the filter).
