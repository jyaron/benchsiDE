# Heatmaps

## Heatmap tab

| Setting | Options |
|---|---|
| Rows | Top 25, 50, 100 or 200 most variable genes (among the better-expressed half of the kept genes; [Quality control](Quality-Control.md#most-variable-genes)), top DE genes of the current contrast, or a gene list sent from the DE tab (volcano or MA selection, Venn region) |
| Row order | Hierarchical clustering, or k-means with k chosen by the largest mean silhouette (auto) or set by the user (2 to 12) |
| Columns | Sample labels or group labels |

Values are z-scores per gene across the included samples. The colour scale runs from blue (low) to red (high) by default; other scales, including colour-blind-safe ones, are under **Figure settings → Edit colours** in the header. The figure height grows with the number of rows so that every gene label remains legible.

With k-means ordering, an elbow plot under the heatmap shows the within-cluster sum of squares and the mean silhouette for each k on the genes and samples in use, the caption warns when the smallest cluster is very small, **Cluster enrichment** tests each cluster against the loaded gene-set library (see [Gene-set testing](Gene-Set-Testing.md)), and **Export clusters** saves the assignment.

## Module heatmaps

From Discovery cards and enrichment gene panels, **Heatmap (all N)** exports every member gene of a module as a z-scored heatmap, with a module-score strip above the matrix and group dividers through both. There is no cap on the number of genes.
