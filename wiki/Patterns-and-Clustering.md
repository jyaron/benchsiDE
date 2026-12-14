# Patterns and clustering

## Moderated F test

**Genome-wide moderated F (any group differs)** tests, for each gene, whether any group mean differs from the others, using all samples and empirical-Bayes variance moderation. It is the appropriate first test in designs with more than two groups.

## Patterns across groups

**Patterns across groups** groups genes by the shape of their profile over the groups: which rise after the first group and stay up, which peak in the middle, which fall and recover. It needs at least three groups, and works for time courses, dose series and unordered groups.

### Which genes are clustered

| Choice | Genes |
|---|---|
| Genes that differ most between groups (default) | Genes with FDR at or below the setting of the moderated F test above (0.05 unless changed), those with the largest F first, up to 500, 1,000 or 2,000. The test is run for you if it has not been. |
| Most variable genes | The 500, 1,000 or 2,000 genes with the largest variance over the included samples. This also admits genes that are noisy within groups without differing between them. |

If fewer than 20 genes pass the F test, or no group has replicates, the most variable genes (among the better-expressed half of the kept genes) are used and the note above the plots says so.

### How they are clustered

1. Each gene is z-scored over the included samples, and its z-scores are averaged within each group: the gene's profile.
2. Profiles are clustered by k-means with seeded k-means++ initialization, so repeated runs give identical results.
3. Patterns are numbered in the order of their peak: P1 peaks in the earliest group.

### Reading the view

| Part | What it shows |
|---|---|
| Pattern panels | One panel per pattern: the line is the pattern's centre, the band the middle half of its genes in each group (25th to 75th percentile). The title gives the number of genes and a description in words, such as "down after Day 0, back by Day 14". All panels share one vertical scale. |
| Heatmap | Every clustered gene, in rows grouped by pattern (a coloured strip names each block); within a block, genes with the largest range come first. There is one column of equal width per group, so the width of a column carries no meaning. |
| Map of the genes | Set **beside the panels** to **map of the genes (PCA)** to replace the heatmap. Each point is a clustered gene, placed by the first two principal components of the profiles and coloured by pattern; each line from the centre points towards the genes that are high in that group. Separate clouds mean distinct patterns; one continuous band or ring means the patterns are sections of a continuum and their borders are arbitrary. Click a point to open the gene. With three groups every profile lies on one circle, so the map adds nothing to the panels. |
| Heatmap values | **z-score of each gene**: the gene's group means standardized over the groups, which shows shape only. **Change from the first group (log₂)**: each group mean minus the first group's, which also shows size; the colour scale ends at the 98th percentile of the absolute changes. |
| Gene table | The genes of the chosen pattern, or of all patterns: pattern, the groups in which the gene is highest and lowest, its range (largest difference between two group means, log₂), and the F and FDR of the moderated F test. Click a column heading to sort, a row to open the gene. **Protein-coding only** hides other biotypes from the list without changing the patterns. |

Click a pattern's panel, or choose it in the **pattern** list, to show its genes and frame its panel. **Enrichment of this pattern** runs an over-representation test of that pattern's genes in the Enrichment tab, against all the clustered genes as background (so it asks what distinguishes this pattern from the others, not from the genome). **Export genes (CSV)** saves every clustered gene with its pattern, the pattern's description and the statistics.

The description of a pattern is read from its centre and is a label, not a test. "Back by" means the centre has returned at least 60% of the way to its starting level by the last group, and "partly back" at least 30%.

A gene's pattern comes from the shape of its z-profile, and "highest in" from its group means, so a gene with two nearly equal high groups can sit in a pattern whose centre peaks in the other one.

## Change over the groups

**Change over the groups** is a volcano plot for a design with three or more groups, such as a time course. It needs at least three groups with two or more samples each.

| Part | What it shows |
|---|---|
| Course volcano (left) | One point per gene. Horizontal: the log₂ fold change of the comparison in which the gene changes most, with its sign. Vertical: −log₁₀ FDR of the moderated F test across all the groups. A gene is coloured when its F test FDR is at or below the setting of the moderated F card (0.05 unless changed) and its largest \|log₂FC\| reaches the Differential Expression threshold. |
| Counts (right) | The number of genes called up (above zero) and down (below zero) in each comparison, by the FDR, fold-change threshold, test and covariates set in the Differential Expression tab. |
| One comparison | Click a bar to draw that comparison's ordinary volcano under the two plots. **Open this comparison in Differential Expression** sets it as the contrast of that tab. |

**Compare each group with**

| Choice | Comparisons | Use |
|---|---|---|
| The first group (default) | Day 2 vs Day 0, Day 4 vs Day 0, … | How far each gene is from the start, and when it is farthest. |
| Another group | each other group vs that group | For an unordered design: how each group differs from the control you name. |
| The group before it | Day 2 vs Day 0, Day 4 vs Day 2, … | When each gene changes. A gene that drifts by small steps has a small largest step and may not be coloured in this view. |

**Colour by** the comparison of the largest change (dark for the earliest, light for the latest) or by the pattern of the panels above; genes that are called but were not among the clustered genes are grey-blue. Click a legend entry to hide or show its genes, and a point to open the gene. **Export CSV** saves every gene with its F test, its largest change and the log₂ fold change and FDR of each comparison.

Three points to keep in mind:

1. The horizontal value is the largest of several fold changes, so it overstates the typical effect of a gene; it is a summary for the plot. Report fold changes from the single comparisons.
2. The vertical axis is always the limma-trend moderated F without covariates, as in the moderated F card. The comparisons use the test chosen in the Differential Expression tab (DESeq2 for raw counts unless you chose another) and its covariates, so a gene can pass one and not the other.
3. Each comparison's FDR is corrected within that comparison. The counts are not corrected for the number of comparisons; the F test is the single test across the groups.

For an ordered numeric design the PCA on the Overview & QC tab also joins the group means in order with arrowheads (**path through the group means, in order**), which shows whether the samples return towards the start or keep moving away.

## Choosing k

The default is six patterns. Any k from 2 to 12 can be set. **How the number of patterns was chosen**, under the plots, opens a plot of the within-cluster sum of squares and the mean silhouette for each k on the genes in use.

With **auto (silhouette)**, k from 2 to 10 is evaluated and the k with the highest mean silhouette width is chosen.

| Mean silhouette | Interpretation |
|---|---|
| Above 0.5 | Well-separated clusters |
| 0.3 to 0.5 | Moderate structure |
| Below 0.3 | Profiles form a continuum; treat clusters as a descriptive partition |

The automatic choice uses the silhouette and not the elbow, because an elbow criterion selected four or five clusters regardless of the true structure in benchmarks with known cluster numbers. It has two known limits. With three groups the profiles lie near a circle and the silhouette favours k = 2 whatever the number of patterns. On real time courses the strongest split is often between genes that go up after the first time point and genes that go down, so the largest silhouette is again at k = 2 although several distinct shapes are present; the note then says so, and a larger k splits those two by when the genes change. The plot of k is an aid for choosing by eye (Thorndike, 1953).

## Gene-set module score

Paste a list of genes into **Gene-set module score** to plot their mean z-score per sample.

## Reference

Rousseeuw PJ (1987) J Comput Appl Math 20:53. Thorndike RL (1953) Psychometrika 18:267.
