# Multiple contrasts

## All pairwise contrasts

**Run all pairs (current method)** computes every pairwise contrast with the current method and thresholds. FDR is controlled within each contrast; no joint model across contrasts is fitted.

Outputs:

- A summary table of up and down hits per contrast.
- An UpSet plot of hit-set intersections. Click a bar for its genes.
- A volcano grid with one panel per contrast.
- **Fold-change violins**: for each contrast, a violin of the log₂ fold changes of the genes called up (red) and one of the genes called down (blue), with their numbers above and below. The area of a violin is proportional to its number of genes, on one scale for the figure. Grey points behind the violins are the genes tested in the contrast, called or not (a random sample of about 1,200 when there are more). Dashed lines mark the fold-change threshold. Choose all pairs, or every group against one reference group. Click a point for the gene. The numbers are those of the summary table; each contrast is tested on its own.

## Venn diagrams

Select two or three contrasts and a direction (either, up only, down only). Region counts are exact set partitions. Circle areas are not proportional to counts, because exact area-proportional three-set diagrams are generally impossible; the plot states this. Click a region to list its genes; the list can be drawn as a heatmap, tested for enrichment, compared in the Gene Explorer, copied or exported. **Export regions CSV** writes every gene with its membership pattern.

## Comparing two contrasts

**Compare two contrasts** plots the log₂FC of one contrast against another, with a regression line, and lists genes shared by both contrasts or exclusive to one.

## Enrichment across contrasts

See [Gene-set testing](Gene-Set-Testing.md).

## Any-group test

For the question "does this gene differ among any groups", use the genome-wide moderated F test (Group Patterns tab), which uses all samples in a single test rather than many pairwise tests.
