# Design types

The **Design type** setting on the review step determines how group labels are interpreted.

| Setting | Use for | Effect |
|---|---|---|
| Auto-detect | Most cases | Numeric if every group label is a number; categorical otherwise |
| Time course / dose–response (ordered numeric) | Time points, doses, concentrations | Numeric x-axis spaced by value; group means connected by lines; Spearman trend statistics |
| Categorical (genotypes / treatments / conditions) | Genotypes, treatments, cell types | Categorical axis; no connecting lines; no trend statistics |

## Why the distinction matters

A trend statistic assumes that groups have a meaningful order and spacing. Knockout lines or treatments have neither, so fitting a trend across them produces a number without meaning. Conversely, treating time points as unordered categories discards information.

If numeric labels are codes rather than quantities (for example genotype IDs 1, 2, 3), choose **Categorical** explicitly. The review step previews the consequences of the current choice before analysis.

## Grouping factor

With a design file of several columns, the review step states which column is used for grouping. A time factor (a column named as a time, holding numbers with at least three distinct values) is used when there is one, and a time factor crossed with one other factor gives one group per combination (for example `Strain × Day`). Any column, or a combination of two, can be chosen under **Group by factor**.

## Two factors

When the groups are combinations of two factors, the Gene Explorer draws the first factor's levels as separate lines over the second, and the **Two-factor design** card on the Differential Expression tab compares two levels at each value of the other factor and tests the interaction. See [Differential expression](Differential-Expression.md).

## Group order and names

For categorical designs, a group is moved by dragging it by its handle in the sample bar, or with the arrows; groups that are numbers stay in numeric order. The first group is the default baseline for fold changes and pairwise comparisons. The pencil after a group name renames the group; the samples and all statistics are unchanged. **Hide samples** reduces the sample bar to one line, and the arrow before a group name collapses that group. The groups of a comparison dataset are renamed and reordered under **Edit groups** in its row.
