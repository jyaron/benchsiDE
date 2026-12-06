# Orthologs and homology families

## One-to-one orthologs

Datasets of different species are matched through strict one-to-one orthologs, for any pair among human, mouse, rat and pig. This resolves renamed orthologs such as Trp53 and TP53, which symbol matching misses.

| Pair | Source |
|---|---|
| Mouse–human | MGI homology report (HOM_MouseHumanSequence.rpt) |
| Rat–human, rat–mouse | MGI vertebrate homology (HOM_AllOrganism.rpt) |
| Pig–human, pig–mouse, pig–rat | Ensembl Compara (ortholog_one2one) |

A pair is used only when each gene has exactly one partner in the other species. The tables are rebuilt from their sources by `scripts/build_orthology.py`. Set the species of a comparison dataset in the **species** menu before adding it.

## Genes without one-to-one orthologs

Some gene families expanded independently in each lineage. The mouse genes Serpinb3a, Serpinb3b, Serpinb3c and Serpinb3d correspond jointly to human SERPINB3 and SERPINB4, with no one-to-one pairing. Such genes are excluded from gene-level matching, because any pairing would be arbitrary.

## Homology families

To retain these genes, benchsiDE builds homology families: connected groups of the homology classes, merged by shared members (union–find), so that a whole expanded family forms one unit. Families hold their human, mouse, rat and pig members; a family is used for a pair of species when its members are not one to one between those two species.

**Score families** (Compare datasets tab) compares any two loaded datasets of different species, chosen as X and Y: the session and a comparison dataset, or two comparison datasets. Each family is treated as a module:

1. In each dataset separately, the family score is the mean z-score of its members present in that dataset.
2. The group effect is tested within each dataset by Welch t on the family scores, with BH correction across families.
3. Agreement between datasets is reported as direction concordance.

## Family concordance scatter

One point per family: x is the effect in dataset X, y the effect in dataset Y. Point size reflects the number of matched members.

| Colour | Meaning |
|---|---|
| Red | Concordant up; significant in both datasets |
| Blue | Concordant down; significant in both datasets |
| Amber diamond | Significant in both datasets, opposite directions |
| Grey | Not significant in at least one dataset |

Click a point, or **plot** in the table, for per-sample scores in both datasets.

## A gene that is not matched

In the Gene Explorer, a gene of the session that has no match in a comparison dataset of another species is reported with the reason. If the dataset holds a gene of the same name, it is shown with the note that it is not a verified ortholog, and a homology family that contains the gene is named. Cross-dataset statistics use verified orthologs and families only, unless gene names are accepted as given (see [Identifiers and annotation](Identifiers-and-Annotation.md)).

## Custom mappings

For other species, or to override the defaults, load a two-column **Custom ID map** (source identifier, target identifier). Identifiers mapping to more than one target are dropped.
