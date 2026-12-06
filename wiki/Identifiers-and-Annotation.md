# Identifiers and annotation

## Built-in annotation

For mouse, human, rat and pig, benchsiDE embeds identifier-to-symbol tables:

| Species | Source | Identifier types |
|---|---|---|
| Mouse | MGI (MRK_ENSEMBL.rpt and MGI_EntrezGene.rpt) | Ensembl, Entrez |
| Human | HGNC complete set | Ensembl, Entrez |
| Rat | RGD GENES_RAT | Ensembl, Entrez |
| Pig | NCBI Gene (Sus_scrofa.gene_info) and Ensembl | Ensembl IDs of the reference assembly (Sscrofa11.1) and of the breed assemblies in Ensembl (for example Large White, `ENSSSCG00025…`), Entrez |

Select the species on the start screen and click **Use built-in annotation**. The source and its citation are added to the methods text. The tables are subsets of the source files, redistributed under the providers' terms (MGI and RGD: CC BY 4.0; HGNC: CC0 1.0; NCBI Gene and Ensembl: no restriction on use); see [THIRD_PARTY_NOTICES.md](../THIRD_PARTY_NOTICES.md). A pig gene takes its NCBI Gene symbol, otherwise its Ensembl gene name; a gene of a breed assembly takes the symbol of its one-to-one gene in the reference assembly. A placeholder in a matrix's gene-name column (`--`, `NA`, empty) is ignored and the gene is named from its identifier.

## Unmapped identifiers

If some identifiers are not found, the start screen reports the number and offers **Download unmapped IDs**. Typical causes are retired identifiers, non-coding features absent from the annotation release, or identifiers from another species.

## Gene names assigned by a provider

Some matrices of rat, pig or mouse data name genes by human gene symbols that are not symbols of the species, as when a provider names genes by similarity to human proteins. Such a gene has no ortholog record under that name. The loading notes report the number of such names. With **Use the gene names in the matrix as given** (step 2b; also offered for each comparison dataset), each such gene is treated as that human gene: it is matched to datasets of another species where the ortholog tables give no match, joins that human gene's homology family, and is placed in the gene sets that hold that human gene in the human library. A name used for more than one gene is not used. The pairing rests on the provider's annotation, not on recorded orthology, and every result that uses it says so. The option is off by default.

## Custom annotation

Supply a two-column file (identifier, symbol) for species or identifier types not covered by the built-in tables. The file is cited as a user-supplied mapping.

## Gene links

The Gene Explorer links each gene to external resources appropriate to its species (Ensembl, NCBI Gene, MGI, RGD, GeneCards). Links open in a new tab; no expression data is sent.

## Identifiers in comparisons

Gene matching between datasets is described in [Cross-dataset comparison](Cross-Dataset-Comparison.md) and [Orthologs and homology families](Orthologs-and-Homology-Families.md).
