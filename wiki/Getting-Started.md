# Getting started

## Three ways to run the application

| Build | Network use | Typical use |
|---|---|---|
| Hosted (<https://www.benchside.org>) | Loads the page and the plotting library once | Everyday analysis |
| `index.html` from a release | Loads the plotting library from its CDN | Version-pinned, archived analyses |
| `benchside-offline.html` from a release | None | Air-gapped systems, controlled-access data |

All three builds contain identical application code. The offline build additionally embeds Plotly.js 2.32.0.

## Minimum inputs

An expression matrix with genes in rows and samples in columns. A design file is optional; without one, groups are read from the sample names (automatically, or from the parts of the names that you assign) and can be edited before analysis. The files of a sequencing-service delivery (matrix and sample tables) can be loaded together. See [Input formats](Input-Formats.md).

## The analysis flow

1. Load the matrix, and optionally the design. Choose the species; human, mouse, rat and pig have built-in annotation.
2. Review the detected settings: grouping factor and groups, design type, normalization, input units and filter.
3. Click **Analyze**. Every tab is computed from the included samples.
4. Toggle samples in the sample bar to include or exclude them. Statistics that are fast to compute are recomputed at once; results started with a **Run** button (enrichment, hub genes, discovery, traits, dataset comparison) show an out-of-date notice until they are run again.

For a guided first run with the included demo dataset, follow Tutorial A in the [User Guide](../docs/user-guide.md).
