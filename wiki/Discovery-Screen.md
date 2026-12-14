# Discovery screen

The Discovery tab tests many candidate modules for coordinated change. Its purpose is to find groups of related genes whose members each change modestly, so that few pass a per-gene test, but which together show a consistent shift.

## Candidate modules

| Source | Definition |
|---|---|
| Gene families | Genes sharing a symbol stem (for example Skint1 to Skint11) |
| Loaded GMT library | Each set in the library |
| HGNC gene groups | Curated human gene groups; for non-human data, matched by case-normalized symbol (an orthology approximation) |

Modules are tested if their size in the filtered data lies within the size limits (default 3 to 100).

## Module score

For each sample, the module score is the mean z-score of the module's genes, with each gene standardized across the included samples.

## Tests

| Design | Test |
|---|---|
| Two groups | CAMERA (limma), a competitive test that inflates the variance by the estimated inter-gene correlation. Parametric; no permutation floor. |
| Three or more groups | Seeded permutation test against size-matched random modules. The inter-gene correlation is shown for each module as a caution, because random-set nulls understate it. |

### Inter-gene correlation (two groups)

| Setting | What CAMERA does | Use |
|---|---|---|
| **estimated per module** (default) | Measures the correlation among the module's members from the residuals and widens the variance of the module statistic by it (limma `camera(inter.gene.cor = NA)`) | Calibrated. Low power with few samples: often no module reaches FDR ≤ 0.05 |
| **fixed at 0.01** | Uses the same small correlation for every module (limma's default, `inter.gene.cor = 0.01`), on more degrees of freedom | A ranking of modules. Not a calibrated test when members are more correlated than 0.01 |

With the fixed setting more modules pass, and the reason is not more information: the test no longer uses the measured correlation. Members of gene families and co-regulated sets are usually correlated well above 0.01, so their variance is understated and they are over-called; such modules can reach FDR ≤ 0.05 also when the sample labels are shuffled. When the fixed setting is chosen, the summary carries a warning that says how many of the modules at FDR ≤ 0.05 have a measured correlation above 0.01 and how many modules reach FDR ≤ 0.05 with the estimated correlation; each card gives the p and FDR under the estimated correlation beside its own; the CSV has both; figure captions, the report and the methods text name the setting. Report modules found only with the fixed setting as a ranking for follow-up. Autopilot always uses the estimated correlation.

## Module heatmap

Below the cards, the scores of the 20 leading modules are shown in every included sample, the module with the smallest p at the top. The samples are ordered by group with a line between the groups. Up to 16 samples are named under their columns; with more, the group names are written there and the sample names are in the hover text, so that the axis is labelled at every export size.

FDR is controlled by Benjamini–Hochberg across all candidates. Overlapping modules are positively dependent, a condition under which BH remains valid.

## In Autopilot

[Autopilot](Autopilot.md) runs the screen for its question "Do gene families move together?". There it uses the samples of the two declared groups only, so that the two-group CAMERA test applies also when the dataset has more groups; in the Discovery tab every group with two or more samples enters, and with more than two groups the test is the permutation F test. Autopilot screens gene families and curated gene groups only, and uses the estimated inter-gene correlation whatever the tab is set to, and makes a figure only when a module reaches FDR ≤ 0.05; a list of modules at nominal p is a list for follow-up, not a figure for a deck. The Discovery tab still shows the nominal list with the number expected by chance.

## Result tiers

- **Significant**: FDR at or below 0.05.
- **Hidden module**: significant as a module while fewer than 25% of members are individually significant.
- **Nominal tier**: shown only when no module survives FDR; modules with nominal p at or below 0.01, labelled as nominal. These are ranked hypotheses, not findings.

## Robustness

A leave-one-out note appears on a result card when the direction of the module's effect depends on a single sample.

## Interpretation

Structural gene families (for example DEAD-box helicases) can move together because of global changes in cell composition or proliferation rather than a shared regulatory programme. Functionally coherent families are stronger candidates. Confirm results in an independent dataset before reporting them as findings.

## Reference

Wu D and Smyth GK (2012) Nucleic Acids Res 40:e133.
