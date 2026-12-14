# Differential expression

## Methods

| Method | Model | Requires | Notes |
|---|---|---|---|
| Moderated t (limma-trend) | Linear model on log₂ CPM per gene, empirical-Bayes variance moderation toward a mean–variance trend (limma `lmFit` + `eBayes(trend = TRUE)`) | Any input | The test a dataset starts with when the input is not raw counts (CPM, TPM, FPKM, log values). Close to voom when library sizes are similar. Supports covariates. |
| voom | Precision weights from the mean–variance trend, then the moderated t (limma `voom`) | Raw counts | limma's recommendation for counts. Used as the starting test when DESeq2 cannot be fitted. Supports covariates. |
| DESeq2 | Negative binomial generalized linear model of the counts with shrunken dispersions, Wald test (a transcription of DESeq2 1.50.2; see *DESeq2* below) | Raw counts | The test a raw-count matrix starts with. Keeps power for genes with almost no counts in one group. Takes a few seconds. Supports covariates. No TREAT. |
| Welch t | Unequal-variance t-test per gene | Any input | No variance moderation; low power at small n; no covariates. Provided for comparison. |

**Which test is selected.** When a matrix is loaded, benchsiDE selects DESeq2 if the values are raw counts and the moderated t otherwise; without counts DESeq2 and voom cannot be computed and their buttons are not shown. If DESeq2 cannot be fitted to a count matrix (for example when every gene has a zero in some sample, so that size factors cannot be estimated), voom is used and the note under the plot gives the reason. The selection is made once per matrix: a test you choose stays selected when the data are analysed again (after changing the filter, the normalization or the groups), and a restored session keeps the test it was saved with. The methods text, every exported table and every figure caption name the test that was used. Because DESeq2 is fitted when the data are first analysed, opening the Differential Expression tab on a large matrix takes several seconds.

The limma tests and the Welch t report log₂ fold change, t, p and Benjamini–Hochberg FDR; DESeq2 reports log₂ fold change, the Wald statistic, p and its adjusted p (Benjamini–Hochberg after independent filtering). A gene is called significant when FDR is at or below the chosen level and |log₂FC| is at or above the chosen threshold.

## Testing a fold-change threshold (TREAT)

With **test the threshold (TREAT)** ticked, the moderated t and voom test whether |log₂FC| is greater than the value in the |log₂FC| box, rather than whether it differs from zero (McCarthy & Smyth, Bioinformatics 25:765–771, 2009; limma `treat()`). The p-value is P(T > (|b| − τ)/SE) + P(T > (|b| + τ)/SE) on the posterior degrees of freedom, and genes are called when the TREAT FDR is at or below the chosen level. The t, p and FDR shown in the table, the volcano plot, the CSV export (columns `t_treat`, `p_treat`, `FDR_treat`), the Venn diagram and the all-contrasts table are then TREAT values, and every caption says so. The limma authors recommend TREAT over the default rule, which keeps genes whose *estimated* |log₂FC| reaches the threshold and so admits genes whose true change may be smaller. TREAT is stricter: on the demo dataset (LP vs Basal, voom adjusted for lane, FDR 0.05, threshold 1) it calls 3,647 genes against 6,133 with the default rule. Gene-set tests that rank genes (GSEA, the barcode plot) and the cross-dataset analyses always use the ordinary moderated t; over-representation analysis of significant genes uses the genes called under the current rule.

## Covariates with voom

Covariates can be used with the moderated t and with voom. With voom, the design is `~ 0 + group + covariates`; voom estimates the precision weights from the fit of that design, and the B − A contrast is taken with limma's `contrasts.fit`. When precision weights are combined with a non-orthogonal design (any covariate not balanced across groups), `contrasts.fit` computes the standard error approximately, from each gene's weighted coefficient standard errors and the coefficient correlation of the unweighted design; its documentation states this. benchsiDE uses the same rule so that its results equal the standard limma workflow. The Welch t does not support covariates; with covariates selected it shows an unadjusted warning.

## Which samples enter the model

By default (*variance from: all groups*) every included sample of every group is fitted, with design `~ 0 + group` plus any covariates (for DESeq2, `~ group` plus covariates, where the dispersions are estimated from all groups), and the two chosen groups are compared by the contrast B − A; the residual variance and the empirical-Bayes prior therefore use all samples, as in limma's standard analysis. The option *these two groups only* fits the two groups alone. Welch's test always uses the two groups only. Samples with a missing covariate value are left out of a covariate-adjusted fit. Covariates named like identifiers (patient, subject, donor, pair, individual, id) are categorical by default; each covariate can be set to continuous or categorical.

## voom details

The implementation follows limma 3.66, including two details that affect results:

1. Genes with zero counts in all samples of the contrast are excluded from the trend fit.
2. The lowess span is chosen adaptively (`chooseLowessSpan`, the limma 3.66 default), not fixed at 0.5.

The fitted trend is shown in the **voom mean–variance trend** panel.

## Diagnostics

- **p-value histogram**: a uniform distribution with a spike near zero is expected. A U-shape or a spike near one suggests a model problem.
- **Q–Q plot**: observed against expected −log₁₀ p.
- **Stability curves**: the number of hits across FDR and fold-change thresholds, with the current thresholds marked. A result that depends on one exact threshold is fragile.

## Volcano and MA plots

Top genes can be labelled, ranked by p-value (conventional), by |log₂FC|, or by π score (|log₂FC| × −log₁₀ p). The ranking used is stated in figure captions.

## Results table and gene lists

The table of significant genes beside the volcano plot is sorted over all significant genes by clicking a column header (gene, log₂FC, |log₂FC|, p, FDR), and more rows can be shown. Genes selected on the volcano or MA plot by box or lasso are listed in a second sortable table; the selection can be exported, copied, drawn as a heatmap or compared in the Gene Explorer (up to 10 genes), and it is kept when the tab is left and reopened. The genes of a Venn region can in addition be tested for enrichment (see [Multiple contrasts](Multiple-Contrasts.md)).

## Two-factor designs

When the groups are combinations of two factors (for example `Strain × Day`), the **Two-factor design** card compares two levels of one factor at each level of the other (for example two strains at each day), with the model `~ 0 + group` fitted on all groups, and tests the interaction across those levels. The per-level comparisons equal the contrasts of the DE tab for the same groups. The table can be exported and the genes sent to the multi-gene comparison.

## Genes that switch on or off

A gene with almost no counts in one group and many in the other has a very large fold change, but under voom its near-zero observations receive low weight, and when the expressing group is variable the gene can miss the FDR threshold. When genes with |log₂FC| ≥ 4 and almost no counts in one group (mean count at most 5 against at least 20) are not called, the note under the plot counts and names them and suggests a comparison with DESeq2 or the moderated t. The same notice is a quality-control flag in [Autopilot](Autopilot.md).

## DESeq2

The **DESeq2** button runs the default DESeq2 analysis (Love, Huber & Anders, Genome Biol 15:550, 2014) in the browser. The code is a transcription of DESeq2 version 1.50.2 and is checked against it (see [Validation and self-test](Validation-and-Self-Test.md)).

| Step | As in DESeq2 |
|---|---|
| Input | The counts of the genes kept by the expression filter, rounded to integers as R's `round()` does. The samples are those of the fit (all groups, or the two groups; see *Which samples enter the model*). |
| Size factors | Median of ratios (`estimateSizeFactors`). |
| Dispersions | Gene-wise estimates, parametric trend, shrinkage to the trend, dispersion outliers kept at their own estimate (`estimateDispersions`). With 3 or fewer residual degrees of freedom the prior variance is found as DESeq2 finds it, from its simulated distributions, which are tabulated in the file. |
| Model and test | Negative binomial GLM `~ group` (+ covariates), Wald test of the B − A contrast (`nbinomWaldTest`, `results(contrast = …)`). The log₂ fold changes are maximum-likelihood estimates; no shrinkage (`lfcShrink`) is applied. |
| Outliers | Cook's distances. In a group of 7 or more samples an outlying count is replaced and the gene fitted again; in smaller groups the gene gets no p-value. |
| Multiple testing | Independent filtering on the mean normalized count, at α equal to the FDR threshold set in the tab, then Benjamini–Hochberg. |

**What you see.** A gene without an adjusted p in DESeq2 (below the filtering threshold, flagged by Cook's distance, or without a count in the fitted samples) is not called; it is shown with FDR 1 and written as `NA` in the CSV export. The note under the plot gives the size factors, the dispersion trend, the prior variance, the number of such genes and the number of genes with replaced counts. The first fit of a dataset takes a few seconds (about 2 s for the demo; longer for more genes and samples); other contrasts of the same fit are then immediate.

**Differences from running DESeq2 in R on the raw file.**

1. benchsiDE fits the genes kept by its expression filter, not every gene of the file. Size factors and the dispersion trend are therefore estimated from the kept genes. On the kept matrix the results equal DESeq2's.
2. If the parametric dispersion trend cannot be fitted, `DESeq()` switches to a local regression. benchsiDE uses DESeq2's `fitType = "mean"` instead and says so in the note, the methods text and the export; R gives the same result with `DESeq(dds, fitType = "mean")`.
3. For a few genes per dataset the standard fitting iteration fails and DESeq2 switches to a general optimizer. benchsiDE uses a different optimizer on the same likelihood. Where the estimate is well defined the two agree to about 10⁻⁴ in log₂FC; where a group or a covariate level has no count at all the estimate is not defined and the two stop at different values. The note gives the number of such genes.
4. Numeric covariates are centred and scaled before the fit, as DESeq2 advises. Covariate terms that cannot be estimated are dropped and named, where R stops with an error.
5. The first fitted group in the group order is the reference level. The contrast does not depend on this choice beyond numerical tolerance.
6. The threshold test (TREAT) belongs to limma and is not offered with DESeq2; the |log₂FC| box is then a cut-off on the estimate.

The two-factor card's interaction test, the Interaction card, FRY, CAMERA and sample-permutation GSEA use limma models whatever test is selected; preranked GSEA ranks by the Wald statistic when DESeq2 is selected.

**DESeq2 script (R)** still exports an R script that runs DESeq2 on the original files for the current contrast.

## References

Robinson MD and Oshlack A (2010) Genome Biol 11:R25. Smyth GK (2004) Stat Appl Genet Mol Biol 3:Article3. Law CW et al. (2014) Genome Biol 15:R29. Love MI, Huber W and Anders S (2014) Genome Biol 15:550. Ritchie ME et al. (2015) Nucleic Acids Res 43:e47. Benjamini Y and Hochberg Y (1995) J R Stat Soc B 57:289.

## Interaction contrasts

The **Interaction** card under the volcano plot tests whether a difference between two groups changes between two conditions: the difference of differences (B2 − A2) − (B1 − A1). Typical questions are whether a treatment response differs between genotypes (Aldara vs control in knockout mice compared with wild type) or between time points.

1. Combine the two factors into one grouping under **Review → group by** (for example *Treatment · Genotype*), so that each group is one combination of levels.
2. Choose the reference condition (A1 → B1, for example Control_WT → Aldara_WT) and the compared condition (A2 → B2, for example Control_KO → Aldara_KO).
3. Choose the test (moderated t or voom), whether the variance is estimated from all groups or from the four groups only, and any covariates (for example Day), then **Run**.

The model is ~ 0 + group (+ covariates); the interaction and the two simple effects are linear contrasts of the group coefficients. A positive interaction log₂FC means the B2 − A2 difference is larger than the B1 − A1 difference. The table gives both simple effects, so a gene that responds in one condition only can be recognized. Significant genes can be passed to the Enrichment tab, the CSV export contains every gene, and the methods paragraph describes the model.

An interaction is estimated with the variance of four group means rather than two, so it needs more samples than a simple comparison; the card warns when the smallest of the four groups has fewer than three samples.

**Agreement with limma.** On GSE143688 (74 samples, eight groups), the moderated-t interaction adjusted for day agrees with `lmFit`, `contrasts.fit` and `eBayes(trend = TRUE)` to 5 × 10⁻¹² in log₂FC and 4.5 × 10⁻¹¹ in t. The voom interaction adjusted for day agrees with `voom`, `lmFit`, `contrasts.fit` and `eBayes` to 5 × 10⁻¹² in log₂FC and t. With precision weights and a covariate, `contrasts.fit` uses limma's documented approximation for the standard error (see *Covariates with voom*), and benchsiDE follows it.
