# FAQ

**Is my data uploaded?**
No. All computation happens in the browser. See [Privacy and architecture](Privacy-and-Architecture.md).

**Are the results the same as R?**
For the implemented methods, yes, to the precision stated in [VALIDATION.md](../VALIDATION.md). The self-test lets you confirm this in your own browser.

**Is DESeq2 included?**
Yes, as an option of the Differential Expression tab for raw counts. It is a transcription of DESeq2 1.50.2 (default Wald analysis) and is compared with DESeq2 in R in the self-test and in the external validation: the genes called are identical on the public demo data in six designs. The differences from running R on the raw file are listed under [Differential expression](Differential-Expression.md#deseq2). A DESeq2 script for R can still be exported.

**Which test should I use for counts?**
Every dataset starts with the moderated t (limma-trend). voom, limma's recommendation for counts, and DESeq2 are one click away; on the demo data the three call nearly the same number of genes (6,068, 6,082 and 6,042). DESeq2's count model keeps power for genes that switch on or off between groups, which voom can miss when the expressing group is variable. On public skin data DESeq2 found more planted effects than the limma tests and made more false calls, on null splits and with planted effects (Differential expression, "DESeq2 on null data"). Decide on the test before looking at which genes it calls, and report the one you used. Autopilot's "Does it hold up?" figure shows how many calls the tests share.

**Should I use voom or the moderated t?**
For raw counts, voom. The moderated t on log₂-CPM is appropriate for normalized input and gives similar results when library sizes are similar. Both accept covariates.

**Why do ORA, GSEA and FRY give different results?**
They test different hypotheses. See [Gene-set testing](Gene-Set-Testing.md).

**Can I analyze a paired design?**
Yes. Add the subject identifier to the design file and select it as a covariate.

**Can I compare data from different species?**
Yes, for human, mouse, rat and pig, in any combination. See [Cross-dataset comparison](Cross-Dataset-Comparison.md) and [Orthologs and homology families](Orthologs-and-Homology-Families.md).

**Are there gene sets for rat and pig?**
Yes, as the human MSigDB sets transferred through orthologs. They are not curated for those species and are marked as orthology-mapped wherever they are used. See [Gene-set testing](Gene-Set-Testing.md).

**My sample names contain the line, passage and treatment. Do I need a design file?**
No. The **Sample-name syntax** panel on the review step reads the groups from the parts of the names that you choose. See [Input formats](Input-Formats.md).

**How do I get a figure at the size of a journal column?**
Choose a print size under **Figure settings → Export size**. See [Figures and exports](Figures-and-Exports.md).

**Does it work offline?**
The offline build (`benchside-offline.html`) needs no network connection.

**How do I cite it?**
See [Citing](Citing.md).
