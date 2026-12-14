# Third-party material embedded in benchsiDE

benchsiDE application code is released under the GNU General Public License, version 3 or (at your option) any later version (GPL-3.0-or-later; `LICENSE`). The application file embeds the third-party material listed below. The same notice is included in `index.html` itself (a comment at the top of the file, and the **licenses** panel in the application header), so it accompanies every copy of the file.

| Resource | Use in benchsiDE | License | Modification | Terms verified |
|---|---|---|---|---|
| Plotly.js 2.32.0 | Plotting. Loaded from the Plotly CDN by `index.html`; embedded in the offline build. | [MIT](https://github.com/plotly/plotly.js/blob/master/LICENSE) | Unmodified | Bundle header |
| PptxGenJS 4.0.1, with JSZip 3.10.1 and pako as bundled by it (`dist/pptxgen.bundle.js` of the npm package) | Writing PowerPoint files and zip archives in the browser (Autopilot). Embedded in `index.html` by `scripts/embed_pptxgen.py`, which checks the bundle against a pinned checksum. | [MIT](https://github.com/gitbrent/PptxGenJS/blob/master/LICENSE) (JSZip is dual licensed MIT or GPLv3 and is used under MIT; pako is MIT) | Unmodified | License files of the npm packages; the copyright and permission notices are reproduced with the code in `index.html` |
| MSigDB v2024.1: Hallmark, GO BP, GO CC, GO MF and Reactome collections (human and mouse) | Built-in gene-set libraries | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | Re-encoded; set membership unchanged. Rat and pig versions are derived from the human sets: each member replaced by all its rat orthologs (MGI vertebrate homology) or pig orthologs (Ensembl 116 Compara), human symbols renamed since MSigDB v2024.1 updated through NCBI Gene; sets left with no member removed (CC BY 4.0 permits adaptation with attribution) | <https://www.gsea-msigdb.org/gsea/license_terms_list.jsp> and <https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp> (2026-10-01): CC BY 4.0 for v6.0–v7.5.1 and v2022.1 and later. Sets with additional terms (KEGG MEDICUS, CC BY-SA 4.0; other KEGG, licensed to the Broad Institute; BioCarta) are not embedded; the embedded libraries were checked to contain no KEGG or BioCarta sets. |
| MGI (The Jackson Laboratory): MRK_ENSEMBL.rpt, MGI_EntrezGene.rpt, HOM_MouseHumanSequence.rpt, HOM_AllOrganism.rpt | Mouse identifier-to-symbol mapping, accession links, human–mouse–rat orthologs, homology families | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | Subset: selected columns; re-encoded | <https://www.informatics.jax.org/mgihome/other/copyright.shtml> (2026-09-24) |
| RGD (Medical College of Wisconsin): GENES_RAT | Rat identifier-to-symbol mapping, accession links | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | Subset: selected columns; re-encoded | <https://rgd.mcw.edu/wg/disclaimer/> (2026-09-24) |
| HGNC (HUGO Gene Nomenclature Committee at the University of Cambridge): complete set and gene groups | Human identifier-to-symbol mapping; curated discovery modules | [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) | Subset: selected columns; re-encoded | <https://www.genenames.org/about/license/> (2026-09-24) |
| NCBI Gene (National Center for Biotechnology Information): Sus_scrofa.gene_info | Pig identifier-to-symbol mapping | NCBI places no restrictions on the use or distribution of the data ([policies](https://www.ncbi.nlm.nih.gov/home/about/policies/)) | Subset: selected columns; re-encoded | <https://www.ncbi.nlm.nih.gov/home/about/policies/> (2026-11-16) |
| Ensembl 116 (EMBL-EBI): pig gene names and cross-references (Sscrofa11.1 and 12 breed assemblies), Compara orthologs of pig with human, mouse and rat | Pig identifier-to-symbol mapping, pig orthologs and homology families | No restrictions on access or use ([disclaimer](https://www.ensembl.org/info/about/legal/disclaimer.html)) | Subset: selected columns; re-encoded | <https://www.ensembl.org/info/about/legal/disclaimer.html> (2026-11-16) |
| GEO GSE63310 (demo dataset, `demo/`) | Demonstration and tests; not embedded in the application | Public GEO data | Unmodified counts assembled per the published workflow | Cite the original study |

## Attribution

Each resource is credited in the application: in the annotation and library labels, in the **licenses** panel, and in the auto-generated methods text, which includes the citation of every resource used in an analysis. HGNC does not require attribution; it is given as requested by HGNC.

## Warranty

The MGI, RGD, HGNC, NCBI Gene and Ensembl data are provided by their sources "as is", without warranty of any kind.

## Statistical methods

The statistical algorithms are independent JavaScript implementations validated against their reference implementations. No source code from the reference packages is included.

## Statistical routines derived from GPL and LGPL software

The statistical routines of benchsiDE were written in JavaScript by transcription from the source code of the reference packages below, and are compared with those packages in the validation. benchsiDE is therefore a derivative work of them and is distributed under a compatible license, GPL-3.0-or-later.

| Package | Used for | License |
|---|---|---|
| limma (Bioconductor) | Moderated t and F, limma-trend, voom, TREAT, FRY, CAMERA, removeBatchEffect | GPL (>= 2) |
| edgeR (Bioconductor) | filterByExpr, TMM normalization (calcNormFactors), log-CPM | GPL (>= 2) |
| metafor (CRAN) | Random-effects and fixed-effect meta-analysis | GPL (>= 2) |
| R (stats) | lowess, loess (the local fit DESeq2 uses for small designs) | GPL-2 or GPL-3 |
| DESeq2 1.50.2 (Bioconductor; Michael Love, Simon Anders, Wolfgang Huber and contributors) | The DESeq2 option: size factors, dispersion estimation, negative binomial GLM, Wald test, Cook's distances, outlier replacement, independent filtering. The distributions DESeq2 simulates for designs with 3 or fewer residual degrees of freedom were tabulated from R and are embedded. | LGPL (>= 3) |
