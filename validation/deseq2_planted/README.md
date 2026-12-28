# Planted effects on real null splits: moderated t, voom and DESeq2

Run on 16 December 2026 with a 1.0.0 working build (`dist/benchside-offline.html`) in headless Chromium. The count matrices are the NCBI-generated GEO count files of GSE54456, GSE121212 and GSE186063; they are not distributed here. The pools of healthy or non-lesional skin are those of the calibration study (`validation/deseq2_null/pools.json`).

## Design

The design is the gene-level simulation of `validation/freeze/CALIBRATION_FREEZE.md`, with DESeq2 added. For each of four pools and each group size n = 3, 5 and 10, 30 replicates were drawn (360 in all). In a replicate, 2n samples of one pool are split at random into two groups, so that no gene differs by design. Of the genes that pass filterByExpr on the split, 10% receive a log₂ effect drawn from N(0, 0.8²); the counts of the group in which the gene is lower are thinned binomially with probability 2^−|effect| (the two-group case of `seqgendiff::thin_diff`, Gerard 2020). The thinned matrix is loaded into the application with its defaults (filterByExpr, TMM) and fitted by the moderated t (limma-trend), voom and DESeq2. A gene is called at adjusted p ≤ 0.05 without a fold-change threshold; for DESeq2 the adjusted p is the one after independent filtering.

The thinning was done with numpy and not with seqgendiff, so the replicates are not those of the frozen study. The splits of GSE54456_normal are the same as in the frozen study, and the moderated t and voom gave similar summaries on them (section 3).

A called gene without a planted effect counts as a false call. The groups of a split are real samples of one condition, so such a gene can also reflect a real difference between the particular samples drawn; this applies equally to the three tests, which were run on the same matrices.

## 1. Results by group size (four pools, 120 replicates per row)

| n per group | Test | Mean FDP (SE) | Replicates with FDP > 0.10, of 120 | Pooled false calls / calls | Mean power | Mean power, planted \|effect\| ≥ 1 | Sign errors / true calls |
|---|---|---|---|---|---|---|---|
| 3 | Moderated t | 0.062 (0.011) | 17 | 1,537 / 21,568 (0.071) | 0.090 | 0.323 | 34 / 20,031 |
| 3 | voom | 0.058 (0.012) | 15 | 1,234 / 19,957 (0.062) | 0.084 | 0.303 | 32 / 18,723 |
| 3 | DESeq2 | 0.164 (0.011) | 78 | 12,481 / 60,663 (0.206) | 0.215 | 0.626 | 171 / 48,182 |
| 5 | Moderated t | 0.050 (0.008) | 13 | 6,184 / 64,068 (0.097) | 0.262 | 0.711 | 54 / 57,884 |
| 5 | voom | 0.048 (0.008) | 13 | 5,831 / 63,032 (0.093) | 0.258 | 0.702 | 51 / 57,201 |
| 5 | DESeq2 | 0.142 (0.013) | 57 | 19,656 / 97,134 (0.202) | 0.350 | 0.813 | 171 / 77,478 |
| 10 | Moderated t | 0.045 (0.008) | 11 | 7,338 / 107,575 (0.068) | 0.456 | 0.912 | 38 / 100,237 |
| 10 | voom | 0.046 (0.008) | 12 | 7,390 / 107,652 (0.069) | 0.456 | 0.910 | 35 / 100,262 |
| 10 | DESeq2 | 0.087 (0.010) | 31 | 15,206 / 124,708 (0.122) | 0.498 | 0.938 | 74 / 109,502 |

FDP: false calls / calls in a replicate (0 when nothing is called). Power: called genes with a planted effect / tested genes with a planted effect (a mean of 1,853 per replicate).

The mean FDP of DESeq2 was 0.164, 0.142 and 0.087 at 3, 5 and 10 samples per group, against 0.062, 0.050 and 0.045 for the moderated t at a nominal 0.05. DESeq2 detected more of the planted effects: mean power 0.215, 0.350 and 0.498, against 0.090, 0.262 and 0.456. The FDP of DESeq2 was higher than that of the moderated t in 352 of 360 replicates and its power was higher in 360 of 360. voom and the moderated t gave similar values throughout.

## 2. Results by pool

| Pool | n | Mean FDP: moderated t / voom / DESeq2 | Median false calls per replicate: moderated t / voom / DESeq2 | Mean power: moderated t / voom / DESeq2 |
|---|---|---|---|---|
| GSE121212_CTRL | 3 | 0.056 / 0.049 / 0.145 | 6 / 4 / 43.5 | 0.140 / 0.131 / 0.248 |
| GSE121212_CTRL | 5 | 0.060 / 0.054 / 0.158 | 12 / 12.5 / 84 | 0.304 / 0.299 / 0.381 |
| GSE121212_CTRL | 10 | 0.023 / 0.023 / 0.054 | 13 / 13.5 / 37 | 0.486 / 0.486 / 0.523 |
| GSE121212_PSOnl | 3 | 0.042 / 0.038 / 0.156 | 8 / 7 / 83 | 0.133 / 0.127 / 0.256 |
| GSE121212_PSOnl | 5 | 0.049 / 0.049 / 0.142 | 16 / 17.5 / 85.5 | 0.307 / 0.305 / 0.390 |
| GSE121212_PSOnl | 10 | 0.053 / 0.057 / 0.103 | 24.5 / 25.5 / 72.5 | 0.496 / 0.496 / 0.533 |
| GSE186063_nonles | 3 | 0.075 / 0.076 / 0.154 | 0 / 0 / 30 | 0.019 / 0.016 / 0.146 |
| GSE186063_nonles | 5 | 0.043 / 0.041 / 0.125 | 6.5 / 4.5 / 34 | 0.193 / 0.191 / 0.292 |
| GSE186063_nonles | 10 | 0.055 / 0.055 / 0.103 | 7.5 / 7.5 / 25 | 0.400 / 0.401 / 0.449 |
| GSE54456_normal | 3 | 0.076 / 0.068 / 0.203 | 4 / 3 / 89.5 | 0.067 / 0.061 / 0.209 |
| GSE54456_normal | 5 | 0.049 / 0.048 / 0.145 | 8 / 7.5 / 61 | 0.242 / 0.239 / 0.336 |
| GSE54456_normal | 10 | 0.048 / 0.048 / 0.089 | 10.5 / 10.5 / 40 | 0.440 / 0.440 / 0.486 |

The mean FDP of DESeq2 was above that of the moderated t in 12 of 12 cells. Full table: `sim_summary.csv`; per replicate: `sim_replicates.csv`.

## 3. Moderated t and voom here and in the frozen study (GSE54456_normal)

| n | Test | Mean FDP here / frozen study | Mean power here / frozen study | Mean genes called here / frozen study |
|---|---|---|---|---|
| 3 | Moderated t | 0.076 / 0.079 | 0.067 / 0.070 | 142 / 149 |
| 3 | voom | 0.068 / 0.070 | 0.061 / 0.065 | 127 / 136 |
| 5 | Moderated t | 0.049 / 0.048 | 0.242 / 0.243 | 561 / 564 |
| 5 | voom | 0.048 / 0.047 | 0.239 / 0.242 | 553 / 557 |
| 10 | Moderated t | 0.048 / 0.049 | 0.440 / 0.439 | 929 / 930 |
| 10 | voom | 0.048 / 0.048 | 0.440 / 0.439 | 925 / 927 |

## Files

| File | Content |
|---|---|
| `sim.py` | draws the splits, plants the effects and runs the three tests in the application; `python3 sim.py <part> <parts> [replicates] [counts dir] [application html]` |
| `analyse.py` | summary tables from the results of `sim.py` |
| `sim_by_n.csv`, `sim_summary.csv`, `sim_replicates.csv`, `sim_vs_frozen.csv` | the tables above and the per-replicate values |

## Reference

Gerard D. Data-based RNA-seq simulations by binomial thinning. BMC Bioinformatics 21:206, 2020.
