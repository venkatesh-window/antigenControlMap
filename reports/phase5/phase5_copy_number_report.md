# Phase 5 DepMap 24Q4 Copy-Number & Genetic Alteration Report

- **Generated UTC:** 2026-12-13T16:21:12Z
- **Source File Used:** `OmicsAbsoluteCNGene.csv` (227.75 MB Figshare release `10.25452/figshare.plus.27993248.v1`; chunked streaming reader extracted `19/20` targets without loading the 1.33 GB `OmicsCNGene.csv` matrix).
- **Missing from Absolute CN Matrix:** `BTK`.
- **Cohort Counts:** Lymphoid lines matched = `220`; B-ALL subset = `33`.
- **Causal Caveat:** Copy-number vs expression correlation alone does NOT establish genetic causality for antigen loss; focal deletions are flagged alongside damaging mutations.

## Gene-Level Copy Number vs RNA & Mutation Summary

| Gene | Antigen | N Lymphoid (B-ALL) | Lymph Median CN | Deep Del (<0.5) | Het Loss (<1.5) | Lymph Mut | CN vs RNA rho | Mean RNA (Loss vs Intact) | Interpretation |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | --- |
| `CD19` | True | 220 (33) | 2.00 | 0.0 | 0.0 | 1.0 | -0.334 | NA | Intact diploid/gained copy number across lymphoid models; supports non-deletion transcriptional/post-translational regulation |
| `CD22` | True | 220 (33) | 2.00 | 0.0 | 1.0 | 0.0 | -0.329 | 2.37 vs 4.49 | Heterozygous loss (CN<1.5) in 1 lymphoid (0 B-ALL) lines; diploid CD19 transcriptional targeting still feasible in CN>=2 models |
| `CD79A` | True | 220 (33) | 2.00 | 0.0 | 1.0 | 0.0 | -0.244 | 5.85 vs 5.89 | Heterozygous loss (CN<1.5) in 1 lymphoid (0 B-ALL) lines; diploid CD19 transcriptional targeting still feasible in CN>=2 models |
| `CD72` | True | 220 (33) | 2.00 | 0.0 | 2.0 | 0.0 | -0.290 | 3.21 vs 3.50 | Heterozygous loss (CN<1.5) in 2 lymphoid (1 B-ALL) lines; diploid CD19 transcriptional targeting still feasible in CN>=2 models |
| `MS4A1` | True | 220 (33) | 2.00 | 0.0 | 0.0 | 1.0 | -0.232 | NA | Intact diploid/gained copy number across lymphoid models; supports non-deletion transcriptional/post-translational regulation |
| `CD276` | True | 220 (33) | 2.00 | 0.0 | 4.0 | 0.0 | +0.249 | 0.45 vs 0.89 | Heterozygous loss (CN<1.5) in 4 lymphoid (0 B-ALL) lines; diploid CD19 transcriptional targeting still feasible in CN>=2 models |
| `PAX5` | False | 220 (33) | 2.00 | 2.0 | 6.0 | 0.0 | -0.244 | 5.18 vs 3.60 | Focal/deep deletion observed in 2 lymphoid lines; CNV loss reduces reversibility in deleted clones |
| `EBF1` | False | 220 (33) | 2.00 | 1.0 | 3.0 | 3.0 | -0.318 | 4.06 vs 2.75 | Focal/deep deletion observed in 1 lymphoid lines; CNV loss reduces reversibility in deleted clones |
| `ZNF143` | False | 220 (33) | 2.00 | 0.0 | 3.0 | 0.0 | +0.072 | 3.04 vs 3.72 | Heterozygous loss (CN<1.5) in 3 lymphoid (0 B-ALL) lines; diploid CD19 transcriptional targeting still feasible in CN>=2 models |
| `NUDT21` | False | 220 (33) | 2.00 | 0.0 | 10.0 | 0.0 | +0.155 | 5.54 vs 6.36 | Heterozygous loss (CN<1.5) in 10 lymphoid (0 B-ALL) lines; diploid CD19 transcriptional targeting still feasible in CN>=2 models |
| `SRSF3` | False | 220 (33) | 2.00 | 0.0 | 5.0 | 0.0 | -0.099 | 8.97 vs 8.30 | Heterozygous loss (CN<1.5) in 5 lymphoid (0 B-ALL) lines; diploid CD19 transcriptional targeting still feasible in CN>=2 models |
| `SPPL3` | False | 220 (33) | 2.00 | 0.0 | 3.0 | 0.0 | +0.211 | 2.61 vs 3.79 | Heterozygous loss (CN<1.5) in 3 lymphoid (0 B-ALL) lines; diploid CD19 transcriptional targeting still feasible in CN>=2 models |
| `CD81` | False | 220 (33) | 2.00 | 0.0 | 3.0 | nan | -0.187 | 7.66 vs 7.38 | Heterozygous loss (CN<1.5) in 3 lymphoid (0 B-ALL) lines; diploid CD19 transcriptional targeting still feasible in CN>=2 models |
| `BTK` | False | 0 (0) | NA | nan | nan | 0.0 | NA | NA | MISSING_IN_OMICS_ABSOLUTE_CN_GENE (likely chrX / sex-chromosome ploidy omission; do NOT infer absence) |
| `SYK` | False | 220 (33) | 2.00 | 0.0 | 4.0 | 0.0 | -0.279 | 2.54 vs 3.79 | Heterozygous loss (CN<1.5) in 4 lymphoid (2 B-ALL) lines; diploid CD19 transcriptional targeting still feasible in CN>=2 models |
| `EZH2` | False | 220 (33) | 2.00 | 0.0 | 5.0 | 1.0 | +0.149 | 5.33 vs 5.90 | Heterozygous loss (CN<1.5) in 5 lymphoid (0 B-ALL) lines; diploid CD19 transcriptional targeting still feasible in CN>=2 models |
| `RHOA` | False | 220 (33) | 2.00 | 0.0 | 12.0 | 0.0 | +0.031 | 7.70 vs 8.62 | Heterozygous loss (CN<1.5) in 12 lymphoid (3 B-ALL) lines; diploid CD19 transcriptional targeting still feasible in CN>=2 models |
| `CUL1` | False | 220 (33) | 2.00 | 0.0 | 6.0 | 1.0 | +0.374 | 5.01 vs 5.50 | Heterozygous loss (CN<1.5) in 6 lymphoid (1 B-ALL) lines; diploid CD19 transcriptional targeting still feasible in CN>=2 models |
| `TCF3` | False | 220 (33) | 2.00 | 0.0 | 6.0 | 4.0 | -0.153 | 8.44 vs 7.52 | Heterozygous loss (CN<1.5) in 6 lymphoid (4 B-ALL) lines; diploid CD19 transcriptional targeting still feasible in CN>=2 models |
| `IKZF1` | False | 220 (33) | 2.00 | 1.0 | 7.0 | 4.0 | +0.015 | 4.71 vs 5.60 | Focal/deep deletion observed in 1 lymphoid lines; CNV loss reduces reversibility in deleted clones |
