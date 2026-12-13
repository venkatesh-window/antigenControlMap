# Phase 3: CD19 Expression Analysis Report

- **Generated UTC:** 2026-12-13T12:10:38Z
- **Method:** Assay-stratified descriptive statistics (`log2(CPM+1)` bulk RNA-seq, donor/hash pseudobulk `log2(CPM+1)`, and DepMap `log2(TPM+1)` analyzed strictly on separate scales).

## CD19 Distribution Summary by Dataset

| dataset_accession | measurement_unit | n_samples_total | n_cd19_measured | n_cd19_missing | mean | median | std | iqr | min | max |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DEPMAP_24Q4_PUBLIC | log2(TPM+1) CCLE/DepMap bulk RNA-seq | 1673 | 1673 | 0 | 0.6167 | 0.05658 | 1.556 | 0.3103 | 0 | 8.56 |
| GSE153670 | log2(CPM+1) bulk RNA-seq | 27 | 27 | 0 | 7.897 | 8.335 | 1.257 | 0.8184 | 4.352 | 9.351 |
| GSE153697 | log2(CPM+1) scRNA pseudobulk | 4 | 4 | 0 | 6.121 | 6.446 | 1.588 | 1.349 | 3.926 | 7.664 |
| GSE191007 | log2(CPM+1) bulk RNA-seq | 41 | 41 | 0 | 6.12 | 6.711 | 1.794 | 1.818 | 1.7 | 8.248 |
| GSE255306 | log2(CPM+1) bulk RNA-seq | 2 | 2 | 0 | 4.442 | 4.442 | 1.043 | 0.7376 | 3.704 | 5.18 |
| GSE283984 | log2(CPM+1) CITE-seq RNA pseudobulk | 4 | 4 | 0 | 7.074 | 7.393 | 0.7198 | 0.5072 | 6.002 | 7.506 |
| GSE309375 | log2(CPM+1) scRNA pseudobulk | 7 | 7 | 0 | 3.15 | 3.747 | 1.939 | 2.364 | 0 | 5.696 |

## Within-Dataset Biological Group Comparisons

| dataset_accession | comparison | measurement_unit | evidence_type | n_group_a | n_group_b | mean_group_a | mean_group_b | log2_fc_a_vs_b | hedges_g | ci95_low | ci95_high | welch_p_value | mannwhitney_p_value | statistical_note |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GSE153670 | CR vs NR (pre-CART19 B-ALL bone marrow) | log2(CPM+1) bulk RNA-seq | Observational clinical cohort association | 19 | 8 | 7.613 | 8.571 | -0.9585 | -0.7752 | -1.716 | -0.2013 | 0.01519 | 0.07489 | Replicate-aware Welch t-test and Mann-Whitney U. |
| GSE191007 | sgNUDT21 vs sgROSA (All B-cell lines) | log2(CPM+1) bulk RNA-seq | Experimental CRISPR perturbation RNA | 17 | 18 | 6.38 | 6.14 | 0.2396 | 0.1266 | -1.038 | 1.518 | 0.7051 | 0.3469 | Replicate-aware Welch t-test and Mann-Whitney U. |
| GSE191007 | sgZNF143 vs sgROSA (All B-cell lines) | log2(CPM+1) bulk RNA-seq | Experimental CRISPR perturbation RNA | 6 | 18 | 5.321 | 6.14 | -0.8189 | -0.4693 | -2.44 | 0.8021 | 0.287 | 0.2241 | Replicate-aware Welch t-test and Mann-Whitney U. |
| GSE191007 | sgNUDT21 vs sgROSA (BCP-ALL lines only) | log2(CPM+1) bulk RNA-seq | Experimental CRISPR perturbation RNA | 11 | 12 | 7.43 | 6.805 | 0.6256 | 0.7685 | -0.04726 | 1.299 | 0.06652 | 0.09055 | Replicate-aware Welch t-test and Mann-Whitney U. |
| GSE191007 | sgZNF143 vs sgROSA (BCP-ALL lines only) | log2(CPM+1) bulk RNA-seq | Experimental CRISPR perturbation RNA | 6 | 12 | 5.321 | 6.805 | -1.483 | -1.244 | -3.04 | 0.07304 | 0.05892 | 0.04148 | Replicate-aware Welch t-test and Mann-Whitney U. |
| GSE153697 | CD19neg vs CD19pos hash pseudobulk (1 patient, T1 & T2) | log2(CPM+1) scRNA pseudobulk | Experimental FACS/hash-sorted scRNA pseudobulk | 2 | 2 | 5.048 | 7.193 | -2.146 | -1.008 | -10.8 | 6.508 | 0.277 | 0.3333 | Replicate-aware Welch t-test and Mann-Whitney U. |
| GSE255306 | Resistant REH vs Parental REH | log2(CPM+1) bulk RNA-seq | Experimental adaptive resistance RNA (n=1 vs 1) | 1 | 1 | 3.704 | 5.18 | -1.475 |  |  |  |  |  | Insufficient biological replicates (n<2 in at least one group); descriptive difference only. |
| DEPMAP_24Q4_PUBLIC | B-ALL / B-lymphoma cell lines vs Non-lymphoid cell lines | log2(TPM+1) bulk RNA-seq | Observational cancer cell-line reference | 136 | 1487 | 4.487 | 0.258 | 4.229 | 4.168 | 3.749 | 4.71 | 1.951e-36 | 6.291e-50 | Replicate-aware Welch t-test and Mann-Whitney U. |

## Key Limitations
- RNA expression units across bulk RNA-seq, scRNA pseudobulk, and TPM cannot be directly pooled.
- mRNA levels do not measure cell-surface CD19 CAR-T epitope density.
