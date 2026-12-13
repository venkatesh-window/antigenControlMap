# Phase 3: Differential Expression Report

- **Generated UTC:** 2026-12-13T12:10:38Z
- **Statistical Method:** Replicate-aware Welch t-test with Hedges' g effect size, 95% confidence interval, and Benjamini-Hochberg FDR adjustment (`n >= 2` per group). For `n = 1` vs `n = 1` cohorts (`GSE255306`), descriptive `log2_fc` is reported with `p_value=NaN`.

## Differential Expression Contrasts Summary

| contrast_id | dataset_accession | group_a | group_b | n_a | n_b | genes_tested | nominal_p_lt_0_05 | fdr_lt_0_05 | cd19_log2_fc | cd19_adj_p_value | statistical_method | csv_path |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GSE153670_cd19_low_vs_high | GSE153670 | CD19_low | CD19_high | 7 | 7 | 19238 | 2873 | 0 | -2.818 | 0.2348 | Welch t-test + BH FDR (CD19_low n=7 vs CD19_high n=7) | C:\Users\gsven\antigenControlMap\reports\phase3\de_tables\GSE153670_cd19_low_vs_high.csv |
| GSE153670_nr_vs_cr | GSE153670 | NR | CR | 8 | 19 | 19238 | 2538 | 0 | 0.9585 | 0.2526 | Welch t-test + BH FDR (NR n=8 vs CR n=19) | C:\Users\gsven\antigenControlMap\reports\phase3\de_tables\GSE153670_nr_vs_cr.csv |
| GSE191007_sgNUDT21_vs_sgROSA | GSE191007 | sgNUDT21 | sgROSA | 17 | 18 | 46918 | 1764 | 75 | 0.2396 | 1 | Welch t-test + BH FDR (sgNUDT21 n=17 vs sgROSA n=18) | C:\Users\gsven\antigenControlMap\reports\phase3\de_tables\GSE191007_sgNUDT21_vs_sgROSA.csv |
| GSE191007_sgZNF143_vs_sgROSA | GSE191007 | sgZNF143 | sgROSA | 6 | 18 | 46918 | 12465 | 9920 | -0.8189 | 0.3966 | Welch t-test + BH FDR (sgZNF143 n=6 vs sgROSA n=18) | C:\Users\gsven\antigenControlMap\reports\phase3\de_tables\GSE191007_sgZNF143_vs_sgROSA.csv |
| GSE191007_BCPALL_sgNUDT21_vs_sgROSA | GSE191007 | BCPALL_sgNUDT21 | BCPALL_sgROSA | 11 | 12 | 46918 | 2528 | 136 | 0.6256 | 0.5958 | Welch t-test + BH FDR (BCPALL_sgNUDT21 n=11 vs BCPALL_sgROSA n=12) | C:\Users\gsven\antigenControlMap\reports\phase3\de_tables\GSE191007_BCPALL_sgNUDT21_vs_sgROSA.csv |
| GSE191007_BCPALL_sgZNF143_vs_sgROSA | GSE191007 | BCPALL_sgZNF143 | BCPALL_sgROSA | 6 | 12 | 46918 | 10956 | 8625 | -1.483 | 0.13 | Welch t-test + BH FDR (BCPALL_sgZNF143 n=6 vs BCPALL_sgROSA n=12) | C:\Users\gsven\antigenControlMap\reports\phase3\de_tables\GSE191007_BCPALL_sgZNF143_vs_sgROSA.csv |
| GSE153697_pseudobulk_cd19neg_vs_cd19pos | GSE153697 | CD19neg_hash | CD19pos_hash | 2 | 2 | 17516 | 160 | 0 | -2.146 | 0.9991 | Welch t-test + BH FDR (CD19neg_hash n=2 vs CD19pos_hash n=2) | C:\Users\gsven\antigenControlMap\reports\phase3\de_tables\GSE153697_pseudobulk_cd19neg_vs_cd19pos.csv |
| GSE255306_resistant_vs_parental_REH | GSE255306 | REH_Resistant | REH_Parental | 1 | 1 | 61408 | 0 | 0 | -1.475 |  | Descriptive log2FC only (REH_Resistant n=1 vs REH_Parental n=1); p-values omitted because n<2 replicates in at least one group. | C:\Users\gsven\antigenControlMap\reports\phase3\de_tables\GSE255306_resistant_vs_parental_REH.csv |
| DEPMAP_lymphoid_cd19_low_vs_high | DEPMAP_24Q4_PUBLIC | Lymphoid_CD19_low | Lymphoid_CD19_high | 48 | 47 | 19193 | 7164 | 5008 | -7.022 | 3.363e-49 | Welch t-test + BH FDR (Lymphoid_CD19_low n=48 vs Lymphoid_CD19_high n=47) | C:\Users\gsven\antigenControlMap\reports\phase3\de_tables\DEPMAP_lymphoid_cd19_low_vs_high.csv |

## Limitations
- Single-cell cohorts are aggregated at donor/hash pseudobulk level (`GSE153697`) to avoid cell-level pseudoreplication.
- Complete per-gene CSV tables reside under `reports/phase3/de_tables/`.
