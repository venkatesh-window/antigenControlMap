# Phase 5 B-ALL-Specific Independent Validation Report

- **Generated UTC:** 2026-12-13T16:21:19Z
- **Cohort Independence & Anti-Leakage:** All 4 processed GEO cohorts (`GSE225754`, `GSE78234`, `GSE34880`, `GSE304223`) are independent of Phase 2/3 cohorts AND absent from `google/cellgemma-e4b`'s 13 fine-tuning decoders.
- **CellGemma vs. B-ALL Comparison:** CellGemma Panobinostat inference was NOT executed (`executed` rows absent); cross-context concordance deferred until cloud GPU execution.
- **Surface Protein Caveat:** All 4 B-ALL GEO matrices measure **RNA only**; CD19 surface epitope flow cytometry from paired studies is not contained in the GEO matrices.

## 1. Newly Discovered & Verified Phase 5 B-ALL Cohorts

| Accession | N | Context | Treatment / Perturbation | Size (MB) | Surface Protein in Matrix | Status |
| --- | ---: | --- | --- | ---: | --- | --- |
| `GSE225754` | 12 | Human B-ALL cell lines (NALM6, REH, SUP-B15) | Scramble shRNA (WT) vs IKZF1 knockdown (shIKZF1, 72h) | 1.6 | False | Acquire & Process |
| `GSE78234` | 32 | B-ALL (SEM, KOPN8, REH: n=24) + T-ALL comparator (Jurkat: n=8) | Control vs Panobinostat (LBH589, 5 nM, 24h; 4 biological replicates/line) | 9.34 | False | Acquire & Process |
| `GSE34880` | 14 | Primary pre-B ALL marrow blasts (6 patients) + REH, RS4;11 (B-ALL) + MV4;11 (AML excluded from B-ALL contrast) | Baseline vs Vorinostat (0.5-2.5 uM, 24h) | 4.33 | False | Acquire & Process |
| `GSE304223` | 6 | Human NALM-6 B-ALL cell line (n=3 DMSO vs n=3 1 uM Albendazole) | DMSO vehicle (24h) vs 1 uM Albendazole (24h) | 6.4 | False | Acquire & Process |
| `GSE229617` | 5 | Human ETV6-RUNX1+ REH B-ALL cell line (5 drug conditions) | Glucocorticoid-resistant REH drug testing | 722.0 | False | Skipped_SizeLimit (>550 MB) |

## 2. Experimental B-ALL Perturbation Effects on CD19 & Secondary Antigens (RNA)

| Cohort | Contrast | Antigen | Mean A vs B | log2FC (A vs B) | Welch p | BH FDR | Experimental Note |
| --- | --- | --- | --- | ---: | ---: | ---: | --- |
| `GSE225754` | `shIKZF1_KD_vs_WT_ALL_BALL_LINES` | `CD19` | 10.62 vs 10.88 | -0.259 | 0.7423 | 0.8414 | All 3 B-ALL lines pooled (n=6 KD vs n=6 WT); paired PMID 40268897 shows IKZF1 loss alters surface CD19. |
| `GSE225754` | `shIKZF1_KD_vs_WT_ALL_BALL_LINES` | `CD22` | 11.52 vs 12.21 | -0.683 | 0.0611 | 0.3868 | All 3 B-ALL lines pooled (n=6 KD vs n=6 WT); paired PMID 40268897 shows IKZF1 loss alters surface CD19. |
| `GSE225754` | `shIKZF1_KD_vs_WT_ALL_BALL_LINES` | `MS4A1` | 9.10 vs 9.69 | -0.592 | 0.6319 | 0.8414 | All 3 B-ALL lines pooled (n=6 KD vs n=6 WT); paired PMID 40268897 shows IKZF1 loss alters surface CD19. |
| `GSE225754` | `shIKZF1_KD_vs_WT_ALL_BALL_LINES` | `CD79A` | 11.01 vs 11.37 | -0.369 | 0.2549 | 0.6917 | All 3 B-ALL lines pooled (n=6 KD vs n=6 WT); paired PMID 40268897 shows IKZF1 loss alters surface CD19. |
| `GSE225754` | `shIKZF1_KD_vs_WT_ALL_BALL_LINES` | `CD72` | 9.74 vs 10.05 | -0.310 | 0.5420 | 0.8414 | All 3 B-ALL lines pooled (n=6 KD vs n=6 WT); paired PMID 40268897 shows IKZF1 loss alters surface CD19. |
| `GSE225754` | `shIKZF1_KD_vs_WT_NALM6` | `CD19` | 11.59 vs 11.82 | -0.231 | 0.3709 | 0.4978 | Line-specific contrast (n=2 vs n=2 replicates). |
| `GSE225754` | `shIKZF1_KD_vs_WT_NALM6` | `CD22` | 11.16 vs 12.01 | -0.848 | 0.0484 | 0.2996 | Line-specific contrast (n=2 vs n=2 replicates). |
| `GSE225754` | `shIKZF1_KD_vs_WT_NALM6` | `MS4A1` | 8.54 vs 9.86 | -1.326 | 0.1391 | 0.2996 | Line-specific contrast (n=2 vs n=2 replicates). |
| `GSE225754` | `shIKZF1_KD_vs_WT_NALM6` | `CD79A` | 10.50 vs 11.13 | -0.634 | 0.1405 | 0.2996 | Line-specific contrast (n=2 vs n=2 replicates). |
| `GSE225754` | `shIKZF1_KD_vs_WT_NALM6` | `CD72` | 10.30 vs 10.61 | -0.311 | 0.1335 | 0.2996 | Line-specific contrast (n=2 vs n=2 replicates). |
| `GSE225754` | `shIKZF1_KD_vs_WT_REH` | `CD19` | 8.73 vs 9.40 | -0.669 | 0.0797 | 0.1515 | Line-specific contrast (n=2 vs n=2 replicates). |
| `GSE225754` | `shIKZF1_KD_vs_WT_REH` | `CD22` | 11.90 vs 13.04 | -1.145 | 0.0222 | 0.1249 | Line-specific contrast (n=2 vs n=2 replicates). |
| `GSE225754` | `shIKZF1_KD_vs_WT_REH` | `MS4A1` | 6.97 vs 7.47 | -0.505 | 0.1298 | 0.2056 | Line-specific contrast (n=2 vs n=2 replicates). |
| `GSE225754` | `shIKZF1_KD_vs_WT_REH` | `CD79A` | 11.52 vs 12.09 | -0.572 | 0.0592 | 0.1249 | Line-specific contrast (n=2 vs n=2 replicates). |
| `GSE225754` | `shIKZF1_KD_vs_WT_REH` | `CD72` | 8.43 vs 9.28 | -0.846 | 0.0541 | 0.1249 | Line-specific contrast (n=2 vs n=2 replicates). |
| `GSE225754` | `shIKZF1_KD_vs_WT_SUP-B15` | `CD19` | 11.54 vs 11.41 | +0.125 | 0.2593 | 0.5474 | Line-specific contrast (n=2 vs n=2 replicates). |
| `GSE225754` | `shIKZF1_KD_vs_WT_SUP-B15` | `CD22` | 11.52 vs 11.57 | -0.055 | 0.4433 | 0.6016 | Line-specific contrast (n=2 vs n=2 replicates). |
| `GSE225754` | `shIKZF1_KD_vs_WT_SUP-B15` | `MS4A1` | 11.80 vs 11.74 | +0.056 | 0.6105 | 0.7249 | Line-specific contrast (n=2 vs n=2 replicates). |
| `GSE225754` | `shIKZF1_KD_vs_WT_SUP-B15` | `CD79A` | 11.00 vs 10.90 | +0.099 | 0.2495 | 0.5474 | Line-specific contrast (n=2 vs n=2 replicates). |
| `GSE225754` | `shIKZF1_KD_vs_WT_SUP-B15` | `CD72` | 10.48 vs 10.25 | +0.226 | 0.0312 | 0.2961 | Line-specific contrast (n=2 vs n=2 replicates). |
| `GSE78234` | `Panobinostat_5nM_vs_Control_BALL` | `CD19` | 10.91 vs 11.00 | -0.097 | 0.8006 | 0.8895 | Panobinostat 5 nM 24h across 3 human B-ALL lines (n=12 treated vs n=12 control); Jurkat T-ALL excluded. |
| `GSE78234` | `Panobinostat_5nM_vs_Control_BALL` | `CD22` | 7.75 vs 7.47 | +0.278 | 0.2749 | 0.4581 | Panobinostat 5 nM 24h across 3 human B-ALL lines (n=12 treated vs n=12 control); Jurkat T-ALL excluded. |
| `GSE78234` | `Panobinostat_5nM_vs_Control_BALL` | `MS4A1` | 6.19 vs 5.32 | +0.866 | 0.3394 | 0.5221 | Panobinostat 5 nM 24h across 3 human B-ALL lines (n=12 treated vs n=12 control); Jurkat T-ALL excluded. |
| `GSE78234` | `Panobinostat_5nM_vs_Control_BALL` | `CD79A` | 9.63 vs 9.78 | -0.147 | 0.7140 | 0.8400 | Panobinostat 5 nM 24h across 3 human B-ALL lines (n=12 treated vs n=12 control); Jurkat T-ALL excluded. |
| `GSE78234` | `Panobinostat_5nM_vs_Control_BALL` | `CD72` | 8.14 vs 8.63 | -0.489 | 0.2748 | 0.4581 | Panobinostat 5 nM 24h across 3 human B-ALL lines (n=12 treated vs n=12 control); Jurkat T-ALL excluded. |
| `GSE78234` | `Panobinostat_5nM_vs_Control_BALL` | `CD276` | 4.26 vs 4.40 | -0.139 | 0.0014 | 0.0143 | Panobinostat 5 nM 24h across 3 human B-ALL lines (n=12 treated vs n=12 control); Jurkat T-ALL excluded. |
| `GSE34880` | `Vorinostat_vs_Baseline_BALL_Patients_and_Lines` | `CD19` | 4.77 vs 4.48 | +0.291 | 0.6394 | 0.7135 | 24h HDACi Vorinostat across patient blasts and B-ALL lines (note cross-patient baseline heterogeneity). |
| `GSE34880` | `Vorinostat_vs_Baseline_BALL_Patients_and_Lines` | `CD22` | 4.91 vs 5.34 | -0.428 | 0.5989 | 0.7135 | 24h HDACi Vorinostat across patient blasts and B-ALL lines (note cross-patient baseline heterogeneity). |
| `GSE34880` | `Vorinostat_vs_Baseline_BALL_Patients_and_Lines` | `MS4A1` | 3.11 vs 3.17 | -0.059 | 0.4253 | 0.7135 | 24h HDACi Vorinostat across patient blasts and B-ALL lines (note cross-patient baseline heterogeneity). |
| `GSE34880` | `Vorinostat_vs_Baseline_BALL_Patients_and_Lines` | `CD79A` | 7.96 vs 8.23 | -0.269 | 0.4598 | 0.7135 | 24h HDACi Vorinostat across patient blasts and B-ALL lines (note cross-patient baseline heterogeneity). |
| `GSE34880` | `Vorinostat_vs_Baseline_BALL_Patients_and_Lines` | `CD72` | 2.87 vs 2.73 | +0.144 | 0.2959 | 0.7135 | 24h HDACi Vorinostat across patient blasts and B-ALL lines (note cross-patient baseline heterogeneity). |
| `GSE34880` | `Vorinostat_vs_Baseline_BALL_Patients_and_Lines` | `CD276` | 5.66 vs 6.32 | -0.659 | 0.4521 | 0.7135 | 24h HDACi Vorinostat across patient blasts and B-ALL lines (note cross-patient baseline heterogeneity). |
| `GSE304223` | `Albendazole_1uM_vs_DMSO_NALM6` | `CD19` | 6.88 vs 6.67 | +0.212 | 0.0822 | 0.1420 | NALM-6 B-ALL cells treated with 1 uM Albendazole vs DMSO (24h, n=3 vs n=3). |
| `GSE304223` | `Albendazole_1uM_vs_DMSO_NALM6` | `CD22` | 6.32 vs 6.43 | -0.111 | 0.0208 | 0.0533 | NALM-6 B-ALL cells treated with 1 uM Albendazole vs DMSO (24h, n=3 vs n=3). |
| `GSE304223` | `Albendazole_1uM_vs_DMSO_NALM6` | `MS4A1` | 0.20 vs 0.00 | +0.202 | 0.4226 | 0.5019 | NALM-6 B-ALL cells treated with 1 uM Albendazole vs DMSO (24h, n=3 vs n=3). |
| `GSE304223` | `Albendazole_1uM_vs_DMSO_NALM6` | `CD79A` | 6.11 vs 5.80 | +0.312 | 0.0033 | 0.0348 | NALM-6 B-ALL cells treated with 1 uM Albendazole vs DMSO (24h, n=3 vs n=3). |
| `GSE304223` | `Albendazole_1uM_vs_DMSO_NALM6` | `CD72` | 5.13 vs 3.61 | +1.521 | 0.0037 | 0.0348 | NALM-6 B-ALL cells treated with 1 uM Albendazole vs DMSO (24h, n=3 vs n=3). |
| `GSE304223` | `Albendazole_1uM_vs_DMSO_NALM6` | `CD276` | 0.00 vs 0.00 | +0.000 | NA | NA | NALM-6 B-ALL cells treated with 1 uM Albendazole vs DMSO (24h, n=3 vs n=3). |
