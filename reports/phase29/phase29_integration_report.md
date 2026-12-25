# Phase 29 — Biological Evidence Integration Report

**Generated UTC:** `2026-12-25T09:10:51Z`
**Execution Mode:** CPU-only, strictly read-only on Phases 0–28, zero downloads, zero API calls, zero model inference.
**Input Immutability Verified:** `True` (`40/40` hashed local inputs unchanged)
**Scientific Invariants Passed:** `True` (`cellgemma_weight = 0.0`, `HIGH` confidence count = `0`)

> **Scientific Boundary:** Phase 29 integrates existing local computational and published baseline/RNA datasets only. CellGemma Stage 1 outputs are out-of-context technical token emissions (0/13 B-ALL-matched decoders; cellgemma_weight = 0.0). RNA changes do NOT prove surface-protein restoration, baseline protein abundance is NOT post-treatment evidence, total-cell lysate proteomics is NOT surface protein, and NO candidate receives HIGH confidence or CAR-T efficacy claims.

## 1. Executive Summary

- **Evidence inventory:** `43` audited sources — `{'available_verified': 37, 'available_incomplete': 2, 'missing': 2, 'not_experimentally_measured': 2}`.
- **CellGemma Stage 1 status (updated from Phase 27 `NOT_EXECUTED`):** `17/17` targets audited by Phase 28 (`0/13` B-ALL-matched decoders; `11/17` potentially truncated; `6/17` early stops with `0` DOWN tokens; `113` dropped signed tokens; `2` U/D self-overlaps). Assigned **`cellgemma_weight = 0.0`**.
- **Hypotheses partitioned cleanly:** `285` rows in `phase29_candidate_prioritization.csv` and `11` rows in `phase29_adverse_and_unresolved_watchlist.csv`.
- **Confidence tiers across all hypotheses:** `HIGH = 0` (blocked), `MODERATE = 2`, `LOW = 224`, `INSUFFICIENT_EVIDENCE = 70`.
- **Phase 27 reclassifications documented:** `24/30` cohort drug-antigen rows reclassified without modifying Phase 27 files.

## 2. Core-5 and Extended-5 Antigen Evidence Snapshot (Non-Pooled)

| Antigen | Group | GSE214319 Dex (PyDESeq2, n=2) | GSE78234 Pano (RMA, n=4) | Baseline Mendeley AbSeq | Baseline PXD016800 | CCLE Lysate (NOT surf) | Post-Tx Surface | CellGemma OOC (w=0) | Safety Tier |
|---|---|---|---|---|---|---|---|---|---|
| CD19 | CORE_5 | `Dex_PyDESeq2_n2[NALM6:RNA_UP; REH:RNA_NO_SIGNIFICANT_CHANGE; REH-GCR:RNA_DOWN]` | `Pano_RMA_n4[KOPN-8:RNA_NO_SIGNIFICANT_CHANGE; REH:RNA_NO_SIGNIFICANT_CHANGE; SEM:RNA_NO_SIGNIFICANT_CHANGE]` | `BASELINE_ABSEQ_PRESENT(n_samples=9,rho_min=-0.118,rho_max=0.491)` | `BASELINE_SURFACEOME_PRESENT(n_ball_lines=8)` | `BASELINE_TOTAL_LYSATE_ONLY(n_ball_lines=1)` | `NOT_EXPERIMENTALLY_MEASURED` | `U=0/D=0/B=0` | `RESTRICTED_NON_LYMPHOID_PROFILE` |
| CD22 | CORE_5 | `Dex_PyDESeq2_n2[NALM6:RNA_DOWN; REH:RNA_NO_SIGNIFICANT_CHANGE; REH-GCR:RNA_DOWN]` | `Pano_RMA_n4[KOPN-8:RNA_UP; REH:RNA_NO_SIGNIFICANT_CHANGE; SEM:RNA_NO_SIGNIFICANT_CHANGE]` | `NOT_IN_MENDELEY_ABSEQ_PANEL` | `BASELINE_SURFACEOME_PRESENT(n_ball_lines=8)` | `BASELINE_TOTAL_LYSATE_ONLY(n_ball_lines=3)` | `NOT_EXPERIMENTALLY_MEASURED` | `U=3/D=0/B=0` | `MODERATE_NON_LYMPHOID_EXPRESSION` |
| MS4A1 | CORE_5 | `Dex_PyDESeq2_n2[NALM6:RNA_UP; REH:INSUFFICIENT_EVIDENCE; REH-GCR:RNA_NO_SIGNIFICANT_CHANGE]` | `Pano_RMA_n4[KOPN-8:RNA_UP; REH:RNA_NO_SIGNIFICANT_CHANGE; SEM:RNA_NO_SIGNIFICANT_CHANGE]` | `BASELINE_ABSEQ_PRESENT(n_samples=9,rho_min=-0.221,rho_max=0.187)` | `BASELINE_SURFACEOME_PRESENT(n_ball_lines=3)` | `ABSENT_OR_NOT_DETECTED_IN_CCLE_LYSATE` | `NOT_EXPERIMENTALLY_MEASURED` | `U=9/D=0/B=0` | `RESTRICTED_NON_LYMPHOID_PROFILE` |
| CD33 | CORE_5 | `Dex_PyDESeq2_n2[NALM6:RNA_UP; REH:INSUFFICIENT_EVIDENCE; REH-GCR:RNA_UP]` | `Pano_RMA_n4[KOPN-8:RNA_NO_SIGNIFICANT_CHANGE; REH:RNA_NO_SIGNIFICANT_CHANGE; SEM:RNA_DOWN]` | `NOT_IN_MENDELEY_ABSEQ_PANEL` | `BASELINE_SURFACEOME_PRESENT(n_ball_lines=7)` | `BASELINE_TOTAL_LYSATE_ONLY(n_ball_lines=1)` | `NOT_EXPERIMENTALLY_MEASURED` | `U=0/D=0/B=0` | `MISSING_FROM_LOCAL_SAFETY_PANEL` |
| CD276 | CORE_5 | `Dex_PyDESeq2_n2[NALM6:LOW_COUNT_FILTERED; REH:LOW_COUNT_FILTERED; REH-GCR:LOW_COUNT_FILTERED]` | `Pano_RMA_n4[KOPN-8:RNA_NO_SIGNIFICANT_CHANGE; REH:RNA_NO_SIGNIFICANT_CHANGE; SEM:RNA_NO_SIGNIFICANT_CHANGE]` | `NOT_IN_MENDELEY_ABSEQ_PANEL` | `BASELINE_SURFACEOME_PRESENT(n_ball_lines=1)` | `BASELINE_TOTAL_LYSATE_ONLY(n_ball_lines=3)` | `NOT_EXPERIMENTALLY_MEASURED` | `U=0/D=0/B=0` | `UBIQUITOUS_NON_LYMPHOID_CAUTION` |
| CD79A | EXTENDED_5 | `NOT_TESTED` | `NOT_TESTED` | `NOT_IN_MENDELEY_ABSEQ_PANEL` | `BASELINE_SURFACEOME_PRESENT(n_ball_lines=6)` | `BASELINE_TOTAL_LYSATE_ONLY(n_ball_lines=3)` | `NOT_EXPERIMENTALLY_MEASURED` | `U=4/D=1/B=0` | `MODERATE_NON_LYMPHOID_EXPRESSION` |
| CD72 | EXTENDED_5 | `NOT_TESTED` | `NOT_TESTED` | `NOT_IN_MENDELEY_ABSEQ_PANEL` | `BASELINE_SURFACEOME_PRESENT(n_ball_lines=8)` | `BASELINE_TOTAL_LYSATE_ONLY(n_ball_lines=2)` | `NOT_EXPERIMENTALLY_MEASURED` | `U=0/D=0/B=0` | `RESTRICTED_NON_LYMPHOID_PROFILE` |
| CD81 | EXTENDED_5 | `NOT_TESTED` | `NOT_TESTED` | `NOT_IN_MENDELEY_ABSEQ_PANEL` | `BASELINE_SURFACEOME_PRESENT(n_ball_lines=3)` | `BASELINE_TOTAL_LYSATE_ONLY(n_ball_lines=3)` | `NOT_EXPERIMENTALLY_MEASURED` | `U=0/D=0/B=0` | `UBIQUITOUS_NON_LYMPHOID_CAUTION` |
| CD38 | EXTENDED_5 | `NOT_TESTED` | `NOT_TESTED` | `BASELINE_ABSEQ_PRESENT(n_samples=9,rho_min=0.066,rho_max=0.358)` | `BASELINE_SURFACEOME_PRESENT(n_ball_lines=8)` | `BASELINE_TOTAL_LYSATE_ONLY(n_ball_lines=3)` | `NOT_EXPERIMENTALLY_MEASURED` | `U=1/D=0/B=0` | `MISSING_FROM_LOCAL_SAFETY_PANEL` |
| GPNMB | EXTENDED_5 | `NOT_TESTED` | `NOT_TESTED` | `NOT_IN_MENDELEY_ABSEQ_PANEL` | `ABSENT_OR_NOT_DETECTED_IN_PXD016800` | `BASELINE_TOTAL_LYSATE_ONLY(n_ball_lines=3)` | `NOT_EXPERIMENTALLY_MEASURED` | `U=0/D=0/B=0` | `UBIQUITOUS_NON_LYMPHOID_CAUTION` |

## 3. Prioritization Queue — MODERATE RNA-Only Restoration Hypotheses

Only verified `RESTORATION_HYPOTHESIS_RNA_ONLY` candidates with resolved ChEMBL ID, `n >= 3` qualifying context **or** `>= 2` genuinely independent datasets (two sublines inside one `n=2 vs 2` dataset do NOT qualify), no unacceptable collateral-loss flag, and no significant `CD19`/`CD22` downregulation by the same drug in the same B-ALL dataset qualify for `MODERATE`. **None are experimentally validated surface-protein restorations.**

**ChEMBL component interpretation (`+0.12`):** Reflects biochemical potency (`pChEMBL`) on the drug's primary target (`HDAC` enzymes for Panobinostat; `Glucocorticoid receptor` for Dexamethasone) — **NOT** direct binding to `CD22`, `MS4A1`, or `CD33`, and **NOT** proven target-to-antigen causality.

| Rank | Compound | ChEMBL ID | Antigen | Score (<=0.70) | Per-Line B-ALL RNA | Statistical / Scope Caveats | ChEMBL Scope | CellGemma (w=0) | Post-Tx Surface |
|---:|---|---|---|---:|---|---|---|---|---|
| 1 | Panobinostat | `CHEMBL483254` | CD22 | 0.3550 | `KOPN-8:RNA_UP(n=4); REH:RNA_NO_SIGNIFICANT_CHANGE(n=4); SEM:RNA_NO_SIGNIFICANT_CHANGE(n=4)` | `FLAG_CELLGEMMA_OOC_0_OF_13;FLAG_NO_POST_TREATMENT_SURFACE_PROTEIN;FLAG_PAIRED_ONLY_WELCH_FDR_0_176;FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED;FLAG_SINGLE_LINE_KOPN8_ONLY` | `biochemical_potency_primary_drug_target_not_direct_antigen_binding` | `UP=3/17;DN=0/17;from_trunc=3;OOC_0/13_weight=0` | `NOT_EXPERIMENTALLY_MEASURED` |
| 2 | Panobinostat | `CHEMBL483254` | MS4A1 | 0.3550 | `KOPN-8:RNA_UP(n=4); REH:RNA_NO_SIGNIFICANT_CHANGE(n=4); SEM:RNA_NO_SIGNIFICANT_CHANGE(n=4)` | `FLAG_CELLGEMMA_OOC_0_OF_13;FLAG_NO_POST_TREATMENT_SURFACE_PROTEIN;FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED;FLAG_SINGLE_LINE_KOPN8_ONLY` | `biochemical_potency_primary_drug_target_not_direct_antigen_binding` | `UP=9/17;DN=0/17;from_trunc=9;OOC_0/13_weight=0` | `NOT_EXPERIMENTALLY_MEASURED` |

### Candidate-Specific Disclosures (Including Downgraded `Dexamethasone -> CD33`)

- **`Panobinostat -> CD22` (`MODERATE`, `0.3550`):** Significant in **`KOPN-8` only** (`+0.7361` delta RMA log2, `n=4 vs 4`, **paired BH `padj = 0.0300`**, **Welch BH `adjusted_p_value_welch = 0.1760`** — fails unpaired Welch FDR). No replication in `REH` (`padj=0.7853`) or `SEM` (`padj=0.5820`). Flags: `FLAG_SINGLE_LINE_KOPN8_ONLY`, `FLAG_PAIRED_ONLY_WELCH_FDR_0_176`. ChEMBL supports pan-HDAC inhibition (`HDAC3 Ki=0.10 nM`), **not** direct `CD22` binding.
- **`Panobinostat -> MS4A1` (`MODERATE`, `0.3550`):** Significant in **`KOPN-8` only** (`+2.7958` delta RMA log2, `n=4 vs 4`, both **paired BH `padj = 0.0073`** and **Welch BH `adjusted_p_value_welch = 0.0247`** significant). No replication in `REH` (`padj=0.7853`) or `SEM` (`padj=0.7853`), and lacks post-treatment surface-protein validation. Flags: `FLAG_SINGLE_LINE_KOPN8_ONLY`, `FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED`. ChEMBL supports pan-HDAC inhibition, **not** direct `MS4A1` binding.
- **`Dexamethasone -> CD33` (Downgraded `MODERATE -> LOW`, rank `#3`, score `0.1200` — retained in prioritization CSV, not deleted):** Both `RNA_UP` sublines (`NALM6` `log2FC=+1.84`, `REH-GCR` `log2FC=+2.19`) come from one `n=2 vs 2` dataset (`GSE214319`; does NOT satisfy independent replication; orthogonal author VST `NALM6 padj=0.0916`). In the same dataset, Dexamethasone significantly downregulates `CD22` (`NALM6 -1.26`, `REH-GCR -2.49`) and `CD19` (`REH-GCR -2.43`), triggering fail-closed `MODERATE` disqualification and `-0.08` collateral penalty. Explicitly flagged `NOT_IN_PHASE14_RISK_TABLE`, `MISSING_FROM_LOCAL_SAFETY_PANEL` (absent from GTEx/HPA/DepMap CN), `FLAG_SAME_DATASET_CD19_OR_CD22_RNA_DOWN`, and `FLAG_SINGLE_DATASET_N2_SUBLINES_NOT_INDEPENDENT`. ChEMBL supports GR agonism (`EC50=0.10 nM`), **not** direct `CD33` binding.

## 4. Adverse, Discordant, Checkpoint, and Unresolved Watchlist (Direct Cohort Drugs)

| Watch Rank | Compound | ChEMBL ID | Antigen | Role | Confidence | Per-Line B-ALL RNA | Key Flags |
|---:|---|---|---|---|---|---|---|
| 1 | Malt1-Mi2 | `UNRESOLVED_CHEMBL_ID` | CD19 | `INSUFFICIENT_DATA` | `INSUFFICIENT_EVIDENCE` | `Phase19_reused_BALL_panel:TREND_DOWN_NS(n=0)` | `FLAG_CELLGEMMA_OOC_0_OF_13;FLAG_CHEMBL_ID_UNRESOLVED;FLAG_COLLATERAL_ANTIGEN_LOSS;FLAG_DIRECTION_ONLY_REUSED_SOURCE;FLAG_NO_POST_TREATMENT_SURFACE_PROTEIN;FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED;FLAG_SAME_DATASET_CD19_OR_CD22_RNA_DOWN` |
| 2 | Malt1-Mi2 | `UNRESOLVED_CHEMBL_ID` | CD33 | `INSUFFICIENT_DATA` | `INSUFFICIENT_EVIDENCE` | `Phase19_reused_BALL_panel:RNA_NO_SIGNIFICANT_CHANGE(n=0)` | `FLAG_CELLGEMMA_OOC_0_OF_13;FLAG_CHEMBL_ID_UNRESOLVED;FLAG_COLLATERAL_ANTIGEN_LOSS;FLAG_DIRECTION_ONLY_REUSED_SOURCE;FLAG_NO_POST_TREATMENT_SURFACE_PROTEIN;FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED;FLAG_SAME_DATASET_CD19_OR_CD22_RNA_DOWN;MISSING_FROM_LOCAL_SAFETY_PANEL` |
| 3 | Malt1-Mi2 | `UNRESOLVED_CHEMBL_ID` | CD276 | `CHECKPOINT_UP_CAUTION_RNA_ONLY` | `LOW` | `Phase19_reused_BALL_panel:TREND_UP_NS(n=0)` | `FLAG_CELLGEMMA_OOC_0_OF_13;FLAG_CHECKPOINT_CD276_UP;FLAG_CHEMBL_ID_UNRESOLVED;FLAG_COLLATERAL_ANTIGEN_LOSS;FLAG_DIRECTION_ONLY_REUSED_SOURCE;FLAG_NO_POST_TREATMENT_SURFACE_PROTEIN;FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED;FLAG_SAME_DATASET_CD19_OR_CD22_RNA_DOWN;FLAG_UBIQUITOUS_SAFETY_RISK` |
| 4 | Malt1-Mi2 | `UNRESOLVED_CHEMBL_ID` | CD22 | `ADVERSE_SIGNAL_RNA_DOWN` | `LOW` | `Phase19_reused_BALL_panel:RNA_DOWN(n=0)` | `FLAG_CELLGEMMA_OOC_0_OF_13;FLAG_CHEMBL_ID_UNRESOLVED;FLAG_COLLATERAL_ANTIGEN_LOSS;FLAG_DIRECTION_ONLY_REUSED_SOURCE;FLAG_NO_POST_TREATMENT_SURFACE_PROTEIN;FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED;FLAG_SAME_DATASET_CD19_OR_CD22_RNA_DOWN` |
| 5 | Malt1-Mi2 | `UNRESOLVED_CHEMBL_ID` | MS4A1 | `ADVERSE_SIGNAL_RNA_DOWN` | `LOW` | `Phase19_reused_BALL_panel:RNA_DOWN(n=0)` | `FLAG_CELLGEMMA_OOC_0_OF_13;FLAG_CHEMBL_ID_UNRESOLVED;FLAG_COLLATERAL_ANTIGEN_LOSS;FLAG_DIRECTION_ONLY_REUSED_SOURCE;FLAG_NO_POST_TREATMENT_SURFACE_PROTEIN;FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED;FLAG_SAME_DATASET_CD19_OR_CD22_RNA_DOWN` |
| 6 | Dexamethasone | `CHEMBL384467` | CD19 | `MIXED_LINE_DISCORDANT_RNA` | `LOW` | `NALM6:RNA_UP(n=2); REH:RNA_NO_SIGNIFICANT_CHANGE(n=2); REH-GCR:RNA_DOWN(n=2)` | `FLAG_CELLGEMMA_OOC_0_OF_13;FLAG_NO_POST_TREATMENT_SURFACE_PROTEIN;FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED;FLAG_SAME_DATASET_CD19_OR_CD22_RNA_DOWN;FLAG_SMALL_N_DISPERSION_SENSITIVE;NOT_IN_PHASE14_RISK_TABLE` |
| 7 | Vorinostat | `CHEMBL98` | CD276 | `CHECKPOINT_UP_CAUTION_RNA_ONLY` | `LOW` | `Phase19_reused_BALL_panel:TREND_UP_NS(n=0)` | `FLAG_CELLGEMMA_OOC_0_OF_13;FLAG_CHECKPOINT_CD276_UP;FLAG_DIRECTION_ONLY_REUSED_SOURCE;FLAG_NO_POST_TREATMENT_SURFACE_PROTEIN;FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED;FLAG_UBIQUITOUS_SAFETY_RISK` |
| 8 | Decitabine | `CHEMBL1201129` | CD276 | `CHECKPOINT_UP_CAUTION_RNA_ONLY` | `LOW` | `Phase19_reused_BALL_panel:RNA_UP(n=0)` | `FLAG_CELLGEMMA_OOC_0_OF_13;FLAG_CHECKPOINT_CD276_UP;FLAG_DIRECTION_ONLY_REUSED_SOURCE;FLAG_NO_POST_TREATMENT_SURFACE_PROTEIN;FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED;FLAG_UBIQUITOUS_SAFETY_RISK` |
| 9 | 5-Azacytidine | `CHEMBL1489` | CD276 | `CHECKPOINT_UP_CAUTION_RNA_ONLY` | `LOW` | `Phase19_reused_BALL_panel:TREND_UP_NS(n=0)` | `FLAG_CELLGEMMA_OOC_0_OF_13;FLAG_CHECKPOINT_CD276_UP;FLAG_DIRECTION_ONLY_REUSED_SOURCE;FLAG_NO_POST_TREATMENT_SURFACE_PROTEIN;FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED;FLAG_UBIQUITOUS_SAFETY_RISK` |
| 10 | Panobinostat | `CHEMBL483254` | CD33 | `ADVERSE_SIGNAL_RNA_DOWN` | `LOW` | `KOPN-8:RNA_NO_SIGNIFICANT_CHANGE(n=4); REH:RNA_NO_SIGNIFICANT_CHANGE(n=4); SEM:RNA_DOWN(n=4)` | `FLAG_CELLGEMMA_OOC_0_OF_13;FLAG_NO_POST_TREATMENT_SURFACE_PROTEIN;FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED;MISSING_FROM_LOCAL_SAFETY_PANEL` |
| 11 | Dexamethasone | `CHEMBL384467` | CD22 | `ADVERSE_SIGNAL_RNA_DOWN` | `LOW` | `NALM6:RNA_DOWN(n=2); REH:RNA_NO_SIGNIFICANT_CHANGE(n=2); REH-GCR:RNA_DOWN(n=2)` | `FLAG_CELLGEMMA_OOC_0_OF_13;FLAG_NO_POST_TREATMENT_SURFACE_PROTEIN;FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED;FLAG_SAME_DATASET_CD19_OR_CD22_RNA_DOWN;FLAG_SMALL_N_DISPERSION_SENSITIVE;NOT_IN_PHASE14_RISK_TABLE` |

## 5. Key Mandatory Scientific Limitations Retained

1. **No post-treatment surface-protein restoration data:** Every perturbation across RNA-seq, microarray, and CROP-seq has `post_treatment_surface_protein_status = NOT_EXPERIMENTALLY_MEASURED`. Mendeley paired patient CITE-seq (`CHP105`, `CHP136`, `UP29B`) shows surface `CD19` collapse (`-2.38` to `-2.93` CLR) despite near-flat mRNA (`-0.13` to `+0.03` log1p).
2. **Baseline protein vs rescue:** `MENDELEY_X6KKJP7XYV` and `PXD016800` measure baseline abundance only; `CCLE_PROTEOMICS_2020` measures total whole-cell lysate (NOT surface protein); `GSE302493` remains an unprocessed raw archive.
3. **CellGemma out-of-context & QC flags:** `0/13` official decoders match B-ALL; `11/17` outputs hit `max_new_tokens` (potentially truncated); `6/17` early-stopped with `0` DOWN tokens; `113` signed tokens dropped (`112` in tokenizer/KG + `1` `-Y` in `KIAA0922` absent from all local vocabs); `2` U/D self-overlaps (`KLF16:TCL1A`, `ZC3H11A:HLA-DRA`). `cellgemma_weight = 0.0`.
4. **GSE214319 double-count avoided & small-`n` fragility:** Author VST (Phase 18) is marked `is_primary_for_dataset = False`; NCBI raw-count PyDESeq2 (Phase 27) is primary (`n=2 vs 2`, `REH-WT` mean-fit Jaccard = `0.0041`). `CD276` is low-count filtered across all `3` lines.
5. **Single-lane scRNA replication limit:** `E-MTAB-13204` (`NALM6_noNK`) has `n_biological_replicates = 1` (`3` sgRNAs are not independent biological replicates).
6. **Unresolved IDs & missing ChEMBL targets:** `Malt1-Mi2` remains `UNRESOLVED_CHEMBL_ID` (fuzzy match to `CHEMBL4568735` rejected); `14/28` Stage C targets lack human ChEMBL target IDs; `Panobinostat` has `25` human pChEMBL records but `0` listed ChEMBL mechanisms.
7. **Missing safety/APA/efficacy data:** `GSE190841_cd19_apa_events.csv` has `0` rows; GTEx/HPA cover `20–22` panel genes only; no viability, apoptosis, or CAR-T cytolysis assays exist locally.

## 6. Generated Figures (300 DPI)

- `figures/fig1_evidence_availability_heatmap.png`
- `figures/fig2_rna_evidence_by_modality_facet.png`
- `figures/fig3_baseline_rna_vs_abseq_decoupling.png`
- `figures/fig4_cellgemma_stage1_qc_vs_stage_c_overlap.png`
- `figures/fig5_hypothesis_tier_and_uncertainty_profile.png`
- `figures/fig6_safety_and_collateral_risk_matrix.png`
