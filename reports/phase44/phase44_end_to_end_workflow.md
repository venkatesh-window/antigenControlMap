# Phase 44 — End-to-End 8-Stage Research Workflow Demonstration

**Scope:** Walkthrough of the complete `antigenControlMap` computational research pipeline using verified, immutable repository outputs (`base_commit = 4037c8a016ad0cb0c7dd8f8d7c57045ccf75bda7`). No scores were recalculated and no new inference was executed.

---

## Workflow Overview

```mermaid
flowchart LR
    S1["1. B-ALL Antigen-Loss Context"] --> S2["2. Expression & Regulatory Evidence"]
    S2 --> S3["3. CellGemma Stage 1 & QC (weight=0)"]
    S3 --> S4["4. Independent Dataset Integration"]
    S4 --> S5["5. ChEMBL Drug-Target Analysis"]
    S5 --> S6["6. Conservative Prioritization (296)"]
    S6 --> S7["7. Collateral & Safety Assessment"]
    S7 --> S8["8. Prospective Wet-Lab Handoff"]
```

---

## Stage 1 — Resistant B-ALL Antigen-Loss Research Context

- **Biological problem:** Relapse after CD19- or CD22-directed CAR-T therapy in B-cell acute lymphoblastic leukemia (B-ALL) frequently involves antigen loss, downregulation, splice/epigenetic remodeling, or lineage switching.
- **Core target antigen panel (5 antigens):** `CD19`, `CD22`, `MS4A1` (`CD20`), `CD33`, and `CD276` (`B7-H3`).
- **Secondary/supplemental context antigens:** Extended cohort tables track `10` antigen entries in `reports/phase29/phase29_antigen_evidence_summary.csv`, and Phase 35 supplements `CD33`, `CD38`, and `GPNMB` read-only without changing Phase 29 scores.
- **Strict framing invariant:** The framework prioritizes *hypotheses* for restoring or increasing target antigen expression in resistant B-ALL; it does not treat transcriptional shifts as proven surface-antigen restoration or clinical efficacy.

---

## Stage 2 — Gene Expression & Regulatory Evidence

- **Primary verified perturbation & expression cohorts (`reports/phase29/phase29_rna_evidence.csv`, `232` rows across `10` dataset IDs / `11` dataset-modality pairs, never pooled across platforms):**

| Dataset ID | Modality / Platform (Strictly Separated) | Rows | Role in Workflow |
| --- | --- | --- | --- |
| `E-MTAB-13204_syn53165493` | `scrna_10x_cropseq_nalm6_noNK_log1p_cp10k` | `85` | NALM6 no-NK CROP-seq (`17` genetic perturbations; NK co-culture excluded) |
| `GSE153697` | `scrna_clinical_single_patient` | `36` | Single-patient pre/post-CAR-T B-ALL context (not a multi-patient cohort) |
| `GSE176418` | `SMARTseq2_scRNA` | `16` | CAR-T-exposed vs control NALM6 transcriptional adaptation |
| `GSE212591` | `existing_phase7_14_bulk_or_pseudobulk_rna` | `10` | Prior B-ALL regulatory context |
| `GSE214319` | `rnaseq_gpl24676_ncbi_raw_counts_pydeseq2` | `15` | Dexamethasone vs vehicle in `NALM6`, `REH`, `REH-GCR` (`n=2 vs 2`; primary raw-count DESeq2) |
| `GSE214319` | `rnaseq_gpl24676_deseq2_vst` | `15` | Orthogonal VST sensitivity check (kept separate from raw-count `log2FC`) |
| `GSE221273` | `existing_phase7_14_bulk_or_pseudobulk_rna` | `5` | Prior B-ALL regulatory context |
| `GSE225754_GSE225755` | `bulk_rnaseq_pooled_shIKZF1_paired_with_atac` | `15` | Pooled `shIKZF1` regulatory evidence paired with ATAC context |
| `GSE272398` | `rnaseq_gpl24676_rsem_deseq2` | `10` | `ZNF217` KO vs WT in `KOPN-8` (`n=2 vs 2` per sgRNA contrast) |
| `GSE34880` | `existing_phase7_14_bulk_or_pseudobulk_rna` | `5` | Prior B-ALL regulatory context |
| `GSE78234` | `microarray_gpl570_rma_log2` | `20` | Panobinostat vs untreated (`n=4 vs 4`) in `KOPN-8`, `REH`, `SEM`, and non-B-ALL `Jurkat` |

- **Regulatory/baseline protein separation (`reports/phase29/phase29_surface_and_total_protein_evidence.csv`, `171` rows):**
  - Baseline surface-protein assays (`PXD016800` biotin-surfaceome LC-MS, `MENDELEY_X6KKJP7XYV` BD Rhapsody AbSeq CLR, `GSE302493` reference metadata) are tagged `SURFACE_PROTEIN_BASELINE_ONLY`.
  - Baseline total-cell lysate (`CCLE_PROTEOMICS_2020`) is tagged `TOTAL_LYSATE_BASELINE_ONLY_NOT_SURFACE`.
  - Post-treatment surface restoration rows carry `NOT_EXPERIMENTALLY_MEASURED`.

---

## Stage 3 — CellGemma Technical Emissions & Quality Control

- **Model executed in Phase 27 (on free Kaggle T4 x2; single-GPU `GPU 1` execution):** `google/cellgemma-e4b`, revision `6212145e0131d3744171739ea5232afc6aaa7c76`.
- **External output archive verified intact:** `phase27_kaggle_cellgemma_outputs.zip` (`29,457` bytes, SHA-256 `b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561`, `4/4` internal manifest entries verified in Phase 28). Not committed to Git.
- **Phase 28 QC summary (`reports/phase28/phase28_qc_summary.json`, `phase28_target_qc.csv`):**
  - `17/17` unique NALM6 `noNK` perturbation targets verified (`0` NK co-culture cells; `17/17` prompt hashes matched; `17/17` finite logits; `17/17` `decoder_mismatch_enforced`).
  - `11/17` records flagged as potentially truncated (`10` Gate 2 `512`-token hits); `6` zero-DOWN early stops.
  - `13/17` targets contain duplicate symbols (`39` UP excess, `2` DOWN excess); `13/17` contain parsing vocabulary drops (`113` dropped signed tokens: `112` in tokenizer, `1` not in any vocab).
  - `0` non-sign tokens; `0` reparse mismatches; `1,358` unique emitted genes (`867` UP, `520` DOWN); `2` within-target UP/DOWN overlap events (`KLF16:TCL1A`, `ZC3H11A:HLA-DRA`).
  - All `17/17` targets assigned `PASS_WITH_QC_FLAGS`.
- **Scientific weight rule:** Because **`0/13`** official CellGemma `ExpressionDecoder` checkpoints are B-ALL-matched, all `86` rows in `reports/phase29/phase29_cellgemma_technical_emissions.csv` are labeled `technical_stage1_decoder_emission_not_biological_evidence` and enforce **`cellgemma_weight = 0.0`**.
  - `CD22` (`Source:` rank `#3311`, outside `top_k=1000`): emitted as UP token in `3/17` perturbations (`KLF16`, `RFXAP`, `SPN`), all `POTENTIALLY_TRUNCATED_GATE2_512`.
  - `MS4A1` (`Source:` rank `#9807`, outside `top_k=1000`): emitted as UP token in `9/17` perturbations (`FADD`, `IFNGR2`, `JAK2`, `TMEM131L`, `KLF16`, `PRKCQ`, `SPN`, `SPPL3`, `ZC3H11A`), all `POTENTIALLY_TRUNCATED_GATE2_512`.
  - `CD33` (`Source:` rank `#9321`, outside `top_k=1000`): `NOT_EMITTED_0_OF_17`.

---

## Stage 4 — Integration of Independent Biological Datasets

- **Authoritative integration layer:** `reports/phase29/` (`12` CSV tables, `phase29_integration_report.md`, `phase29_provenance_report.json`).
- **Immutability proof:** `phase29_provenance_report.json` verifies `40/40` hashed input files unchanged (`all_unchanged = true`, `mismatches = []`) and `19/19` generated artifacts intact (`59/59` total hash checks passing in Phase 44).
- **Strict modality isolation:** `phase29_rna_evidence.csv` (`232` rows), `phase29_surface_and_total_protein_evidence.csv` (`171` rows), `phase29_cellgemma_technical_emissions.csv` (`86` rows), `phase29_chembl_drug_target_evidence.csv` (`272` rows), and `phase29_cohort_safety_context.csv` (`34` rows) remain separate normalized tables.
- **Public raw RNA-seq reproducibility check (Phase 39):** Re-running the Phase 38 `PyDESeq2` adapter read-only on `GSE214319` (`n=2 vs 2` exploratory mode; standard `n >= 3` validator strictly rejects all 3 cell lines) reproduced Phase 27 Stage B results (`reports/phase39/gse214319_exploratory_summary.json`).

---

## Stage 5 — Drug-Target Relationship Analysis (ChEMBL)

- **Source table:** `reports/phase29/phase29_chembl_drug_target_evidence.csv` (`272` rows; `271` resolved ChEMBL IDs).
  - `266` rows from `phase27_stage_d_target_discovery` (indirect target-to-antigen links).
  - `6` rows from `phase27_addendum_cohort_drug` (cohort drugs with direct B-ALL perturbation RNA data, including `Panobinostat` = `CHEMBL483254` and `Dexamethasone` = `CHEMBL384467`).
- **Scope guard:** Every ChEMBL bioactivity row carries `evidence_scope = biochemical_potency_or_mechanism_not_ball_cellular_efficacy`, and scoring labels `chembl_bioactivity_scope = biochemical_potency_primary_drug_target_not_direct_antigen_binding`. High biochemical potency (e.g., `pChEMBL = 10.0` at `HDAC3` or `Glucocorticoid receptor`) never implies direct binding to `CD22`, `MS4A1`, or `CD33`.

---

## Stage 6 — Conservative Drug-Antigen Candidate Prioritization

- **Universe (`reports/phase29/phase29_drug_target_antigen_hypotheses.csv`):** `296` total hypotheses (`266` indirect + `30` direct).
- **Queue vs Watchlist split (zero overlap):**
  - `reports/phase29/phase29_candidate_prioritization.csv`: **`285`** rows (`266` indirect + `19` direct; `268` resolved queue drugs).
  - `reports/phase29/phase29_adverse_and_unresolved_watchlist.csv`: **`11`** rows (all direct; `6` unique drugs).
- **Scoring ceiling & tier counts:**
  - Enforced score ceiling: `0.70` (highest observed score: `0.355`).
  - `HIGH = 0`, `MODERATE = 2` (queue only), `LOW = 224` (`215` queue + `9` watchlist), `INSUFFICIENT_EVIDENCE = 70` (`68` queue + `2` watchlist).
  - Top 5 queue rows by `priority_rank`:
    1. `DIRECT::PANOBINOSTAT::CD22` (`MODERATE`, `0.355`)
    2. `DIRECT::PANOBINOSTAT::MS4A1` (`MODERATE`, `0.355`)
    3. `DIRECT::DEXAMETHASONE::CD33` (`LOW`, `0.120`)
    4. `DIRECT::DEXAMETHASONE::MS4A1` (`LOW`, `0.120`)
    5. `DIRECT::AZACITIDINE::CD19` (`LOW`, `0.140`)

---

## Stage 7 — Collateral Antigen & Normal-Tissue Safety Assessment

- **Quarantined Watchlist (`11` direct hypotheses excluded from the active queue):**

| Watchlist Rank | Hypothesis ID | Direction / Role | Tier | Risk / Safety Context |
| --- | --- | --- | --- | --- |
| `1` | `DIRECT::MALT1-MI2::CD19` | `INSUFFICIENT_DATA` | `INSUFFICIENT_EVIDENCE` | `UNACCEPTABLE_COLLATERAL_LOSS` |
| `2` | `DIRECT::MALT1-MI2::CD33` | `INSUFFICIENT_DATA` | `INSUFFICIENT_EVIDENCE` | `UNACCEPTABLE_COLLATERAL_LOSS`, `MISSING_FROM_LOCAL_SAFETY_PANEL` |
| `3` | `DIRECT::MALT1-MI2::CD276` | `CHECKPOINT_UP_CAUTION_RNA_ONLY` | `LOW` | `UNACCEPTABLE_COLLATERAL_LOSS`, `UBIQUITOUS_NON_LYMPHOID_CAUTION` |
| `4` | `DIRECT::MALT1-MI2::CD22` | `ADVERSE_SIGNAL_RNA_DOWN` | `LOW` | `UNACCEPTABLE_COLLATERAL_LOSS` |
| `5` | `DIRECT::MALT1-MI2::MS4A1` | `ADVERSE_SIGNAL_RNA_DOWN` | `LOW` | `UNACCEPTABLE_COLLATERAL_LOSS` |
| `6` | `DIRECT::DEXAMETHASONE::CD19` | `MIXED_LINE_DISCORDANT_RNA` | `LOW` | `NALM6` up / `REH-GCR` down; `NOT_IN_PHASE14_RISK_TABLE` |
| `7` | `DIRECT::VORINOSTAT::CD276` | `CHECKPOINT_UP_CAUTION_RNA_ONLY` | `LOW` | `UBIQUITOUS_NON_LYMPHOID_CAUTION` (`TREND_UP_NS`) |
| `8` | `DIRECT::DECITABINE::CD276` | `CHECKPOINT_UP_CAUTION_RNA_ONLY` | `LOW` | `CHECKPOINT_INDUCTION_RISK`, `UBIQUITOUS_NON_LYMPHOID_CAUTION` |
| `9` | `DIRECT::AZACITIDINE::CD276` | `CHECKPOINT_UP_CAUTION_RNA_ONLY` | `LOW` | `UBIQUITOUS_NON_LYMPHOID_CAUTION` (`TREND_UP_NS`) |
| `10` | `DIRECT::PANOBINOSTAT::CD33` | `ADVERSE_SIGNAL_RNA_DOWN` | `LOW` | `SEM` `-0.6273` (`padj = 0.0127`); `MISSING_FROM_LOCAL_SAFETY_PANEL` |
| `11` | `DIRECT::DEXAMETHASONE::CD22` | `ADVERSE_SIGNAL_RNA_DOWN` | `LOW` | `NALM6`/`REH-GCR` down; `NOT_IN_PHASE14_RISK_TABLE` |

- **Normal-tissue and copy-number context (`reports/phase29/phase29_cohort_safety_context.csv`):** Tracks GTEx v8 non-lymphoid expression (`>= 10` TPM tissue counts), HPA tissue specificity/nTPM, and DepMap 24Q4 B-ALL copy number (`CD19`, `CD22`, `MS4A1`, `CD276` covered; `CD33` marked `MISSING_FROM_LOCAL_SAFETY_PANEL` in Phase 29).
- **Read-only Phase 35 supplemental layer (`reports/phase35/`):** Adds official GTEx v8 (`162` rows = `3 × 54` tissues, `51` non-lymphoid evaluated), HPA JSON (`10` rows; fetched `2026-12-25`, version tag not embedded in per-gene JSON), and DepMap 24Q4 CN (`3` rows across `1,607` cell lines / `220` lymphoid / `33` B-ALL) for **`CD33`**, **`CD38`**, and **`GPNMB`**. Impact on Phase 29 scores: **`NONE`**.

---

## Stage 8 — Prospective Experimental Validation Handoff

- **Protocol & Go/No-Go specification:** `reports/phase36/` defines prospective wet-lab Gates **`G1`–`G6`** across `KOPN-8`, `NALM6`, `REH`, and `SEM` (primary hypotheses: `Panobinostat -> CD22` and `Panobinostat -> MS4A1`), strictly separating `Tier A` RNA, `Tier B` calibrated surface-protein flow (`MESF`, `gMFI`, `%+`, `FSC-A`-normalized), and `Tier D` post-washout CAR-T cytotoxicity.
- **Ingestion & bulk RNA-seq adapters (zero fabricated results):**
  - `src/pipeline/phase37/runner.py` (`run_phase37_pipeline`, `load_phase37_dashboard_state`) awaits real wet-lab CSVs (`AWAITING_REAL_EXPERIMENTAL_DATA`).
  - `src/pipeline/phase38/deseq2_adapter.py` (`validate_bulk_rnaseq_inputs`, `run_bulk_rnaseq_deseq2`) and `src/pipeline/phase38/upload_workflow.py` (`stage_and_validate_uploads`, `execute_confirmed_upload_analysis`) enforce raw integer counts, minimum `n >= 3` biological replicates in standard mode, explicit provenance confirmation, and safe non-executable file extensions (`AWAITING_REAL_BULK_RNASEQ_DATA`).
