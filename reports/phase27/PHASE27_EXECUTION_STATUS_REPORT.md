# Phase 27 Execution Status Report & Corrected Candidate Shortlist

**Audit & Addendum UTC:** `2026-12-22T07:25:38Z`  
**Git HEAD (Unchanged, Zero Commits/Pushes):** `90e655b` (`git diff --stat` empty on all tracked files)  
**Original 36 Manifest Outputs Verified Untouched:** Yes (all `36/36` SHA-256 intact; all updates written as additive files)  
**Total Budget:** INR 0

---

## 1. Exact Stage-by-Stage Execution Status

| Component | Actual Status | Key Verified Metrics | Source / Evidence |
|---|---|---|---|
| **Stage A** (`GSE214319` raw counts + QC) | **`COMPLETED_VERIFIED`** | `39,376` genes x `18` samples (`12/12` B-ALL lines, `6/9` healthy BM; `healthy2` absent from NCBI); `Spearman rho=0.8993-0.9031` vs author VST | `stage_a_summary.json` |
| **Stage B** (`GSE214319` `PyDESeq2 0.7.0`) | **`COMPLETED_VERIFIED`** | `3` separate cell lines x `4` fits (`primary` + `strict_20` + `loose_1` + `disp_fit_mean`); `REH-WT` `disp_fit_mean` `967->5` (`Jaccard=0.0041`) | `stage_b_summary.json` |
| **Stage C** (`NALM6` CROP-seq + pathways) | **`COMPLETED_VERIFIED`** | `17/17` `noNK` targets (`0` NK cells, `1` pooled lane); `672` pathway rows; `52` NALM6 FDR `<0.05` (`50` `RFXAP_down`, `2` `CMIP_up`); `63` overlap `>=2`; `28` derived targets | `stage_c_summary.json`, `PHASE27_CROPSEQ_PATHWAY_REPORT.md` |
| **Stage D** (Dynamic ChEMBL target->compound) | **`COMPLETED_VERIFIED`** | `14/28` targets in ChEMBL, `254` bioactivities, `61` MoAs, `70` compounds (zero hardcoded IDs) | `stage_d_summary.json` |
| **Stage D Addendum** (Cohort drugs ChEMBL link) | **`COMPLETED_VERIFIED`** | Dynamically resolved `5/6` public drug-RNA cohort compounds by name (zero hardcoded IDs) | `phase27_cohort_chembl_evidence.csv` |
| **Stage E** (Evidence integration & ranking) | **`COMPLETED_VERIFIED`** | `76` candidates x `5` antigens = `380` pairs; ceiling `0.70`; `HIGH=0` | `stage_e_summary.json` |
| **Stage E Addendum** (Audit bug-fixes + ChEMBL join) | **`COMPLETED_VERIFIED`** | Fixed `CD33` `NOT_MEASURED` mapping (`GSE212591`/`GSE221273`/`GSE34880`), downgraded `Decitabine->CD276` to `LOW` (unverified Phase 19 FDR + checkpoint warning), linked dynamic cohort ChEMBL IDs | `phase27_final_shortlist_corrected.csv` |
| **Unified Antigen Evidence Table** | **`COMPLETED_VERIFIED`** | `174` rows across RNA-seq counts, microarray RMA, RSEM/DESeq2, scRNA CROP-seq, Phase 19 reused drugs, and baseline AbSeq surface protein (strictly non-pooled) | `phase27_antigen_restoration_evidence_table.csv` |
| **Figures (`6` PNGs, 300 DPI)** | **`COMPLETED_VERIFIED`** | `fig1`–`fig6` generated and visually inspected | `reports/phase27/figures/` |
| **CellGemma Stage 1 Perturbation Inference** | **`NOT_EXECUTED`** | `0` predictions; `cellgemma_score=0.00`; `0/13` official decoders match B-ALL | `stage_e_cellgemma_status.json` |
| **Consolidated Kaggle Notebook** | **`READY_FOR_EXTERNAL_EXECUTION`** | Single "Run All" notebook created; **not yet executed on Kaggle GPU** | `notebooks/phase27_kaggle_cellgemma_end_to_end.ipynb` |
| **Wet-Lab Surface-Protein Validation** | **`NOT_YET_PERFORMED`** | Zero post-treatment flow cytometry / AbSeq measurements exist | Phase 20 blueprint |

*(Note: `reports/phase27/logs/pipeline.log` retains the historical 2026-12-21 `plots.py` `TypeError` from before the 1-line fix; the subsequent re-run logged `0` errors in `plots.log` and passed all `36/36` manifest SHA-256 checks.)*

---

## 2. Dynamic Cohort-Drug ChEMBL Resolution (Addendum — Zero Hardcoded IDs)

| cohort_candidate_name | drug_rna_datasets | chembl_match_type | molecule_chembl_id | pref_name | max_phase | n_mechanisms | n_human_pchembl_activities | best_human_pchembl |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Panobinostat | GSE78234 | exact_name_or_synonym:Panobinostat | CHEMBL483254 | PANOBINOSTAT | 4 | 0 | 25 | 10 |
| Decitabine | GSE212591 | exact_name_or_synonym:Decitabine | CHEMBL1201129 | DECITABINE | 4 | 3 | 2 | 7.52 |
| Dexamethasone | GSE214319 | exact_name_or_synonym:Dexamethasone | CHEMBL384467 | DEXAMETHASONE | 4 | 1 | 25 | 10 |
| Malt1-Mi2 | GSE221273 | NO_EXACT_MATCH_REJECTED_FUZZY:CHEMBL4568735(NVS-MALT1) | NaN | NaN | NaN | 0 | 0 | NaN |
| 5-Azacytidine | GSE212591 | exact_name_or_synonym:Azacitidine | CHEMBL1489 | AZACITIDINE | 4 | 4 | 9 | 6.52 |
| Vorinostat | GSE34880 | exact_name_or_synonym:Vorinostat | CHEMBL98 | VORINOSTAT | 4 | 4 | 25 | 9.75 |


---

## 3. Corrected Final Candidate Shortlist (`phase27_final_shortlist_corrected.csv`)

**Audit-corrected confidence counts:** `{'LOW': 190, 'INSUFFICIENT_EVIDENCE': 184, 'MODERATE': 6}`  
**Audit-corrected role counts:** `{'EXPLORATORY_HYPOTHESIS': 189, 'INSUFFICIENT_DATA': 184, 'ADVERSE_SIGNAL_RNA_DOWN': 4, 'RESTORATION_HYPOTHESIS_RNA_ONLY': 2, 'CHECKPOINT_UP_CAUTION_UNVERIFIED_FDR': 1}`  
**Rows updated by audit addendum:** `30` (`CD33` `NOT_MEASURED` restored; `Decitabine->CD276` downgraded `MODERATE->LOW`; dynamic ChEMBL IDs/MoAs joined).

### All `MODERATE` Confidence Pairs (RNA-Only; `Panobinostat` `RNA_UP` vs Adverse `RNA_DOWN`)
| corrected_rank | candidate_name | molecule_chembl_id | direction_drug_rna | role_classification | target_antigen_display | priority_score_0_to_0_70 | best_pchembl_value | drug_rna_datasets | collateral_flags |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | Panobinostat | CHEMBL483254 | RNA_UP | RESTORATION_HYPOTHESIS_RNA_ONLY | CD22 | 0.21 | 10 | GSE78234 | CD33(GSE78234) |
| 2 | Panobinostat | CHEMBL483254 | RNA_UP | RESTORATION_HYPOTHESIS_RNA_ONLY | CD20/MS4A1 | 0.21 | 10 | GSE78234 | CD33(GSE78234) |
| 3 | Dexamethasone | CHEMBL384467 | RNA_DOWN | ADVERSE_SIGNAL_RNA_DOWN | CD22 | 0 | 10 | GSE214319 | CD19(GSE214319) |
| 4 | Malt1-Mi2 | NaN | RNA_DOWN | ADVERSE_SIGNAL_RNA_DOWN | CD22 | 0 | NaN | GSE221273 | MS4A1(GSE221273);CD276_UP_OR_TREND |
| 5 | Malt1-Mi2 | NaN | RNA_DOWN | ADVERSE_SIGNAL_RNA_DOWN | CD20/MS4A1 | 0 | NaN | GSE221273 | CD22(GSE221273);CD276_UP_OR_TREND |
| 6 | Panobinostat | CHEMBL483254 | RNA_DOWN | ADVERSE_SIGNAL_RNA_DOWN | CD33 | 0 | 10 | GSE78234 | NaN |


### Leading `CD19` Hypotheses (Strictly `LOW` / `INSUFFICIENT_EVIDENCE` — No Confirmed CD19 Restorer)
| corrected_rank | candidate_name | molecule_chembl_id | linked_target_genes | direction_drug_rna | confidence_category | priority_score_0_to_0_70 | best_pchembl_value | drug_rna_datasets |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 8 | CHEMBL1253324 | CHEMBL1253324 | HLA-DRB1 | NOT_TESTED | LOW | 0.19 | 9.22 | NaN |
| 13 | CHEMBL292340 | CHEMBL292340 | HLA-DRB1 | NOT_TESTED | LOW | 0.187 | 8.85 | NaN |
| 18 | CHEMBL79117 | CHEMBL79117 | HLA-DRB1 | NOT_TESTED | LOW | 0.187 | 8.85 | NaN |
| 23 | CHEMBL1253322 | CHEMBL1253322 | HLA-DRB1 | NOT_TESTED | LOW | 0.178 | 8.4 | NaN |
| 28 | CHEMBL1253325 | CHEMBL1253325 | HLA-DRB1 | NOT_TESTED | LOW | 0.178 | 8.4 | NaN |
| 33 | CHEMBL421516 | CHEMBL421516 | HLA-DRB1 | NOT_TESTED | LOW | 0.1756 | 8.28 | NaN |
| 38 | CHEMBL321336 | CHEMBL321336 | MYB | NOT_TESTED | LOW | 0.1712 | 8.06 | NaN |
| 43 | CHEMBL228363 | CHEMBL228363 | MYB | NOT_TESTED | LOW | 0.1708 | 8.04 | NaN |
| 48 | CHEMBL5188413 | CHEMBL5188413 | MYB | NOT_TESTED | LOW | 0.1692 | 7.96 | NaN |
| 53 | CHEMBL5184353 | CHEMBL5184353 | MYB | NOT_TESTED | LOW | 0.167 | 7.85 | NaN |


---

## 4. Tasks Genuinely Requiring External Kaggle Execution or Experimental Validation

### A. External Kaggle Free `GPU T4 x2` Execution (Cannot Run Locally)
Local machine has `torch 2.14.1+cpu`, `cuda_available = False`, `3.8 GiB` free RAM, and no `transformers`/`bitsandbytes`. Upload `kaggle_stage1_bundle.zip` (`12.88 MB`), attach `venkateshgs987/cellgemma-nalm6-cropseq`, and open **`notebooks/phase27_kaggle_cellgemma_end_to_end.ipynb`** (`Accelerator: GPU T4 x2`, `Internet: On`, click **Run All**):
1. Installs dependencies, verifies attached RDS + bundle SHA-256 + GPU preflight.
2. Loads `google/cellgemma-e4b@6212145e0131d3744171739ea5232afc6aaa7c76` once with `dtype=torch.float16`, `low_cpu_mem_usage=True`, and Turing SM `7.5` FP32 overflow patch.
3. Executes **Gate 1 (`JAK1`, `max_new_tokens=256`)** finite-logit smoke test.
4. Only if Gate 1 passes with `0` NaN/Inf logits and valid output, executes **Gate 2** remaining `16` prompts on the same loaded model (`RUN_ALL_17_AFTER_GATE1 = True` toggle at top).
5. Exports `/kaggle/working/phase27_kaggle_cellgemma_outputs.zip`. Download and ingest locally with:
   ```bash
   python -m src.pipeline.phase27_pipeline --stages stage_e,plots,report --cellgemma-bundle <path/to/phase27_stage1_outputs.jsonl>
   ```
   *(Caveat: Even after execution, `0 / 13` official CellGemma `ExpressionDecoder` checkpoints match B-ALL.)*

### B. Experimental Wet-Lab Validation (`NOT_YET_PERFORMED`)
1. Test subtype-specific RNA leads (`Panobinostat` in `KOPN-8` vs `SEM`/`REH`; `5-Azacytidine`/`Decitabine` in `NALM-6`/`REH` monitoring `CD276` checkpoint!) with `n >= 4` independent biological replicates, vehicle controls, viability/apoptosis assays, and **simultaneous RT-qPCR/RNA-seq + flow-cytometry surface MFI & `%+` for `CD19`, `CD22`, `CD20/MS4A1`, `CD33`, and `CD276`**.
2. Repeat `TMEM131L` (`KIAA0922`), `SPPL3`, and `CMIP` knockouts with biological replicates (`n >= 3` independent transductions) + Western/flow confirmation to verify whether `CROPseq_NALM6_noNK` descriptive shifts replicate.
3. Generate or obtain a paired RNA + surface-protein multi-drug B-ALL dataset before assigning `HIGH` confidence to any candidate.

---

## 5. Automated Test Summary

**`133 passed, 1 warning in 156.09s (0:02:36)`** (`10 / 10` Phase 27 tests passed, `0` failed; full details in `PHASE27_AUTOMATED_TEST_REPORT.md`).
