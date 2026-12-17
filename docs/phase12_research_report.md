# Phase 12 Research Report — CellGemma Cloud Inference Recovery, Execution & Prediction Validation

## 1. Repository & Previous-Phase Audit (`tested_locally`)

- **Repository & Branch:** `https://github.com/venkatesh-window/antigenControlMap` (`main`)
- **Pre-Phase 12 HEAD & `origin/main` Commit:** `ac7dd0731a02d4668311c82e9edfac1c207ae9cb` (`feat: implement phase10 cloud execution and feasibility validation`)
- **Phase 11 Audit Finding:** **No Phase 11 commit, evidence ledger, or Phase 11 reproducibility report exists in Git history or repository files** (`phase11_implemented = false` verified in [phase12_previous_phase_audit.json](../reports/phase12/phase12_previous_phase_audit.json)). All Phases 0–10 components (`src/cellgemma/upstream_audit.py`, `notebooks/phase10_*.ipynb`, `src/cellgemma/model_loader.py`, `src/cellgemma/target_visibility.py`, `config/ball_primary_baseline_gse153670.json`, and `src/pillars/phase10_execution.py`) were verified intact and preserved without modification to historical outputs.

## 2. Cloud Availability, Hardware Preflight & Model Loading Recovery (`implemented`, `tested_locally`)

- **Pinned Target Model:** `google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76` (`Gemma4ForCausalLM`, `gemma4_text`, requires `transformers >= 5.18.0`, exact shard total `15,461,062,740` B = `14.399 GiB` / `15.461 GB`, unquantized `embed_tokens` + `embed_tokens_per_layer` + norms = `6.999 GiB`, estimated 4-bit NF4 static footprint = `9.071 GiB`, estimated peak with KV cache = `12.2 GiB`).
- **Phase 12 Recovery Enhancements:**
  1. Added `torch.cuda.mem_get_info` per-GPU and summed `free_gpu_vram_gb` telemetry to [cloud_runtime.py](../src/cloud/cloud_runtime.py), [upstream_audit.py](../src/cellgemma/upstream_audit.py), and `model_loader.py` pre/post load snapshots (`vram_consumed_gb`).
  2. Separated standalone `huggingface_hub.snapshot_download` timing (`download_duration_seconds`) from PyTorch `AutoModelForCausalLM.from_pretrained` timing (`model_load_duration_seconds`) in [model_loader.py](../src/cellgemma/model_loader.py) while retaining identical-failure retry locking (`phase12_model_load_error_log.json`).
  3. Enriched per-task telemetry (`runtime_seconds`, `perturbation_spec_preview`, `baseline_antigen_expression`, `stage1_raw_output_chars`) in [inference_engine.py](../src/cellgemma/inference_engine.py).
  4. Added dedicated recovery notebooks [notebooks/phase12_preflight.ipynb](../notebooks/phase12_preflight.ipynb) and [notebooks/phase12_cloud_execution.ipynb](../notebooks/phase12_cloud_execution.ipynb) targeting free Colab (`T4 GPU`, `SM 7.5`, native `float16`) and Kaggle (`GPU T4 x2`, `/tmp/hf_models_cache`).
- **Actual Host Audit (`reports/phase12/phase12_hardware_report.json`):** `local_cpu_or_workstation` (`Windows-11-10.0.26300-SP0`, `12` CPUs, `15.64 GB` total RAM, `cuda_available = false`, `gpu_count = 0`, `transformers = null`). Weights were **not** downloaded locally (`weights_downloaded = false`, `model_loaded = false`, `download_duration_seconds = null`, `model_load_duration_seconds = null`).

## 3. Pilot A, Pilot B, 7-Criterion GO/NO-GO Gate & Conditional Screen

- **Pilot A (`CRISPR_KD_ZNF143_jurkat`):** `deferred` / `skipped_hardware` (`0` cloud runs locally; `CD19` naturally visible at Source rank `#325` inside `GSE153670_PreCART19_BM_RAW`; explicitly labelled out-of-context T-ALL decoder for B-ALL).
- **Pilot B (`DRUG_Panobinostat_tahoe`):** `deferred` / `skipped_hardware` (`0` cloud runs locally; `CD19` naturally visible at Source rank `#356` inside `GSE153670_PreCART19_BM_RAW`; explicitly labelled out-of-context solid-tumor decoder for B-ALL).
- **Strict Pilot Gate (`reports/phase12/phase12_pilot_gate.json`):** `decision = "NO_GO_STOP_AT_PILOT"`, `passed = false` (blocked cleanly at hardware check without downloading shards or manufacturing results).
- **Conditional 11-Perturbation Screen (`NUDT21`, `PAX5`, `SRSF3`, `SPPL3`, `EBF1`, `Decitabine`, `5-Azacytidine`, `Tucidinostat`, `Belinostat`, `Tirabrutinib`, `Fostamatinib`):** All 13 perturbations x 6 antigens (`78` rows) preserved strictly as `skipped_hardware` with `predicted_expression = NaN` and `predicted_log2_fc = NaN` (`reports/phase12/phase12_predictions.csv`).

## 4. Prediction Validation & Research Decision (`OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE`)

- **Integrity Checks (`reports/phase12/phase12_validation_report.md`):** Verified revision pin (`6212145e0131d3744171739ea5232afc6aaa7c76`), valid 13 perturbation x 6 antigen keys, zero duplicate rows, valid status taxonomy, and strict `NaN` preservation.
- **Biological Context & Surface Boundary:** `b_all_context_compatible = false`, `independent_validation_claim_allowed = false`, `surface_restoration_claim_allowed = false`. Matching RNA direction in unrelated cell lines (`jurkat` / `tahoe`) cannot validate B-ALL mechanisms or surface CD19 protein expression.
- **Official Five-Outcome Decision (`reports/phase12/phase12_execution_status.json`):**
  - Selected Outcome: **`OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE`** (`cloud_execution_status = "deferred"`).
  - Supported Outcomes Engine: distinguishes `OUTCOME_A_GENUINE_CELLGEMMA_INFERENCE_COMPLETED`, `OUTCOME_B_MODEL_LOADED_BUT_NO_GENUINE_TARGET_RESIDUAL`, `OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE`, `OUTCOME_D_MODEL_OR_ADAPTER_INCOMPATIBLE`, and `OUTCOME_E_PILOT_EXECUTION_FAILED`.

## 5. Status Separation & Zero-Budget Execution Steps

- **Implemented:** Phase 12 recovery preflight, dual download/load timer, five-outcome decision engine, validation checks, ZIP ingestion (`--ingest-bundle`), notebooks, and Streamlit view (`dashboard/pages/phase12_cloud_execution_page.py`).
- **Locally Tested:** Full Phase 0–12 `pytest` verification and offline pipeline run (`python -m src.pillars.phase12_execution --no-execute-model`).
- **Cloud Executed:** `None` (`0/13` perturbations executed on GPU; pending manual Colab/Kaggle run by user).
- **Independently Validated (Conventional Public B-ALL Cohorts):** `GSE191007`, `GSE78234`, `GSE212591`, `GSE221273`, `GSE153670`, and `GSE302493` baseline analyses remain preserved from Phases 3–10; CellGemma-to-cohort pairing remains `not_executed`.
- **Experimentally Validated (Wet Lab):** `not_executed`. Total budget remains INR 0.

### Manual Cloud Recovery Runbook (Free Google Colab `T4` / Kaggle `T4 x2`)
1. Run [notebooks/phase12_preflight.ipynb](../notebooks/phase12_preflight.ipynb) first (`0 GB` weight download) to confirm free VRAM (`mem_get_info`), `transformers >= 5.18.0`, tiny BitsAndBytes NF4 sanity check, and ephemeral disk (`>= 22 GB`).
2. Run [notebooks/phase12_cloud_execution.ipynb](../notebooks/phase12_cloud_execution.ipynb) ONLY if preflight passes. Download `reports/phase12/phase12_reports_bundle.zip`.
3. Import and validate the downloaded cloud bundle locally:
   ```bash
   python -m src.pillars.phase12_execution --ingest-bundle path/to/phase12_reports_bundle.zip
   ```
