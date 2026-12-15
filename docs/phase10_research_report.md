# Phase 10 Research Report — Live Cloud Execution Preflight, CellGemma Feasibility Validation & Research Decision

## Executive Verification Summary

- **Project:** CellGemma-Powered Antigen Control Map: A Six-Pillar Computational Framework for Discovering Antigen-Restoration Mechanisms and Drug Candidates in CAR-T Resistance
- **Repository:** `https://github.com/venkatesh-window/antigenControlMap`
- **Baseline Pre-Phase 10 Commit:** `0dbe83878c9d43a87830c25ec794639f7416d650`
- **Budget:** ₹0
- **Core Answer:** Upstream verification confirms the exact pinned `google/cellgemma-e4b` (`6212145e0131d3744171739ea5232afc6aaa7c76`) architecture requires **`9.071 GiB` (`~9.74 GB` SI)** static 4-bit NF4 VRAM (because **`6.999 GiB`**, spanning `1.346 GiB` `embed_tokens` + `5.652 GiB` `embed_tokens_per_layer` + norms, stays unquantized) plus **`~3.1 GiB`** generation/KV headroom (`~12.2 GiB` peak). Locally, zero CUDA GPUs or `transformers` exist, so live weight download and GPU execution were safely blocked at preflight (**Outcome C: `OUTCOME_C_CLOUD_HARDWARE_OR_EXECUTION_DEFERRED`**) without fabricating predictions (`0/13` executed, all prediction fields `NaN`). Zero-download preflight and single-load free Colab/Kaggle execution notebooks are ready for manual execution in the user's cloud account.

---

## 1. Implementation Status
- **`phase10_upstream_audit_and_preflight`:** `tested_locally` — live Hugging Face inspection (`config.json`, `generation_config.json`, `tokenizer_config.json`, `model.safetensors.index.json`, and 3 safetensors headers via byte-range requests; zero shards downloaded), verified `GSE153670` compact cloud baseline (`config/ball_primary_baseline_gse153670.json`), Kaggle `/tmp` scratch cache guard (`src/cloud/cloud_storage.py`), and `src/cellgemma/upstream_audit.py`.
- **`phase10_cloud_notebooks_and_ingestion`:** `implemented` (`tested_locally` via syntax/unit tests) — standalone zero-download preflight notebook (`notebooks/phase10_preflight.ipynb`), unified Colab/Kaggle single-load execution notebook (`notebooks/phase10_cloud_execution.ipynb`), identical-failure retry guard + latency/error trace capture (`src/cellgemma/model_loader.py`), strict ZIP/CSV ingestion validation (`validate_and_ingest_phase10_cloud_results`), Three-Outcome decision engine (`src/pillars/phase10_execution.py`), and Streamlit page (`dashboard/pages/phase10_feasibility_page.py`).
- **`cellgemma_live_cloud_inference`:** `deferred` (awaiting user manual execution on Google Colab Free `T4 GPU` or Kaggle Notebooks Free `GPU T4 x2`).
- **`independent_ball_validation_and_tradeoffs`:** `independently_validated` on public GEO/DepMap/CCLE/AbSeq cohorts (`not_executed` for CellGemma-to-cohort pairing while 0 cloud rows exist).
- **`wet_lab_surface_restoration_and_cart_killing`:** `not_executed`.

## 2. Cloud Platform Actually Used
- **Current Verified Execution Host:** `local_cpu_or_workstation` (`Windows-11-10.0.26300-SP0`, Python `3.12.10`, `12` CPU cores, `15.64 GB` total RAM, `186.5 GB` free disk).
- **Remote Colab/Kaggle Account Execution:** `not_executed` / `deferred` (Antigravity does not have authenticated access to personal Google Colab or Kaggle accounts).

## 3. GPU Model and VRAM
- **Current Host GPU:** `None` (`cuda_available = false`, `gpu_count = 0`, `gpu_vram_gb = null`).
- **Target Free Cloud GPUs Verified Against Upstream Footprint:**
  - Google Colab Free `T4` (`SM 7.5`, `15.0 GiB` total VRAM, lacks native BF16 -> requires explicit `torch.float16` + 4-bit NF4 + `device_map={"": 0}`).
  - Kaggle Notebooks Free `GPU T4 x2` (`30.0 GiB` combined VRAM across 2 `SM 7.5` GPUs -> preferred multi-GPU 4-bit `device_map="auto"` target; **avoid** `GPU P100` `SM 6.0`).

## 4. Model Download Status
- **Status:** `not_executed` (`weights_downloaded = false`). Zero of the three shards (`15,461,062,740` bytes / `14.399 GiB` / `15.461 GB`) were downloaded locally. Only public Hugging Face JSON metadata and tensor headers were verified (`pinned_revision_verified_live = true` @ `6212145e0131d3744171739ea5232afc6aaa7c76`).

## 5. Model Loading Status
- **Status:** `not_executed` (`model_loaded = false`, blocked cleanly by preflight verdict `BLOCKED_LOCAL_CPU_NO_GPU`: no CUDA GPU and `transformers` not installed locally).
- **Verified Upstream Architecture Requirements:** `Gemma4ForCausalLM`, `model_type = "gemma4_text"`, `42` layers (`35` `sliding_window=512` + `7` `full_attention` `head_dim=512`, `num_key_value_heads=2`, `num_kv_shared_layers=18`), `vocab_size = 282,240`, `hidden_size = 2560`, `hidden_size_per_layer_input = 256`, `tie_word_embeddings = true`, requires `transformers >= 5.18.0`, Stage 1 sampling `do_sample=True, temperature=0.7, max_new_tokens=8192, top_k=1000`, Stage 2 `ExpressionDecoder(input_dim=12, hidden_dims=[32,32,32])`.

## 6. Pilot A Results (`CRISPR_KD_ZNF143_jurkat`)
- **Execution Status:** `deferred` / `skipped_hardware` (0 cloud runs performed).
- **Biological Context & Visibility:** Out-of-context T-ALL (`jurkat`) decoder for B-ALL; `CD19` naturally visible at Source rank `#325` inside `GSE153670_PreCART19_BM_RAW` (`top_k=1000`). Stage 1 emitted targets = `NONE`, residual/fallback predictions = `NaN` (`reports/phase10/phase10_cellgemma_predictions.csv`).

## 7. Pilot B Results (`DRUG_Panobinostat_tahoe`)
- **Execution Status:** `deferred` / `skipped_hardware` (0 cloud runs performed).
- **Biological Context & Visibility:** Out-of-context solid-tumor (`tahoe`, 0 B-ALL lines) decoder for B-ALL; `CD19` naturally visible at Source rank `#356` inside `GSE153670_PreCART19_BM_RAW` (`top_k=1000`). Stage 1 emitted targets = `NONE`, residual/fallback predictions = `NaN`.

## 8. Number of Genuine Perturbations Executed
- **`0 / 13`** perturbations executed (`pilot_gate` decision: `NO_GO_STOP_AT_PILOT`, criteria 5 and 6 passed locally; criteria 1, 2, 3, 4, and 7 blocked on local CPU).

## 9. Number of Residual Predictions
- **`0`** `genuine_stage1_residual_prediction` rows. All `78` planned Perturbation x Antigen rows (`13 x 6`) retain `NaN` cleanly (`skipped_hardware`).

## 10. Number of Mean-Global Fallback Outputs
- **`0`** `mean_global_fallback_only` rows locally (`0` executed runs; fallback-only tracking verified against synthetic unit fixtures only in isolated `tmp_path`).

## 11. Independent Validation Status (`independently_validated` cohorts; CellGemma pairing `not_executed`)
- All 10 validation rows across `strict_genuine_residual_only` and `full_output_including_fallback` against `GSE191007` (`ZNF143` `-1.6928`, `NUDT21` `+0.6919`, `n=3`), `GSE78234` (`Panobinostat` `-0.0970`, `n=3`), and `GSE212591` (`Decitabine` `+0.2193`, `5-Azacytidine` `+0.0820`, `n=6`) carry `evaluation_status = "not_executed"` and `NaN` correlation/error metrics (`reports/phase10/phase10_prediction_validation.csv`).

## 12. Six-Antigen Trade-Offs (`independently_validated`)
- Evaluated across `CD19`, `CD22`, `MS4A1`, `CD79A`, `CD72`, and `CD276` (`reports/phase10/phase10_six_antigen_tradeoffs.csv` and `reports/phase10/phase10_antigen_evidence_matrix.csv`):
  - `GSE221273` (`MALT1 MI-2`, `n=12` B-ALL lines): `COLLATERAL_ESCAPE_RISK` — statistically significant reductions in `CD22` (`-0.2450`, FDR `0.0267`), `MS4A1` (`-0.3751`, FDR `0.0073`), `CD79A` (`-0.1736`, FDR `0.0284`), and `CD72` (`-0.5071`, FDR `0.0117`) without `CD19` rescue (`-0.0264`).
  - `GSE212591` (`Decitabine`, `n=6`): `CHECKPOINT_CD276_INDUCTION_RISK` (`+1.3024`, FDR `0.1128`) without significant `CD19` rescue (`+0.2193`, FDR `0.2470`).
  - Level 1 RNA vs Level 2 CCLE Total Lysate (`CD19` `n=54` `rho=0.6667`, `CD22` `n=170` `rho=0.8947`) vs Level 3 Surface (`PXD016800` `n=27`; paired CITE-seq/AbSeq `GSE302493` `n=42,999` cells: `rho=0.125` `CD19`, `rho=0.0113` `CD22`) confirm Level 1 RNA does not prove Level 3 surface restoration (`drug_induced_surface_restoration_proven = False`).

## 13. Updated Six-Pillar Ranking (`independently_validated` baseline preserved)
With zero executed CellGemma residual outputs and zero new wet-lab surface assays, Phase 10 preserves the Phase 8/9 candidate ranking unchanged under the `<= 0.70` surface-evidence ceiling (`surface_protein_restoration_proven = False`):
1. `PAX5` — `0.6926`
2. `EBF1` — `0.6251`
3. `BTK` — `0.5788`
4. `ZNF143` — `0.5494`
5. `PRDX1` — `0.5058`
6. `IKZF1` — `0.5043`

## 14. Resource Consumption
- Local Phase 10 preflight & conventional pipeline execution: `~40s` CPU wall time, `~330 KB` compact `GSE153670` baseline lookup (`config/ball_primary_baseline_gse153670.json`), `0` GPU VRAM, `0` bytes model weights downloaded.

## 15. Technical Failures & Guardrails
- No unexpected pipeline crashes locally; local preflight cleanly recorded `"Hardware gate blocked GPU inference: CUDA GPU unavailable; transformers not installed"` in `reports/phase10/phase10_error_log.json`.
- Fixed four real cloud failure risks identified during upstream audit:
  1. Kaggle `/tmp/hf_models_cache` fallback so 15.46 GB shards do not overflow `/kaggle/working`'s 19.5 GiB disk quota.
  2. Eliminated double model loading between smoke check and pipeline execution.
  3. Eliminated redundant 500 MB Phase 2 re-download in cloud VMs via verified `config/ball_primary_baseline_gse153670.json`.
  4. Added identical-failure fingerprint locking in `load_cellgemma_stage1_model` so cloud retries never re-download shards after an identical OOM/compatibility error.

## 16. Scientific Limitations
1. No B-ALL-specific CellGemma decoder exists; `jurkat` (T-ALL) and `tahoe` (solid tumor) predictions cannot validate B-ALL mechanisms directly.
2. Unquantized embeddings (`1.346 GiB`) and Per-Layer Embeddings (`5.652 GiB` PLE) impose a fixed **`6.999 GiB` unquantized baseline** in default 4-bit `BitsAndBytesConfig`, leaving modest headroom (`~2.8 GiB` above static `9.071 GiB` + KV cache) on single 15.0 GiB Colab T4 GPUs.
3. Secondary targets `MS4A1`, `CD72`, and `CD276` rank outside the fixed `top_k=1000` Source prompt in `GSE153670_PreCART19_BM_RAW`.
4. Paired AbSeq evidence confirms RNA-to-surface correlation for `CD19` is weak (`rho = 0.125`), and wet-lab validation remains `not_executed`.

## 17. Final CellGemma Feasibility Decision
- **Official Decision Code:** **`OUTCOME_C_CLOUD_HARDWARE_OR_EXECUTION_DEFERRED`** (`cloud_execution_status = "deferred"`).
- **Verified Answer to Core Question:**
  - *Is the computational architecture verified?* **Yes (`tested_locally`)**: exact `google/cellgemma-e4b` safetensors breakdown (`9.071 GiB` static 4-bit NF4, native `float16` on SM 7.5), single-load Pilot GO/NO-GO Gate, ZIP/CSV ingestion validation, and Three-Outcome decision logic are all verified and reproducible.
  - *Did live free cloud GPU execution happen here?* **No (`deferred` / `0/13` executed)**: no CUDA GPU is attached locally and personal Colab/Kaggle runtimes require manual launch by the researcher.
- **How to Execute Manually on Free Cloud (Zero Cost):**
  1. First run [notebooks/phase10_preflight.ipynb](../notebooks/phase10_preflight.ipynb) on Google Colab Free (`T4 GPU`) or Kaggle Free (`GPU T4 x2`) to verify VRAM/disk/NF4 compatibility in ~30s **with zero 15.46 GB weight downloads**.
  2. Only if preflight reports `"preflight_feasible": true`, run [notebooks/phase10_cloud_execution.ipynb](../notebooks/phase10_cloud_execution.ipynb). Download the generated `phase10_reports_bundle.zip`.
  3. Run locally to verify, ingest, re-evaluate Outcome A/B/C, and update reports/dashboard cleanly:
     ```bash
     python -m src.pillars.phase10_execution --ingest-bundle path/to/phase10_reports_bundle.zip
     ```
