# Phase 9 Research Report — Live CellGemma Inference Readiness, Controlled Pilot Gate, and B-ALL Antigen-Restoration Validation

- **Project:** CellGemma-Powered Antigen Control Map: A Six-Pillar Computational Framework for Discovering Antigen-Restoration Mechanisms and Drug Candidates in CAR-T Resistance
- **Repository:** `https://github.com/venkatesh-window/antigenControlMap` (`main`, pre-Phase 9 commit `b5a90789153f399e48e9beb49880447db21b6e9c`)
- **Total Budget:** ₹0 (free open-source tools, public GEO/DepMap/CCLE/PXD016800 datasets, Google Colab Free / Kaggle Notebooks Free)
- **Overall Phase 9 Cloud Execution Status:** `deferred` (local workstation lacks CUDA GPU and `transformers`; `0/13` perturbations executed locally; `NaN` preserved strictly without fabrication)

## 1. Status Classification Key

Every claim and module in Phase 9 is labelled under seven mutually exclusive statuses:
1. `implemented` — source modules, pilot gate, validation, ranking, cloud notebooks, and Streamlit views are written.
2. `tested_locally` — verified locally on CPU via offline Phase 9 pipeline execution and `pytest`.
3. `executed_in_cloud` — genuine CellGemma GPU inference completed on Colab/Kaggle. **Current status: `0/13` (`deferred`).**
4. `independently_validated` — comparative validation against independent B-ALL cohorts when paired outputs exist. **Local cohort benchmarks complete; CellGemma-vs-cohort pairing `not_executed`.**
5. `experimentally_validated` — laboratory flow cytometry / CAR-T killing proof. **Current status: `not_executed`.**
6. `deferred` — pending manual user execution on free Google Colab T4 or Kaggle T4 x2.
7. `not_executed` — no model weights downloaded locally and no wet-lab assays conducted.

## 2. Pre-Cloud Technical Audit & Free-Tier Stability Fixes (`implemented`, `tested_locally`)

Auditing Phase 0–8 cloud infrastructure uncovered and resolved five practical failure modes before free-tier GPU execution:
1. **Google Drive Quota Protection (`src/cloud/cloud_storage.py`):** Redirected `models_dir` to ephemeral local VM disk (`/content/hf_models_cache` on Colab; `/kaggle/tmp/hf_models_cache` on Kaggle) while keeping lightweight checkpoints and Phase 9 reports synchronized to persistent Drive/working storage. This avoids overflowing the 15 GB free Google Drive quota with `15.46 GB` Hugging Face shards.
2. **Turing T4 (`SM 7.5`) BF16 Emulation Fix (`src/cloud/cloud_runtime.py`, `src/cellgemma/model_loader.py`):** Restricted native BF16 detection to Ampere+ GPUs (`compute capability >= 8`, `is_bf16_supported(including_emulation=False)`) so T4 runtime loads explicitly use hardware-native `torch.float16` for unquantized Embeddings/PLE tables paired with 4-bit NF4 linear layers.
3. **Multi-GPU VRAM Accounting (`src/cloud/cloud_runtime.py`, `src/cellgemma/model_loader.py`):** Summed memory across `torch.cuda.device_count()` so Kaggle `T4 x2` (~30 GB combined VRAM across 2 GPUs) passes resource auditing cleanly.
4. **Single-Load Pilot-to-Suite Reuse & Deterministic Cleanup (`src/cellgemma/inference_engine.py`, `src/cellgemma/model_loader.py`):** Kept the 4-bit loaded model resident from Pilot A/B directly into remaining perturbations if the 7-criterion gate passes, avoiding duplicate load latency/OOM, with explicit `finally: del ...; gc.collect(); torch.cuda.empty_cache()`.
5. **Dual-Track Prediction Classification (`src/cellgemma/inference_engine.py`):** Enforced strict labeling between `genuine_stage1_residual_prediction` (target emitted in Stage 1 DEG tokens) and `mean_global_fallback_only` (Stage 2 ExpressionDecoder global prior only), plus idempotent CSV ingestion (`--ingest-predictions` / `reports/phase9/cloud_imports/phase9_cellgemma_predictions.csv`).

## 3. Target Visibility, Model Compatibility & Decoder Mismatch (`tested_locally`, `independently_validated`)

- **Model & Revision:** `google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76` (`Gemma4ForCausalLM`, `model_type=gemma4_text`, `282,240` vocabulary, `42` layers, `hidden_size=2560`, requires `transformers >= 5.18.0`).
- **Primary B-ALL Baseline (`top_k=1000`):** `GSE153670_PreCART19_BM_RAW` (Primary Pre-CART19 B-ALL bone marrow blasts, `n=27`) places `CD19` naturally at Source rank `#325` (`jurkat`) and `#356` (`tahoe`), alongside `CD22` (`#467` / `#373`) and `CD79A` (`#587` / `#551`), without altering Google's official `top_k=1000` cutoff. Secondary targets `MS4A1`, `CD72`, and `CD276` rank outside `#1000` in this baseline (`#1945`, `#2285`, `#13050` in `jurkat`).
- **Decoder Biological Context (`phase9_decoder_compatibility.json`):** Live Hugging Face inspection confirmed 13 upstream decoders (`dong`, `emeraldbay`, `hepg2`, `jurkat`, `k562`, `l1000`, `norman`, `parse`, `rpe1`, `sciplex`, `tahoe`, `tisch`, `vcc`) and `b_all_decoder_exists = false`. Both Pilot A (`jurkat`: T-ALL leukemic cell line, 18,238 genes) and Pilot B (`tahoe`: solid-tumor cell lines, 0 B-ALL lines, 19,720 genes) are explicitly flagged `is_out_of_context_for_ball = True`.

## 4. Controlled Pilot Gate & Local CPU Outcome (`deferred` / `not_executed`)

Local pipeline execution (`python -m src.pillars.phase9_execution --no-execute-model`) recorded:
- **Hardware:** `local_cpu_or_workstation`, `cuda_available = False`, `system_ram_total_gb = 15.64`, `transformers = null`.
- **Weights Downloaded / Model Loaded:** `False` / `False`.
- **Pilot GO/NO-GO Gate Decision:** `NO_GO_STOP_AT_PILOT` (`skipped_hardware`; failed criteria: `1_model_loaded_successfully`, `2_both_pilots_completed`, `3_stage1_stage2_outputs_parsed`, `4_all_predictions_finite`, `7_vram_within_free_tier_limit`; criteria `5` and `6` passed).
- **Predictions (`phase9_cellgemma_predictions.csv`):** `0/13` perturbations executed (`78/78` Perturbation x Antigen rows recorded as `skipped_hardware` with numeric predictions preserved as `NaN`; `0` genuine Stage 1 residual rows; `0` mean-global fallback rows).

## 5. Dual-Track Independent B-ALL Validation & Six-Antigen Trade-Offs (`independently_validated` for cohorts; `not_executed` for CellGemma pairing)

- **Dual-Track Validation (`reports/phase9/phase9_prediction_validation.csv`):** Validation separates `strict_genuine_residual_only` from `full_output_including_fallback` across `GSE191007` (`sgZNF143` LFC `-1.6928`, `sgNUDT21` `+0.6919`, `n=3`), `GSE78234` (`Panobinostat` `-0.0970`, `n=3`), and `GSE212591` (`Decitabine` `+0.2193`, `5-Azacytidine` `+0.0820`, `n=6`). Because `0` perturbations ran locally, all `10` rows remain `evaluation_status = not_executed` with `spearman_r = NaN`, `pearson_r = NaN`, `mae = NaN`, `rmse = NaN`.
- **Three-Level Evidence Matrix (`reports/phase9/phase9_antigen_evidence_matrix.csv`):** Keeps Level 1 RNA, Level 2 CCLE total lysate (`CD19` `n=54`, RNA-vs-total `rho=0.6667`; `CD22` `n=170`, `rho=0.8947`), and Level 3 surface proteomics (`PXD016800` `n=27` for `CD19`/`CD22`; paired CITE-seq/AbSeq `n=42,999` cells showing weak RNA-to-surface concordance `rho=0.1250` for `CD19` and `rho=0.0113` for `CD22`) strictly isolated.
- **Six-Antigen Trade-offs (`reports/phase9/phase9_six_antigen_tradeoffs.csv`):** `GSE221273` (`MALT1 MI-2`, `n=12`) exhibits collateral loss across `CD22` (`-0.2450`, FDR `0.0267`), `MS4A1` (`-0.3751`, FDR `0.0073`), `CD79A` (`-0.1736`, FDR `0.0284`), and `CD72` (`-0.5071`, FDR `0.0117`) without `CD19` rescue (`-0.0264`); `GSE212591` `Decitabine` induces immune-checkpoint `CD276` (`+1.3024`, FDR `0.1128`) without significant `CD19` rescue.

## 6. Six-Pillar Ranking & Wet-Lab Validation Boundary

- **Six-Pillar Ranking (`reports/phase9/phase9_six_pillar_comparison.csv`):** With zero new cloud CellGemma evidence and zero new wet-lab surface assays, all 21 Phase 8 scores remain preserved identically:
  1. `PAX5` — `0.6926`
  2. `EBF1` — `0.6251`
  3. `BTK` — `0.5788`
  4. `ZNF143` — `0.5494`
  5. `PRDX1` — `0.5058`
  6. `IKZF1` — `0.5043`
  - Surface-proof cap `<= 0.70` remains enforced and `surface_protein_restoration_proven = False`.
- **Wet-Lab Boundary (`reports/phase9/phase9_wetlab_validation_plan.md`):** Status `not_executed`. Computational RNA signatures do not establish cell-surface `CD19` restoration, CAR-T killing, or clinical safety. See [docs/phase5_validation_protocol.md](phase5_validation_protocol.md) for the prospective flow-cytometry, Western blot, and CAR-T co-culture SOP.

## 7. Manual Free-Cloud Execution Instructions (User Action Required)

Because this local environment has no CUDA GPU and external notebook accounts cannot be accessed directly:
1. Open [notebooks/phase9_colab.ipynb](../notebooks/phase9_colab.ipynb) in Google Colab Free (**Runtime -> Change runtime type -> T4 GPU**) OR [notebooks/phase9_kaggle.ipynb](../notebooks/phase9_kaggle.ipynb) in Kaggle Notebooks Free (**Accelerator: GPU T4 x2**).
2. Run Cells 1–7 to audit VRAM, verify `transformers >= 5.18.0`, set ephemeral weight cache paths (`/content/hf_models_cache` or `/kaggle/tmp/hf_models_cache`), run Pilot A (`CRISPR_KD_ZNF143_jurkat`) & Pilot B (`DRUG_Panobinostat_tahoe`), and enforce the 7-criterion GO/NO-GO Gate before expanding to all 13 perturbations.
3. Download `reports/phase9/phase9_cellgemma_predictions.csv` (or `phase9_reports_bundle.zip`), save the CSV to `reports/phase9/cloud_imports/phase9_cellgemma_predictions.csv`, and run locally:
   `python -m src.pillars.phase9_execution --ingest-predictions reports/phase9/cloud_imports/phase9_cellgemma_predictions.csv`
