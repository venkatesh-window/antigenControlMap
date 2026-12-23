# Phase 27 — Kaggle Execution Preflight Report

**Audit Date:** `2026-12-22`  
**Notebook Audited:** `notebooks/phase27_kaggle_cellgemma_end_to_end.ipynb` (`31,591` B, SHA-256 `566dac7773cbbca11e5796ca0b72267038aae64198d122b3688dc558cc87a1f6`)  
**Input Bundle Audited:** `kaggle_stage1_bundle.zip` (`12,881,009` B, `72` entries, SHA-256 `b5558a30580c0c9d3282fff869450ea7daa9768a46750f6f0f6e354e5ecba8c4`)  
**Readiness Verdict:** **`READY_FOR_KAGGLE_RUN_ALL`** *(code, imports, hashes, paths, safeguards, and output packaging verified locally; live Kaggle `T4 x2` execution has **NOT** happened yet)*

---

## 1. Preflight Verification Matrix

| Check | Result | Verified Detail |
|---|---|---|
| Notebook JSON & syntax | **PASS** | Valid nbformat `4.5` (`1` markdown + `1` single Run-All code cell); `py_compile` passed; `0` emojis |
| Bundle ZIP integrity & parity | **PASS** | `72` entries; `model_loader.py`, `cloud_runtime.py`, `phase26_stage1_prep.py`, `cloud_config.yaml`, and `nalm6_noNK_stage1_prompts.jsonl` match workspace **byte-for-byte** (`True`) |
| Notebook `src.*` imports vs bundle | **PASS** | Only `src.validation.phase26_stage1_prep` and `src.cellgemma.model_loader` are imported — both exist inside `kaggle_stage1_bundle.zip` (prior `src.validation.phase27` import already removed!) |
| Eager `__init__.py` dependencies | **PASS** | `requirements_kaggle.txt` inside ZIP includes `transformers==5.24.1`, `bitsandbytes==0.51.0`, `accelerate`, `safetensors`, `huggingface_hub`, plus `anndata`, `scanpy`, `python-dotenv`, `pydantic`, `statsmodels`, `PyYAML`, `requests` |
| Input prompts integrity | **PASS** | `17 / 17` unique `CROPseq_NALM6_noNK` targets (`0` NK cells), all pinned to `6212145e0131d3744171739ea5232afc6aaa7c76`; SHA-256 `8242670ab342a44732990daba5a5539f6784a0a0d2db21e8cff17536734a7e01` verified at runtime before model load |
| Attached RDS path handling | **PASS** | Checks `/kaggle/input/datasets/venkateshgs987/cellgemma-nalm6-cropseq/cropseq_nalm6.rds` (`909,186,356` B, SHA-256 `c9cedcba1a47bd0e...`) with automatic fallback search under `/kaggle/input/`; read-only metadata check only (never loads 909 MB into RAM) |
| Bundle discovery (`zip` or auto-unzip) | **PASS** | Handles both `kaggle_stage1_bundle.zip` and Kaggle auto-extracted directory layouts under `/kaggle/input` or `/kaggle/working`, verifying `requirements_kaggle.txt` and `model_loader.py` exist |
| Kaggle `GPU T4 x2` configuration | **PASS** | `load_cellgemma_stage1_model()` detects `gpu_count == 2` (`total_vram ~29.12 GiB`, `cuda_bf16_supported = False` on SM `7.5`), sets `compute_dtype = torch.float16`, `use_4bit = True` (`4bit_nf4_fp16`), `low_cpu_mem_usage = True`, `device_map = "auto"`, applies Turing SM `< 8.0` FP32 MLP/PLE + `lm_head` dtype patch, routes inputs via `resolve_model_input_device(model)`, and verifies finite logits before generation |
| Ephemeral model cache guard | **PASS** | Downloads strictly to `/kaggle/tmp/hf_models_cache`; hard assertion refuses any path inside `/kaggle/working` |
| Gate 1 -> Gate 2 execution flow | **PASS** | Gate 1 runs `JAK1` (`max_new_tokens=256`, `logits_nan_count==0`, `logits_inf_count==0`, non-empty output). Gate 2 runs the remaining `16` prompts on the **same loaded model** (`max_new_tokens=512`, `prompt_seed = 42 + fold_index`, pre-step free-VRAM guard `>= 0.5 GiB`, forward finite-logit check on every prompt) only if Gate 1 passes |
| Fail-closed output validation | **PASS** *(hardened today)* | `validate_output_rows()` enforces exact count (`1` or `17`), unique `library_target_symbol`, pinned `model_id`/`model_revision`, `CROPseq_NALM6_noNK` / `0` NK, `b_all_decoder_matched == False`, `0` NaN/Inf logits, non-empty generation text, non-negative integer counts, and non-empty `wrapped_prompt_sha256`. Any failure flips status to `FAILED_OUTPUT_VALIDATION` / `GATE1_FAILED_STOPPED` and raises |
| Provenance, logs & output ZIP | **PASS** *(hardened today)* | `finally:` always packages `phase27_kaggle_cellgemma_outputs.zip` containing `phase27_stage1_outputs.jsonl`, `phase27_kaggle_run_status.json`, `phase27_kaggle_execution.log`, `phase27_input_prompts_sha256.json`, `phase27_outputs_manifest.json` (SHA-256 of every file), and `cellgemma_load_error.json` if loading fails |
| Internet requirement documented | **PASS** | Explicitly documented in notebook markdown header and `PHASE27_KAGGLE_EXECUTION_GUIDE.md` |
| Stage A-E & prior phases untouched | **PASS** | Zero modifications to Phases 0-26 or Phase 27 Stage A-E outputs (`36/36` manifest hashes preserved) |

---

## 2. Issues Found & Fixed During This Final Preflight (2026-12-22)

1. **Non-fatal Step 7 validation bug fixed:** Previously, `inline_validation_errors` was recorded without failing status or raising. Now `validate_output_rows()` runs after **both** Gate 1 and Gate 2, checks uniqueness/count/empty output/revision/finiteness/provenance, sets `GATE1_FAILED_STOPPED` or `FAILED_OUTPUT_VALIDATION`, and raises.
2. **Per-prompt provenance & independent reproducibility added:** Every record now carries `fold_index`, `alias_applied`, `prompt_seed = 42 + fold_index`, `wrapped_prompt_sha256`, `source_top_k_sha256`, `mean_global_top_k_sha256`, `kg_sentence_sha256`, `logits_checked`, and `min_free_vram_per_gpu_gib`.
3. **Full execution log + output SHA-256 manifest added:** Added `phase27_kaggle_execution.log`, `phase27_input_prompts_sha256.json`, and `phase27_outputs_manifest.json`, and verified `pip install` captures stderr cleanly on failure.
4. **Input discovery & fallback tightened:** Verified `nalm6_noNK_stage1_prompts.jsonl` SHA-256 prefix against `8242670ab342a447`, added `cropseq_nalm6.rds` fallback discovery under `/kaggle/input/`, and required `requirements_kaggle.txt` + `model_loader.py` when detecting an auto-unzipped bundle directory.

---

## 3. Remaining External / Unverified Risk Items (Honest Blockers)

1. **Live Kaggle `T4 x2` multi-GPU `device_map="auto"` behavior is untested locally:** Colab `0a82c40` empirically proved `4bit_nf4_fp16` + FP32 patch on a **single** T4 (`device_map={"": 0}`, `9.03 GiB` consumed, `5.43 GiB` free), whereas `load_cellgemma_stage1_model()` uses `device_map="auto"` when `gpu_count == 2`. Both are supported in `transformers 5.24.1` / `accelerate`, and `resolve_model_input_device(model)` routes inputs safely, but live execution on Kaggle `T4 x2` must confirm multi-GPU KV-cache behavior and total runtime.
2. **Free-tier quota & HF Hub throughput are not guaranteed:** Kaggle `GPU T4 x2` availability and `14.40 GiB` unauthenticated HF Hub download speed depend on platform load (adding a free `HF_TOKEN` Kaggle Secret helps avoid rate limits).
3. **Scientific boundary (independent of Kaggle success):** `0 / 13` official CellGemma `ExpressionDecoder` checkpoints match B-ALL (`jurkat` = T-ALL, `tahoe` = solid tumors), and `CD19` ranks `#1767` (`tok_matched`) / `#1833` (`all_21501`) outside the official `top_k=1000` `Source:` window. Stage 1 outputs represent technical residual-token generation only, not validated CD19 surface restoration.
4. **Wet-lab validation:** Remains `NOT_YET_PERFORMED` (`HIGH = 0`).

---

## 4. Local Dry-Run Verification Performed (No GPU, No Downloads, No Fake Outputs)

- Verified `kaggle_stage1_bundle.zip` parity (`True` on all 5 core files), `BUNDLE_MANIFEST.json` SHA-256 (`e68fa3a818e6...`), prompts JSONL SHA-256 (`8242670ab342...`).
- Executed `py_compile` + AST import check + emoji scan on the final notebook code cell.
- Unit-tested `validate_output_rows()` (accepts valid 1-row/17-row records; rejects wrong count, duplicate targets, missing revision, non-finite logits, empty output, `b_all_decoder_matched=True`, missing `wrapped_prompt_sha256`).
- Verified `36 / 36` original Phase 27 manifest SHA-256 hashes remain intact and `git diff --stat` is clean.
