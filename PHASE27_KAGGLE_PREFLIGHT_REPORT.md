# Phase 27 — Kaggle Execution Preflight Report

**Updated:** `2026-12-25`  
**Notebook:** `notebooks/phase27_kaggle_cellgemma_end_to_end.ipynb` (`53,845` B, SHA-256 `0ef12dbcb925c3e78a4603c4d92a137f3d4c7bb7af8af191eac088f25f269f02`)  
**Input Bundle:** `kaggle_stage1_bundle.zip` (`12,895,781` B, `72` entries, SHA-256 `2ce489b46c439327bd1eff17c2d09991065de97922948305c6ce4f8523d6f87f`)  
**Readiness Verdict:** **`READY_FOR_KAGGLE_17_TARGET_RUN`** *(reliability, `single_best_gpu`, atomic `/kaggle/working/` persistence, strict resumability, and local mocked tests updated; full `17 / 17` Phase 27 Kaggle run has **NOT** executed yet)*

---

## 1. Prior Verified Smoke Test vs Full Phase 27 Status

- **External Kaggle `T4 x2` `JAK1` smoke test (user-reported):** Completed `256` generated tokens (`64` UP, `62` DOWN), peak VRAM `10.41 GiB` on GPU `1` (GPU `0` unused, `multi_gpu_sharding=False`, 4-bit NF4 FP16). Raw JSON from that smoke test is external to this repo and **not** silently imported into Phase 27's `17`-target dataset.
- **Full Phase 27 `17`-target execution:** **`NOT_EXECUTED_ON_KAGGLE`** (`0 / 17` verified Phase 27 target checkpoints stored in this repo).

---

## 2. Preflight & Reliability Upgrade Matrix

| Check | Result | Verified Detail |
|---|---|---|
| Notebook JSON & syntax | **PASS** | Valid nbformat `4.5`, single Run-All code cell, AST verified, `0` emojis |
| Bundle ZIP integrity & parity | **PASS** | `72` entries; `phase26_stage1_prep.py`, `model_loader.py`, and `reports/phase26/phase26_provenance.json` synced into bundle with refreshed `BUNDLE_MANIFEST.json` |
| GPU execution strategy | **PASS** | Default **`single_best_gpu`** picks the single CUDA GPU with highest free VRAM (tie-break highest index), assigns `"0MiB"` to every other GPU, preserves `MIN_FREE_VRAM_GIB = 13.5`, `2.0 GiB/GPU` headroom, `9.1 GiB` static weights, `5.7 GiB` largest module, and `4.0 GiB` CPU headroom. **`auto_sharded`** retained as optional fallback |
| Offload & placement hardening | **PASS** | `inspect_model_device_placement()` catches `"cpu"`, `"disk"`, `"meta"`, non-CUDA labels, unexpected excluded CUDA GPUs, and parameter-fallback offloads when `hf_device_map` is absent |
| Turing SM 7.5 workaround & bounded logits | **PASS** | Preserves 4-bit NF4 FP16 + FP32 MLP/PLE + cross-device `lm_head` cast and bounded `logits_to_keep=8` finite-logits validation with `release_gpu_temporaries()` |
| Output persistence (`/kaggle/working/`) | **PASS** | Atomic `tmp -> flush -> fsync -> os.replace` writes for every `targets/<fold>_<SYMBOL>.json` + `.sha256` sidecar, rebuilt `phase27_stage1_outputs.jsonl`, `phase27_kaggle_run_status.json`, `phase27_outputs_manifest.json`, `fsync` logs, `phase27_gpu_diagnostics.jsonl`, and periodic atomic `phase27_kaggle_cellgemma_outputs.zip` checkpoints (post-Gate 1, every `2` targets, soft timeout, and `finally:`) |
| Strict resumability & quarantine | **PASS** | Skips completed targets only after sidecar SHA-256, manifest SHA-256, exact prompt/KG/Source/MG hashes, model ID/revision, seed/temp/max_new_tokens, `0` NK, `b_all_decoder_matched=False`, `logits_checked=True`, `0` NaN/Inf, and non-empty generation pass; moves invalid/corrupt files to `quarantine/` with `.reason.json`; flags legacy `phase26_stage1_jak1_raw_output.jsonl` separately |
| Soft wall-clock timeout guard | **PASS** | `MAX_SESSION_SECONDS = 7 * 3600` (`300s` safety margin) exits cleanly with `PARTIAL_CHECKPOINTED_FOR_RESUME` and atomic ZIP |
| Pre-step active-GPU VRAM guard | **PASS** | Raised from `0.5 GiB` to **`2.0 GiB`** on active participating GPU(s) |
| Stage A-E & prior phases untouched | **PASS** | Zero modifications to Phases 0-25 or Phase 27 Stage A-E scientific outputs (`36/36` original manifest hashes preserved) |

---

## 3. Remaining External / Scientific Risks

1. **Free-tier quota, wall-clock duration, and HF Hub throughput:** Kaggle free GPU availability and `14.40 GiB` shard download speeds are unguaranteed; use **Save Version -> Save & Run All (Commit)** and resume via the checkpoint ZIP if needed.
2. **Untested live `max_new_tokens=512` peak VRAM for `JAK2` (`16,116` chars):** `JAK1` (`16,082` chars) peaked at `10.41 GiB` on GPU 1 at `256` tokens (`~4.15 GiB` remaining on `14.56 GiB` T4), leaving reasonable margin, and the `2.0 GiB` pre-step active-GPU guard stops cleanly if VRAM tightens.
3. **CUDA default-device context on excluded GPU 0:** Even with `max_memory[0] = "0MiB"`, CUDA runtime calls (e.g., `manual_seed_all`) may allocate minimal context overhead on GPU 0; check `phase27_gpu_diagnostics.jsonl` after the run.
4. **Scientific boundary:** `0 / 13` official CellGemma `ExpressionDecoder` checkpoints match B-ALL, and `CD19` ranks `#1767` (`tok_matched`) / `#1833` (`all_21501`) outside `top_k=1000`. Generated tokens are technical residual emissions only — **not** biological predictions or proof of CD19 antigen restoration.
