# Phase 26 — Free GPU Feasibility Assessment (Stage 1 Frozen Inference)

**Date:** 2026-12-20
**Budget Constraint:** INR 0 (no paid GPUs, no paid APIs, no credit-card services, no quota bypass).
**Target Workload:** Frozen `google/cellgemma-e4b` (`6212145e0131d3744171739ea5232afc6aaa7c76`) Stage 1 inference on `17` verified `CROPseq_NALM6_noNK` prompts (`1` Gate-1 smoke prompt + `16` remaining prompts on a single model load).

---

## 1. Local Hardware Audit (Live Measurement, 2026-12-20)

| Resource | Measured Local Value | Status for Stage 1 |
|---|---|---|
| OS / Python | `Windows-11-10.0.26300-SP0` / Python `3.12.10` | OK for prep/tests |
| PyTorch / CUDA | `torch==2.14.1+cpu`, `cuda_available = False` | **BLOCKER** (`NO_CUDA_GPU_AVAILABLE`) |
| System RAM | `3.80 GiB` free / `15.64 GiB` total | **INSUFFICIENT** for CPU offload of `14.40 GiB` BF16 shards |
| Disk Free (workspace) | `178.79 GiB` free / `475.71 GiB` total | Sufficient, but weights intentionally NOT downloaded |
| Missing Packages | `transformers`, `bitsandbytes`, `accelerate`, `safetensors`, `huggingface_hub` | **BLOCKERS** (intentionally not installed locally) |

**Result:** Stage 1 **cannot** run locally. `python -m src.validation.phase26_stage1_prep` records `NOT_EXECUTED_LOCAL_NO_GPU` cleanly without downloading weights or emitting fake outputs.

---

## 2. Empirical Tesla T4 Telemetry (Archived Colab Commit `0a82c40`)

All VRAM and compatibility figures below come from **actual measured hardware telemetry** archived in `reports/phase15/colab_t4_telemetry_0a82c40.json` (not theoretical back-of-the-envelope guesses):

| Metric | Measured Value (`Tesla T4`, SM `7.5`) |
|---|---|
| Total GPU VRAM | `14.56 GiB` |
| Software Stack | `torch 2.14.1+cu130`, `transformers 5.24.1`, `bitsandbytes 0.51.0` |
| Quantization / Device Map | `4bit_nf4_fp16`, `device_map = {"": 0}` |
| Pre-load Free VRAM | `14.46 GiB` (`0.00 GiB` allocated) |
| Post-load Free VRAM | `5.43 GiB` (`8.91 GiB` allocated, `9.02 GiB` reserved, `9.03 GiB` consumed) |
| Model Load Duration | `289.06 s` (~4.8 min, excludes separate unlogged download time) |
| Residual VRAM After `del model` + `gc.collect()` + `empty_cache()` | `8.92 GiB` still allocated (`5.47 GiB` free) — kernel restart required to reclaim |

### Critical Hardware-Specific Numerical Bug on Turing SM `7.5` (T4)

- **Unpatched `4bit_nf4_fp16` forward pass:** Output shape `(1, 7, 282240)`, dtype `torch.float16`, **`1,975,680` NaN logits (`100%` of logits)**, `0` Inf.
- **Root cause:** FP16 overflow in `Gemma4TextMLP` (`gate * up` -> `down_proj`) and `per_layer_projection` under Turing SM `7.5` (no native BF16 tensor cores).
- **Verified hardware-specific workaround (`0a82c40`):**
  1. Override `forward` on all `42` `Gemma4TextMLP` layers to compute `gate`, `up`, `product = gate * up`, and `down_proj` with `compute_dtype = torch.float32` (restoring `old_dtype` in `finally`).
  2. Set `per_layer_projection.compute_dtype = torch.float32` on all `42` layers.
  3. Cast `hidden_states.to(self.weight.dtype)` in `model.lm_head.forward` to prevent `RuntimeError: expected mat1 and mat2 to have the same dtype, but got: float != c10::Half`.
- **Patched result:** Output shape `(1, 7, 282240)`, `All logits finite: True`, **`NaN count: 0`, `Inf count: 0`**.
- **Scope warning:** This patch is documented as a **T4 SM `7.5` hardware compatibility workaround**, not a general correction to Google's BF16 model weights. On Ampere/Hopper GPUs with native BF16, unpatched BF16 is preferred (requires ~`30+ GiB` VRAM, exceeding free tiers).

---

## 3. Free Kaggle `GPU T4 x2` Feasibility Matrix

| Requirement | Needed for 4-bit Frozen Stage 1 | Kaggle Free `GPU T4 x2` Provision | Verdict |
|---|---|---|---|
| GPU VRAM (single T4 GPU 0) | `9.03 GiB` static weights + KV cache (~`1.5-3.5 GiB` for ~`2.5k-4k` prompt + `256-1024` new tokens; note `18` KV-shared layers + `35` sliding-window `512` layers keep KV cache modest) | `14.56 GiB` per T4 (`2` GPUs available; `5.43 GiB` headroom on GPU 0 after load) | **FEASIBLE** (monitor peak VRAM at `max_new_tokens=1024`; avoid `8192` until verified!) |
| Model Download Size | `15,461,140,028` B (`14.40 GiB` shards) + ~`0.04 GiB` tokenizer/config = **`14.44 GiB`** | Ephemeral `/kaggle/tmp` provides ~`70+ GiB` temporary disk; **must NOT cache inside `/kaggle/working`** (~`20 GiB` output quota) | **FEASIBLE** (with `--models-cache-dir /kaggle/tmp/hf_models_cache`) |
| System CPU RAM | ~`12-18 GiB` peak during shard loading + tokenization | ~`29-30 GiB` CPU RAM on Kaggle T4 x2 | **FEASIBLE** |
| Packages | `torch` (CUDA), `transformers>=5.18` (tested `5.24.1`), `bitsandbytes==0.51.0`, `accelerate`, `safetensors`, `huggingface_hub` | Pre-installed PyTorch/CUDA; `pip install -q "transformers==5.24.1" "bitsandbytes==0.51.0" accelerate safetensors` | **FEASIBLE** (verify `Gemma4ForCausalLM` import before downloading!) |
| Licensing & Access | `apache-2.0`, `gated = False` | Public HF download, no approval or credit card required (optional free `HF_TOKEN` secret avoids rate-limit throttling) | **FEASIBLE** |
| Free Quota | Single session `~35-90 min` | Kaggle Free provides ~`30 GPU hours/week` (subject to platform availability; **not guaranteed**) | **FEASIBLE** (not guaranteed) |

---

## 4. Runtime & Inference Time Estimate (Marked as Unmeasured Estimates)

*Important: Only the `289.06 s` model load time on Colab T4 is empirically measured. All download and generation durations below are engineering estimates pending live Kaggle execution:*

| Step | Estimated Duration | Basis / Notes |
|---|---|---|
| Package install (`transformers==5.24.1`, `bitsandbytes==0.51.0`) | ~`1-3 min` | Standard Kaggle wheel download |
| Shard download (`14.44 GiB` to `/kaggle/tmp`) | ~`2-6 min` | Unmeasured; depends on HF Hub bandwidth & rate limits |
| 4-bit NF4 load onto T4 GPU 0 | ~`4.8 min` (`289.06 s` measured on Colab T4) | Empirical `0a82c40` telemetry |
| Gate 1: `JAK1` forward finite-logit check + `max_new_tokens=256` | ~`1-3 min` | Unmeasured; FP32 MLP/PLE patch adds modest overhead vs native FP16/BF16 |
| Gate 2: `16` remaining prompts (`max_new_tokens=1024`, single loaded model) | ~`16-64 min` (~`1-4 min`/prompt estimated) | Unmeasured; `max_new_tokens=8192` could exceed session budget — **benchmark `256` and `1024` first!** |
| **Total (Gate 1 only)** | **~`9-17 min`** | Comfortable inside a single Kaggle free session |
| **Total (Gate 1 + 16 prompts @ `max_new_tokens=1024`)** | **~`25-81 min`** | Fits Kaggle free session limit; **must reuse single model load** (do NOT `del model` and reload — `8.92 GiB` VRAM leak observed in `0a82c40`) |

---

## 5. Key Operational Blockers & Risk Mitigations

1. **Local CPU blocker:** Local machine cannot execute Stage 1 (`NO_CUDA_GPU_AVAILABLE`, `3.80 GiB` free RAM, missing `transformers`/`bitsandbytes`/`accelerate`/`safetensors`/`huggingface_hub`).
2. **Free GPU quota non-guarantee:** Kaggle T4 x2 availability and HF Hub throughput vary; scripts enforce fail-closed preflight and zero repeat downloads after identical failures.
3. **KV-cache VRAM ceiling (`5.43 GiB` free after load):** Long `Source:` + `Mean Global prediction:` prompts (~`2.5k-4k` tokens) plus `max_new_tokens=8192` may trigger OOM or timeout. Gate 1 enforces `max_new_tokens=256`; Gate 2 caps at `1024` initially and logs `peak_allocated_vram_gib` on every prompt.
4. **Scientific context blocker (independent of GPU):** Even after Stage 1 runs cleanly on Kaggle T4, **zero B-ALL-matched official Stage 2 `ExpressionDecoder` checkpoints exist**. Stage 1 execution yields genuine CellGemma text residuals conditioned on `CROPseq_NALM6_noNK` prompts, **not** validated B-ALL expression predictions or surface CD19 restoration.
