# Phase 27 — Kaggle Execution Guide (CellGemma Stage 1, `NALM6 noNK`)

**Notebook:** `notebooks/phase27_kaggle_cellgemma_end_to_end.ipynb` (`53,845` B, SHA-256 `0ef12dbcb925c3e78a4603c4d92a137f3d4c7bb7af8af191eac088f25f269f02`)  
**Total Cost:** INR 0 (Kaggle Notebooks Free tier only; free GPU quota availability is not guaranteed)  
**Execution Status:** Prior standalone `JAK1` smoke test completed externally on Kaggle `T4 x2` (`256` tokens, `64` UP, `62` DOWN, `10.41 GiB` peak VRAM on GPU 1, `multi_gpu_sharding=False`). The full **`17 / 17` Phase 27 target run** remains **`NOT_EXECUTED_ON_KAGGLE`** until the output ZIP below is returned and validated locally.

---

## 1. Required Kaggle Inputs & Exact Verified Files

| Input Item | Where / How Attached | Expected Size | Verified SHA-256 |
|---|---|---:|---|
| **`cropseq_nalm6.rds`** (already on Kaggle) | Dataset `venkateshgs987/cellgemma-nalm6-cropseq` -> `/kaggle/input/datasets/venkateshgs987/cellgemma-nalm6-cropseq/cropseq_nalm6.rds` *(fallback auto-search under `/kaggle/input/`)* | `909,186,356` B | `c9cedcba1a47bd0e967e9b8c127f854af8b47c7ea8189fc7e56754dbcc135ad2` |
| **`kaggle_stage1_bundle.zip`** (re-upload updated bundle as a private Kaggle Dataset) | Attach to notebook (works zipped OR auto-unzipped by Kaggle under `/kaggle/input/...` or uploaded to `/kaggle/working/`) | `12,895,781` B | `2ce489b46c439327bd1eff17c2d09991065de97922948305c6ce4f8523d6f87f` |
| **`phase27_kaggle_cellgemma_outputs.zip`** *(optional, for resume)* | Attach a previous partial Phase 27 checkpoint ZIP to resume only uncompleted targets | Variable | Verified per-target via sidecar + manifest SHA-256 |
| **`google/cellgemma-e4b`** (downloaded automatically inside notebook) | Public non-gated Hugging Face repo at pinned SHA `6212145e0131d3744171739ea5232afc6aaa7c76` (`apache-2.0`) -> cached in ephemeral `/kaggle/tmp/hf_models_cache` | `15,461,140,028` B shards (`14.40 GiB`) | Pinned Git SHA `6212145e0131...` |
| **Optional `HF_TOKEN`** | Free Kaggle Secret named `HF_TOKEN` (never hardcoded or printed; reduces HF Hub download rate-limit warnings) | N/A | Optional |

*(Do NOT upload `google/cellgemma-e4b` weights, `.env`, or local `venv` to Kaggle.)*

---

## 2. Exact Step-by-Step Procedure (Upload -> Select GPU -> Run All)

1. **Upload the updated `kaggle_stage1_bundle.zip`** (`12,895,781` B, SHA-256 `2ce489b4...`) as a new version of your private Kaggle Dataset.
2. **Import the updated notebook:** On Kaggle -> **Code** -> **New Notebook** -> **File** -> **Import Notebook** -> upload `notebooks/phase27_kaggle_cellgemma_end_to_end.ipynb`.
3. **Configure right-hand Settings panel:**
   - **Accelerator:** **`GPU T4 x2`** *(do NOT select `P100` — Pascal SM `6.0` lacks modern 4-bit BitsAndBytes kernels).*
   - **Internet:** **`On`** *(required to download `google/cellgemma-e4b` shards and `requirements_kaggle.txt` packages).*
   - **Input datasets:** Click **+ Add Input** and attach:
     - `venkateshgs987/cellgemma-nalm6-cropseq`
     - Your updated `kaggle_stage1_bundle.zip` dataset
     - *(Optional, only if resuming)* A previous `phase27_kaggle_cellgemma_outputs.zip` dataset
4. **Click `Run All`** (or **Save Version -> Save & Run All (Commit)** for background execution). Zero code edits are required.
   - Default `EXECUTION_STRATEGY = "single_best_gpu"` selects the single cleanest T4 GPU (`>= 13.5 GiB` free) and explicitly sets the other GPU to `"0MiB"`. (`"auto_sharded"` remains available as an optional fallback.)
   - Gate 1 (`JAK1`, `max_new_tokens=256`, `run_origin="phase27_gate1_smoke"`) runs first and writes an atomic checkpoint + ZIP. Gate 2 runs the remaining `16` targets (`max_new_tokens=512`, `run_origin="phase27_gate2_full"`, pre-step active-GPU guard `>= 2.0 GiB`).
   - Note: Earlier standalone `phase26_stage1_jak1_raw_output.jsonl` smoke outputs are explicitly logged as separate smoke artifacts and **not** silently imported as Phase 27 target checkpoints.
5. **If interrupted or checkpointed at the soft wall-clock limit (`PARTIAL_CHECKPOINTED_FOR_RESUME`):**
   - Download `/kaggle/working/phase27_kaggle_cellgemma_outputs.zip`.
   - Attach it as an Input dataset in a new Kaggle session and click **Run All**. Verified targets are skipped; corrupt/mismatched files are moved to `quarantine/` with `.reason.json` and cleanly rerun.
6. **When `status == "EXECUTED_STAGE1_ALL_17_OUT_OF_CONTEXT_DECODER"` (`17 / 17` targets complete):**
   - Download **`/kaggle/working/phase27_kaggle_cellgemma_outputs.zip`**.

---

## 3. Exact Expected Output Layout (Under `/kaggle/working/`)

| Path Inside `/kaggle/working/phase27_kaggle_cellgemma_outputs.zip` | Contents |
|---|---|
| `targets/00_CASP8.json` .. `targets/16_ZC3H11A.json` | Independent atomic per-target JSON checkpoints (`flush` + `fsync` + `os.replace`) with matching `.sha256` sidecars. |
| `phase27_stage1_outputs.jsonl` | Deterministically rebuilt in `fold_index` order (`0..16`) from verified `targets/*.json` after every target. Includes full prompt SHA-256 hashes, seeds, `run_origin`, `is_gate1_smoke`, `logits_checked`, `logits_nan_count`, `logits_inf_count`, `parsed_up_count`, `parsed_down_count`, `raw_generated_text`, per-GPU VRAM stats, `model_id`, `model_revision`, and **`b_all_decoder_matched: false`**. |
| `phase27_kaggle_run_status.json` | Atomically updated after every step and every target (`STARTED`, `PARTIAL_CHECKPOINTED_FOR_RESUME`, `EXECUTED_STAGE1_ALL_17_OUT_OF_CONTEXT_DECODER`, `GATE1_FAILED_STOPPED`, `FAILED_OUTPUT_VALIDATION`, `ABORTED_PREFLIGHT_BLOCKED`, or `FAILED_AT_RUNTIME`). |
| `phase27_kaggle_execution.log` | UTC execution log (`flush` + `fsync` on every line). |
| `phase27_gpu_diagnostics.jsonl` | Per-step / per-target GPU memory & device-placement telemetry snapshots. |
| `phase27_input_prompts_sha256.json` | Full input JSONL SHA-256 (`8242670ab342a447...`) and per-prompt hashes for all `17` `CROPseq_NALM6_noNK` records. |
| `phase27_outputs_manifest.json` | Byte size and SHA-256 checksum of every other file in the output directory. |
| `quarantine/` | Any invalid, corrupt, or hash-mismatched resume checkpoints moved aside with `.reason.json` (created only if needed). |
| `cellgemma_load_error.json` | Written **only** if model loading fails (full traceback and config fingerprint). |

---

## 4. What To Bring Back For Local Scientific Validation

Place the downloaded `phase27_kaggle_cellgemma_outputs.zip` locally, extract `phase27_stage1_outputs.jsonl`, and pass it to the Phase 27 fail-closed validator:

```powershell
python -m src.pipeline.phase27_pipeline --stages stage_e,plots,report --cellgemma-bundle <path\to\phase27_stage1_outputs.jsonl>
```

*Scientific boundary:* Even when all `17 / 17` Stage 1 prompts succeed with `0` NaN/Inf logits, **zero (`0 / 13`) official CellGemma `ExpressionDecoder` checkpoints match B-ALL**. Generated residual tokens are technical model outputs only — **not** biological predictions or proof of CD19 surface-protein restoration.
