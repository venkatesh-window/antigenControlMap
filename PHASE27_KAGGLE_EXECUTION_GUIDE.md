# Phase 27 — Kaggle Execution Guide (CellGemma Stage 1, `NALM6 noNK`)

**Notebook:** `notebooks/phase27_kaggle_cellgemma_end_to_end.ipynb` (`31,591` B, SHA-256 `566dac7773cbbca11e5796ca0b72267038aae64198d122b3688dc558cc87a1f6`)  
**Total Cost:** INR 0 (Kaggle Notebooks Free tier only; free GPU quota availability is not guaranteed)  
**Current Execution Status:** **`NOT_EXECUTED_ON_KAGGLE`** — do not claim execution until the output ZIP below is returned and validated locally.

---

## 1. Required Kaggle Inputs & Exact Verified Files

| Input Item | Where / How Attached | Expected Size | Verified SHA-256 |
|---|---|---:|---|
| **`cropseq_nalm6.rds`** (already on Kaggle) | Dataset `venkateshgs987/cellgemma-nalm6-cropseq` -> `/kaggle/input/datasets/venkateshgs987/cellgemma-nalm6-cropseq/cropseq_nalm6.rds` *(fallback auto-search under `/kaggle/input/`)* | `909,186,356` B | `c9cedcba1a47bd0e967e9b8c127f854af8b47c7ea8189fc7e56754dbcc135ad2` |
| **`kaggle_stage1_bundle.zip`** (upload once as a private Kaggle Dataset) | Attach to notebook (works zipped OR auto-unzipped by Kaggle under `/kaggle/input/...` or uploaded to `/kaggle/working/`) | `12,881,009` B | `b5558a30580c0c9d3282fff869450ea7daa9768a46750f6f0f6e354e5ecba8c4` |
| **`google/cellgemma-e4b`** (downloaded automatically inside notebook) | Public non-gated Hugging Face repo at pinned SHA `6212145e0131d3744171739ea5232afc6aaa7c76` (`apache-2.0`) -> cached in ephemeral `/kaggle/tmp/hf_models_cache` | `15,461,140,028` B shards (`14.40 GiB`) | Pinned Git SHA `6212145e0131...` |
| **Optional `HF_TOKEN`** | Free Kaggle Secret named `HF_TOKEN` (never hardcoded or printed; reduces HF Hub download rate-limit warnings) | N/A | Optional |

*(Do NOT upload `google/cellgemma-e4b` weights, `.env`, or local `venv` to Kaggle.)*

---

## 2. Exact Step-by-Step Procedure (Upload -> Select GPU -> Run All)

1. **Create a private Kaggle Dataset** containing `kaggle_stage1_bundle.zip` (`12.88 MB`). (Skip if you already uploaded it.)
2. **Import the notebook:** On Kaggle -> **Code** -> **New Notebook** -> **File** -> **Import Notebook** -> upload `notebooks/phase27_kaggle_cellgemma_end_to_end.ipynb`.
3. **Configure right-hand Settings panel:**
   - **Accelerator:** **`GPU T4 x2`** *(do NOT select `P100` — Pascal SM `6.0` lacks modern 4-bit BitsAndBytes kernels).*
   - **Internet:** **`On`** *(required to download `google/cellgemma-e4b` shards and `requirements_kaggle.txt` packages).*
   - **Input datasets:** Click **+ Add Input** and attach both:
     - `venkateshgs987/cellgemma-nalm6-cropseq`
     - Your `kaggle_stage1_bundle.zip` dataset
4. **Click `Run All`** (zero code edits and zero manual cell-by-cell execution required).
5. **Wait for completion** (rough unmeasured estimate on free `T4 x2` excluding variable HF bandwidth: ~1-3 min install, ~2-6 min download, ~4.8 min model load measured on Colab T4, ~1-3 min Gate 1 `JAK1`, ~12-40 min Gate 2 remaining 16 prompts at `max_new_tokens=512`).
6. **Download one file from the Output pane:**
   - **`/kaggle/working/phase27_kaggle_cellgemma_outputs.zip`**
   - *(Packaged inside `finally:` even if a runtime error stops Gate 2, so completed records and error logs are preserved.)*

---

## 3. Exact Expected Output Filenames (Inside `phase27_kaggle_cellgemma_outputs.zip`)

| File Inside Output ZIP | Contents |
|---|---|
| `phase27_stage1_outputs.jsonl` | One JSON record per executed prompt (`1` row if Gate 1 stopped; **`17` independent rows** on full pass). Includes `fold_index`, `library_target_symbol`, `resolved_hgnc_symbol`, `alias_applied`, `wrapped_prompt_sha256`, `source_top_k_sha256`, `mean_global_top_k_sha256`, `kg_sentence_sha256`, `prompt_seed`, `temperature`, `max_new_tokens`, `logits_nan_count`, `logits_inf_count`, `parsed_up_count`, `parsed_down_count`, `parsed_up_genes`, `parsed_down_genes`, `cd19_emitted`, `raw_generated_text`, VRAM stats, elapsed seconds, `model_id`, `model_revision`, and **`b_all_decoder_matched: false`**. |
| `phase27_kaggle_run_status.json` | Machine-readable status (`EXECUTED_STAGE1_ALL_17_OUT_OF_CONTEXT_DECODER`, `EXECUTED_STAGE1_JAK1_SMOKE_ONLY`, `GATE1_FAILED_STOPPED`, `FAILED_OUTPUT_VALIDATION`, `ABORTED_PREFLIGHT_BLOCKED`, or `FAILED_AT_RUNTIME`), preflight telemetry, RDS metadata check, `load_info`, `bundle_zip_sha256`, `bundle_manifest_sha256`, `outputs_jsonl_sha256`, and validation errors if any. |
| `phase27_kaggle_execution.log` | Timestamped UTC execution log covering Steps 1-7. |
| `phase27_input_prompts_sha256.json` | Full input prompt file SHA-256 (`8242670ab342a447...`) and per-prompt hashes for all 17 `CROPseq_NALM6_noNK` records. |
| `phase27_outputs_manifest.json` | Byte size and SHA-256 checksum of every other file in the ZIP. |
| `cellgemma_load_error.json` | Written **only** if model loading fails (contains full traceback and config fingerprint). |

---

## 4. What To Bring Back For Local Scientific Validation

Place the downloaded `phase27_kaggle_cellgemma_outputs.zip` anywhere locally (e.g., `data/raw/kaggle_outputs/`), extract `phase27_stage1_outputs.jsonl`, and pass it to the existing Phase 27 fail-closed validator:

```bash
python -m src.pipeline.phase27_pipeline --stages stage_e,plots,report --cellgemma-bundle <path/to/phase27_stage1_outputs.jsonl>
```

*Scientific boundary:* Even when all `17 / 17` Stage 1 prompts succeed with `0` NaN/Inf logits, **zero (`0 / 13`) official CellGemma `ExpressionDecoder` checkpoints match B-ALL**. Returning these outputs enables technical Stage 1 inspection and an optional Phase 28 split-branch Stage 2 decoder ablation — **not** a clinical or surface-protein CD19 restoration claim.
