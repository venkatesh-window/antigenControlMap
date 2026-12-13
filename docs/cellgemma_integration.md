# CellGemma (`google/cellgemma-e4b`) Compatibility & Integration Specification

## 1. Verified Model Specifications

Verified against Hugging Face `https://huggingface.co/google/cellgemma-e4b`:

- **Model ID:** `google/cellgemma-e4b` (based on `google/gemma-4-E4B-it`)
- **License:** Apache-2.0 (`gated: false`)
- **Architecture:** `Gemma4ForCausalLM` (`gemma4_text`, 42 transformer layers, `context_length: 16384`, `vocab_size: 282240`)
- **Weight Footprint:** `15,461,140,028` bytes (`14.40` GiB / `15.46` GB decimal) across 3 safetensors shards in `bfloat16`, plus `tokenizer.json` (`~40.6` MB) and reference files (`kg_sentences.json`, `controls_sample.json`).

## 2. Two-Stage Inference Architecture (`src/cellgemma/`)

1. **Prompt & Gene-Rank Formatting (`gene_mapping.py`, `input_formatter.py`, `perturbation_adapter.py`):**
   - Aligns real B-ALL baseline expression matrices (e.g., `GSE191007` BCP-ALL `sgROSA` controls or `GSE153670` patient bone marrow) onto the target decoder's exact gene universe.
   - Ranks the top 150 highest-expressed genes descending after zero-filtering and wraps them inside Gemma 4 non-conversational tags (`<bos><turn>user\n...<turn>model\n<thought>\n`).
2. **Stage 1 Generation + Stage 2 `ExpressionDecoder` (`model_loader.py`, `output_parser.py`):**
   - Stage 1 generates residual differential gene expression tokens (`<UP_HIGH>`, `<UP_MID>`, `<UP_LOW>`, `<DOWN_LOW>`, `<DOWN_MID>`, `<DOWN_HIGH>`), requiring up to `max_new_tokens=8192`.
   - Stage 2 maps binned residuals and `(ctrl_expr, mean_global_baseline)` through the decoder-specific 12-input MLP `ExpressionDecoder(input_dim=12, hidden_dims=[32, 32, 32])` to reconstruct continuous log fold changes.
3. **Uncertainty & Baseline Audit (`uncertainty.py`, `baseline_comparison.py`):**
   - Repeats stochastic sampling (`do_sample=True, temperature=0.7, n_repeats=3`) and summarizes mean LFC, std dev, and sign-agreement fraction across runs.

## 3. Verified Pretrained Decoders (13 Total) & B-ALL Gap

Verified decoders on Hugging Face:
`dong`, `emeraldbay`, `hepg2`, `jurkat`, `k562`, `l1000`, `norman`, `parse`, `rpe1`, `sciplex`, `tahoe`, `tisch`, `vcc`.

**Critical Scientific Limitation:**
No B-ALL or BCP-ALL decoder exists. Nearest blood/immune contexts are `jurkat` (T-cell acute lymphoblastic leukemia CRISPRi) and `k562` (chronic myeloid leukemia); drug decoder `tahoe` covers 50 predominantly solid-tumor cell lines. Therefore:
- Every CellGemma output is explicitly tagged **`b_all_context_match = False`** (`OUT_OF_CONTEXT_FOR_B_ALL`).
- Predictions carry a `0.50` weight discount in `config/scoring_config.yaml` and are compared directly against experimental B-ALL `GSE191007` and `GSE153670` baselines rather than treated as confirmed B-ALL biology.

## 4. Hardware Feasibility & Graceful Fallback Rules

- **Local CPU Workstations:** Never auto-download 15.46 GB weights or attempt inference on CPU-only or `<11.5 GB` VRAM systems. Sets `cellgemma_inference_executed = false` and runs the remaining Six-Pillar and Drug Discovery pipeline cleanly.
- **Google Colab Free (T4 15-16 GB VRAM) / Kaggle P100:** Full BF16 weights (~15.46 GB) plus KV-cache exceed single-T4 VRAM. `model_loader.py` enforces **4-bit NF4 quantization (`bitsandbytes`)** checks and catches `RuntimeError` / CUDA OOM cleanly so the research workflow never crashes mid-run.
