# Phase 26 — Official CellGemma (`google/cellgemma-e4b`) Model Verification

**Date:** 2026-12-20
**Status:** Verified against live Hugging Face Hub API, pinned `config.json` / `README.md` / `generation_config.json` / `tokenizer_config.json`, cached `tokenizer.json` / `kg_sentences.json` / `jurkat` & `tahoe` safetensors headers, and archived Colab T4 telemetry (`0a82c40`). **No model weights downloaded locally; no Stage 1 GPU inference executed in Phase 26.**

---

## 1. Checkpoint Identity, License, and Exact File Inventory

| Field | Verified Value | Source |
|---|---|---|
| Model ID | `google/cellgemma-e4b` | HF Hub API |
| Pinned Revision (SHA) | `6212145e0131d3744171739ea5232afc6aaa7c76` | HF Hub API |
| Last Modified | `2026-12-01T13:21:17.000Z` | HF Hub API |
| License | `apache-2.0` | HF Hub `cardData` |
| Gated Access | `False` (non-gated public model; optional `HF_TOKEN` only reduces Hub rate-limit warnings) | HF Hub API |
| Root Entries / Total Size | 13 entries / `15,597,829,902` B (`14.53 GiB`) | HF tree API |
| Weight Shards Total | 3 shards / `15,461,140,028` B (`14.40 GiB`) | HF tree API |

Exact root file sizes verified at revision `6212145e0131d3744171739ea5232afc6aaa7c76`:

| File | Exact Size (bytes) | Role |
|---|---:|---|
| `model-00001-of-00003.safetensors` | `4,953,075,430` | Stage 1 BF16 weight shard 1 |
| `model-00002-of-00003.safetensors` | `6,069,289,112` | Stage 1 BF16 weight shard 2 |
| `model-00003-of-00003.safetensors` | `4,438,775,486` | Stage 1 BF16 weight shard 3 |
| `model.safetensors.index.json` | `55,978` | Shard tensor map |
| `controls_sample.json` | `65,185,883` | Reference control expression profiles (official demo decks) |
| `tokenizer.json` | `40,629,537` | Tokenizer vocabulary + extended gene symbols |
| `kg_sentences.json` | `30,786,275` | Official gene knowledge-graph sentences (`19,881` keys) |
| `README.md` | `28,148` | Official model card and reference inference code |
| `config.json` | `2,754` | Architecture configuration |
| `tokenizer_config.json` | `822` | Turn/special token metadata |
| `.gitattributes` | `295` | LFS metadata |
| `generation_config.json` | `182` | Default sampling parameters |

---

## 2. Stage 1 Architecture (`config.json`)

Verified verbatim from `config.json` at `6212145e0131d3744171739ea5232afc6aaa7c76`:

- **Architecture class:** `Gemma4ForCausalLM` (`model_type`: `gemma4_text`)
- **Stored dtype:** `bfloat16` (unquantized; no `quantization_config` in checkpoint)
- **Layers:** `num_hidden_layers = 42` (`35` `sliding_attention` layers with `sliding_window = 512`, plus `7` `full_attention` layers at indices `5, 11, 17, 23, 29, 35, 41` with `per_layer_config` `head_dim = 512`)
- **Dimensions:** `hidden_size = 2560`, `intermediate_size = 10240`, `hidden_activation = gelu_pytorch_tanh`, `use_double_wide_mlp = False`, `enable_moe_block = False`
- **Attention:** `num_attention_heads = 8`, `num_key_value_heads = 2`, `num_kv_shared_layers = 18`, default `head_dim = 256`, `attention_bias = False`, `attention_dropout = 0.0`, `attention_k_eq_v = False`
- **Per-layer input embeddings (PLE):** `hidden_size_per_layer_input = 256`, `vocab_size_per_layer_input = 282240` (large embedding table relevant to memory budgeting)
- **Context & logits:** `max_position_embeddings = 131072`, `final_logit_softcapping = 30.0`, `tie_word_embeddings = True`
- **Vocabulary:** `vocab_size = 282240`
- **Upstream library version recorded in config:** `transformers_version = "5.18.0.dev0"`
- **Empirical compatibility confirmed (Colab `0a82c40`):** Loads under `transformers==5.24.1`, `torch==2.14.1+cu130`, `bitsandbytes==0.51.0`

---

## 3. Tokenizer, Special Tokens, and `+GENE` / `-GENE` Encoding

Verified directly from cached `data/raw/reference/cellgemma/tokenizer.json` and `tokenizer_config.json`:

- **Tokenizer class:** `GemmaTokenizer` (`backend = "tokenizers"`, `padding_side = "left"`)
- **Total vocabulary size:** `282,240`, matching `config.json` `vocab_size`
- **Added tokens:** `20,279` (special tokens plus extended uppercase HGNC gene symbols)
- **Special/turn tokens:** `bos_token = "<bos>"` (`2`), `eos_token = "<eos>"` (`1`), `pad_token = "<pad>"` (`0`), `unk_token = "<unk>"` (`3`), `sot_token = "<|turn>"`, `eot_token = "<turn|>"`, `think_token = "<|think|>"` (unused; model does not support thinking mode)
- **Critical tokenization finding (residual sign tokens):**
  - There are **zero** added tokens starting with `+` or `-` of length `> 1` (`+CD19` and `-CD19` are **not** single tokens).
  - Instead, signs are separate SentencePiece/base tokens: `▁+` (`900`), `▁-` (`753`), `+` (`236862`), `-` (`236772`), while uppercase gene symbols are single added tokens (e.g., `CD19 = 275961`, `WDR19 = 271636`, `MT-CYB = 266411`).
  - This matches archived Colab `0a82c40` telemetry directly: next-token logits ranked `' -'` (`15.3672`), `' +'` (`-8.3984`), and `'WDR19'` (`-12.4766`), and greedy generation decoded `▁-` + `MT-CYB` as `" -MT-CYB"`.
  - When decoded with `skip_special_tokens=True` and split on whitespace, `text.split()` yields `"-MT-CYB"`, matching Google's official `parse_genes()` implementation verbatim (`t.startswith("+")` / `t.startswith("-")`).
- **Gene symbol coverage for our panels:**
  - **Priority 17-gene panel:** `17 / 17` present as single added tokens (`CD19`, `CD22`, `MS4A1`, `CD79A`, `CD72`, `CD276`, `CD33`, `CD81`, `PAX5`, `EBF1`, `ZNF143`, `NUDT21`, `SRSF3`, `SPPL3`, `BTK`, `IKZF1`, `ZNF217`).
  - **NALM6 17 perturbation targets:** `16 / 17` verbatim + `1 / 17` via documented HGNC alias `KIAA0922 -> TMEM131L` (`token_id = 270319`; `TMEM131L` is already the symbol stored in the `CROPseq_NALM6_noNK` expression matrix, `kg_sentences.json`, and `tokenizer.json`, whereas `KIAA0922` is the sgRNA library label).

---

## 4. Official Prompt Format, Preprocessing, and Inference Procedure

Verified verbatim from `google/cellgemma-e4b` `README.md` (and matching existing read-only `src/cellgemma/input_formatter.py`):

1. **Exact Preamble (`OFFICIAL_CELLGEMMA_PREAMBLE`):**
   > `Examine how the single-cell sample, captured in 'Source:', responds transcriptionally to the perturbation under the stated experimental conditions. You are given the dataset-wide average prediction in 'Mean Global prediction:' and you need to predict the residual from that mean to the true final expression.`
2. **Exact Section Ordering:**
   - Preamble
   - Perturbation description (`Gene knockdown: <kg_sentences[GENE]>` for CRISPR KD/KO — bare gene symbols are discouraged; `Drug name:` / `Drug SMILES:` / `Concentration:` for small molecules)
   - `Source: <top 1,000 genes with expression > 0, ranked descending>`
   - `Mean Global prediction: <top 1,000 genes of max(0, control + mean_delta_global), ranked descending>`
   - `Target: `
3. **Exact Turn Wrapper (must pass `add_special_tokens=False` to avoid duplicate `<bos>`):**
   ```text
   <bos><|turn>user
   {prompt}<turn|>
   <|turn>model
   ```
4. **No system prompt, no `<|think|>`, no free-form question:** CellGemma is strictly non-conversational.
5. **Input preprocessing spec in `README.md`:** Pseudobulk raw counts, subset to protein-coding genes, library-size normalize, apply `log1p`, use uppercase HGNC symbols. *(Disclosure: Phase 25/26 `CROPseq_NALM6_noNK` uses `log1p(10000 * raw_umi / cell_total_umi)` mean over cells. Prompt export subsets to the `14,793` genes in CellGemma's extended `added_tokens` vocabulary; strict Ensembl protein-coding biotype filtering has not yet been applied and is documented as a pre-Kaggle refinement item.)*
6. **Official sampling parameters (`README.md`):** `do_sample=True`, `temperature=0.7`, `max_new_tokens=8192`, `pad_token_id=tokenizer.pad_token_id`, `eos_token_id=[tokenizer.eos_token_id, tokenizer.convert_tokens_to_ids("<turn|>")]`. *(Note: `generation_config.json` defaults differ: `temperature=1.0`, `top_k=64`, `top_p=0.95`. Explicit README kwargs override defaults.)*
7. **Official Stage 1 -> Stage 2 feature vector (12 features + 1 scalar):**
   - For each emitted gene only (non-emitted genes receive `residual = 0.0`, i.e., `mean_global` fallback):
   - `features = [is_up, float(rank), float(len(up)), float(len(down))] + [0.0]*7 + [1.0]` (`12` dims; last slot encodes `mean_global` residual task in an 8-dim one-hot task vector)
   - `control_expression = baseline[idx]` (`max(0, ctrl + mean_delta_global)`)

---

## 5. Official `ExpressionDecoder` Architecture & Non-Interchangeability

Directly verified from pure-Python safetensors header parsing of cached `jurkat` (`12,100` B) and `tahoe` (`12,100` B) checkpoints plus live HF `/tree/<rev>/decoders` listing (`13` official folders):

- **Exact architecture (`config.json`):** `{"input_dim": 12, "hidden_dims": [32, 32, 32]}`
- **Exact tensors (`2,699` total state elements across `18` tensors):** `bn0.{weight,bias,running_mean,running_var,num_batches_tracked}` (`13`), `mlp.0.{...}` (`BatchNorm1d(13)`), `mlp.1` (`Linear 13->32`), `mlp.3` (`Linear 32->32`), `mlp.5` (`Linear 32->32`), `mlp.7` (`Linear 32->1`), followed by the non-negativity ELU-like output map `ctrl_safe * (exp(clamp(x / ctrl_safe, max=88.0)) - 1.0)` for `x <= 0`.
- **All 13 official decoders verified present on HF:** `dong`, `emeraldbay`, `hepg2`, `jurkat`, `k562`, `l1000`, `norman`, `parse`, `rpe1`, `sciplex`, `tahoe`, `tisch`, `vcc`.
- **Why the 13 decoders are NOT interchangeable (explicit README warning + registry verification):**
  - `README.md` Section 5 explicitly states: *"Decoders don't transfer across assays with different normalization or sequencing technology (for example, bulk L1000 vs. single-cell). For new assays, retrain a decoder on a small set of matched data."*
  - Each decoder ships its own dataset-specific `mean_delta_global.json`, gene vocabulary (`11,923` to `19,860` genes), and trained `BatchNorm1d` running statistics (`bn0`, `mlp.0`) coupled to that dataset's normalization and residual rank distribution.
  - **Zero of 13 official decoders match B-ALL:** `jurkat` is T-ALL (`18,238` genes), `tahoe` is 102 solid-tumor lines (`19,720` genes, `0` blood/B-ALL), `l1000` is bulk bead assay missing `CD276` and `SPPL3` (`11,923` genes), `parse`/`dong` are healthy PBMC cytokine screens. No public community B-ALL `ExpressionDecoder` was found (Phase 21 matrix).

---

## 6. Dependencies

- **Official `README.md` core packages:** `transformers`, `torch`, `accelerate`, `safetensors`, `huggingface_hub`
- **4-bit T4 quantization stack (verified on Colab `0a82c40`):** `bitsandbytes==0.51.0` alongside `transformers==5.24.1` and `torch==2.14.1+cu130`
- **Note on `src/cellgemma/` integrity:** `src/cellgemma/decoder_registry.py`, `src/cellgemma/inference_engine.py`, and all B-ALL eligibility gates were **not modified** in Phase 26.
