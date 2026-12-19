# CellGemma Compatibility Report — Phase 15

**Model:** `google/cellgemma-e4b`  
**Pinned Revision:** `6212145e0131d3744171739ea5232afc6aaa7c76`  
**Live `main` SHA Match:** `true` (`6212145e0131d3744171739ea5232afc6aaa7c76`, audited `2026-12-19T06:48:53Z`)  
**Access & Licence:** `gated: false`, `private: false`, `apache-2.0` (`51` repo files)  
**B-ALL-Compatible Decoder Available:** **`false` (0 of 13 live decoders)**  
**Machine-Readable Artifacts:** `reports/phase15/phase15_compatibility_audit.json`, `reports/phase15/phase15_decoder_tensor_audit.csv`, `reports/phase15/phase15_gene_token_compatibility.csv`

## 1. Model Architecture & Dependency Requirements

Verified directly via Hugging Face `config.json`, `generation_config.json`, `tokenizer_config.json`, and HTTP Range probes (zero 15.46 GB weight download):

- **Architecture:** `Gemma4ForCausalLM` (`model_type: gemma4_text`, `dtype: bfloat16`, `quantization_config_in_repo: null`).
- **Dimensions:** `42` layers, `hidden_size = 2560`, `hidden_size_per_layer_input = 256`, `vocab_size = 282240`, `vocab_size_per_layer_input = 282240`, `tie_word_embeddings = true`, `sliding_window = 512`, `num_attention_heads = 8`, `num_key_value_heads = 2`, `num_kv_shared_layers = 18`, `max_position_embeddings = 131072` (model card context limit `16384`).
- **Minimum Transformers Version:** `>= 5.18.0` (`generation_config.json` records `5.18.0.dev0`).
- **Stage 1 Prompt & Sampling Spec:**
  - Wrapper: `<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n` (`add_special_tokens = false`)
  - Official window: `top_k = 1000`
  - Generation: `do_sample = true`, `temperature = 0.7`, `max_new_tokens = 8192`
  - Output: ranked residual differential-expression gene tokens (`+GENE` / `-GENE`).
- **Stage 2 Decoder Spec:** `ExpressionDecoder` (`input_dim = 12`, `hidden_dims = [32, 32, 32]`, `mean_delta_global.json`, baseline transform `max(0, control + mean_delta_global)`).

## 2. Live Byte-Exact Tensor Footprint & Quantization Reality

Live HTTP Range header probe across all 3 safetensors shards (`model-00001`: `4,953,075,430` B; `model-00002`: `6,069,289,112` B; `model-00003`: `4,438,775,486` B):

- **Total Tensor Bytes (BF16):** `15,461,062,740` B (`14.399 GiB` / `15.461 GB` SI).
- **Unquantized Under Default 4-bit NF4:** **`6.999 GiB`** (`embed_tokens` `1.346 GiB` + `embed_tokens_per_layer` `5.652 GiB` + norms/scalars `0.001 GiB` — shard 2 is almost entirely the single `PLE` lookup table!).
- **Quantizable Linear Raw Weights:** `7.400 GiB` -> `~2.072 GiB` at 4-bit NF4.
- **Estimated 4-bit NF4 Static Weights:** **`9.071 GiB`** (~`9.74 GB` SI).
- **Estimated Peak VRAM (with KV cache):** **`~12.2 GiB`** (4-bit NF4) vs **`~21.5 GiB`** (native BF16).
- **Quantization caveat:** Google has **not** formally benchmarked 4-bit NF4 accuracy on `google/cellgemma-e4b`. Turing `T4` (SM 7.5) lacks native BF16 and must force `torch.float16` (`dtype=torch.float16`, not deprecated `torch_dtype`).

| Mode | Static GiB | Est. Peak GiB | Local RTX 3050 (6G) | Colab Free T4 (15G) | Kaggle P100 (16G, SM 6.0) | Kaggle T4 x2 (30G) |
| --- | ---: | ---: | --- | --- | --- | --- |
| Native BF16 (no quant) | `14.399` | `21.5` | Incompatible | Incompatible | Incompatible | Compatible |
| 4-bit NF4 + FP16 unquant PLE/Embed | `9.071` | `12.2` | Incompatible | Compatible (tight KV) | Incompatible (SM < 7.0) | Compatible |

## 3. All 13 Live Decoders — Architecture & Panel Coverage

Every one of the 13 decoders shares identical MLP geometry (`input_dim=12`, `hidden_dims=[32, 32, 32]`, `model.safetensors = 12,100` B; `18` tensors confirmed via Range headers on `jurkat`, `tahoe`, `l1000`, `k562`, `sciplex`). **Zero B-ALL-matched decoders exist.**

| Decoder | Modality | Training Context | Genes | B-ALL Match | Missing Panel Genes (Cached Audit) |
| --- | --- | --- | ---: | --- | --- |
| `tahoe` | `small_molecule` | Tahoe-100M solid lines (0 B-ALL) | 19,720 | `False` | `none` |
| `emeraldbay` | `small_molecule` | EmeraldBay pharmacology lines | 19,860 | `False` | `not_cached` |
| `sciplex` | `small_molecule` | SciPlex 3 (`A549`, `K562`, `MCF7`) | 18,947 | `False` | `none` |
| `l1000` | `small_molecule` | LINCS L1000 bulk panel | 11,923 | `False` | **`CD276`, `EBF1`, `SPPL3`** *(live audit caught `EBF1`!)* |
| `jurkat` | `crispr_genetic` | Jurkat (T-ALL leukemic line) | 18,238 | `False` | `none` |
| `k562` | `crispr_genetic` | K562 (CML) | 18,238 | `False` | `none` |
| `hepg2`, `rpe1`, `norman`, `vcc`, `parse`, `dong`, `tisch` | various | hepatoma / RPE1 / K562 CRISPRa / hESC / PBMC / TME | 14,985–18,542 | `False` | `not_cached` |

*New Phase 15 finding:* Auditing the cached `l1000` `mean_delta_global.json` caught **`EBF1` missing** alongside previously documented `CD276` and `SPPL3`.

## 4. Tokenizer, `kg_sentences.json` & `GSE153670` `top_k=1000` Visibility

- **`tokenizer.json` (`40,629,537` B cached locally):** BPE tokenizer, `vocab_size = 282,240`, `20,279` added tokens. Special tokens `<bos>`, `<eos>`, `<pad>`, `<|turn>`, `<turn|>` are `True` (compound strings `<|turn>user` and `<|turn>model` tokenize as composite pieces, not single tokens). **All `22/22` panel genes exist as exact single-token vocab entries** (`plus_delta_token`/`minus_delta_token` are composite `False`).
- **`kg_sentences.json` (`30,786,275` B cached locally):** `19,881` gene entries; **`22/22` panel genes present** (`0` missing).
- **`GSE153670_PreCART19_BM_RAW` official `top_k=1000` visibility (`12/22` visible, `10/22` outside):**
  - **Visible inside `top_k=1000` (`jurkat` / `tahoe` rank):** `RHOA` (`122`/`138`), `TCF3` (`137`/`154`), `IKZF1` (`240`/`268`), `PRDX1` (`275`/`305`), `SRSF3` (`307`/`338`), **`CD19` (`325`/`356`)**, `PAX5` (`440`/`474`), **`CD22` (`467`/`505`)**, `SYK` (`545`/`590`), **`CD79A` (`587`/`640`)**, `BTK` (`677`/`735`), `CD81` (`688`/`748`).
  - **Outside `top_k=1000` (cannot appear in Source prompt!):** `EBF1` (`1146`/`1238`), `NUDT21` (`1150`/`1242`), `MS4A1` (`1945`/`2074`), `CD72` (`2285`/`2431`), `EZH2` (`2421`/`2579`), `CUL1` (`2448`/`2606`), `SPPL3` (`4868`/`5168`), `ZNF143` (`6844`/`7248`), `GPNMB` (`10991`/`11645`), `CD276` (`13050`/`13864`).

## 5. Compatibility Verdict

`google/cellgemma-e4b` is **technically loadable** on free **Google Colab T4 (15 GiB, 4-bit NF4 + FP16)** or **Kaggle T4 x2 (30 GiB)**, **NOT loadable** on the local RTX 3050 6 GB laptop GPU (`torch 2.14.1+cpu`), and **NOT biologically matched to B-ALL** (`0/13` decoders). Any cloud pilot using `jurkat` or `tahoe` is strictly **out-of-context**.
