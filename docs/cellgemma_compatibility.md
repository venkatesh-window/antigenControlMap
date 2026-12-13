# CellGemma Compatibility Inventory

> **Status (Phase 0 & Phase 1):** Technical and biological compatibility audit only. Model weights are **not** downloaded into this repository and model inference is **not** executed in Phase 0 or Phase 1.

## 1. Model Source and Licensing

- **Model Repository:** [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) (Hugging Face Hub)
- **Official Pages:**
  - Google DeepMind Launch Post: <https://blog.google/innovation-and-ai/models-and-research/google-deepmind/cellgemma/>
  - Model Card & Documentation: <https://gemma.ai/models/cellgemma/model-card/>
  - DeepMind Model Overview: <https://deepmind.google/models/gemma/cellgemma/>
- **License:** Apache 2.0 (`https://ai.google.dev/gemma/apache_2`) — compatible with zero-budget open research.
- **Base Model:** [`google/gemma-4-E4B-it`](https://huggingface.co/google/gemma-4-E4B-it) (non-conversational perturbation-prediction fine-tune; thinking mode `<|think|>` and conversational dialogue are unsupported).

## 2. Verified Architecture and Weights

Inspected directly from `google/cellgemma-e4b` (`config.json`, `generation_config.json`, `model.safetensors.index.json`, and `README.md`):

| Property | Verified Value |
| --- | --- |
| Architecture Class | `Gemma4ForCausalLM` (`model_type: gemma4_text`) |
| Total / Effective Parameters | ~8B total (with Per-Layer Embeddings) / 4.5B effective |
| Transformer Layers | 42 (`hidden_size: 2560`, hybrid sliding-window 512 + global attention) |
| Context Length | 16,384 tokens |
| Vocabulary Size | 282,240 tokens (includes ~20K human protein-coding HGNC gene symbols as single tokens) |
| Checkpoint Format & Total Size | 3 safetensors shards (`15,461,062,740` bytes / ~15.46 GB in `bfloat16`) |
| Auxiliary Repo Files | `controls_sample.json` (`tahoe`, `k562`, 100 cells each), `kg_sentences.json` |

## 3. Two-Stage Prediction Design

1. **Stage 1 (`CellGemma` causal LM):** Takes baseline cell expression + perturbation context + dataset mean-shift baseline and generates a ranked residual list of differentially expressed genes (`+GENE` upregulated, `-GENE` downregulated relative to the mean-shift baseline).
2. **Stage 2 (`ExpressionDecoder` MLP):** Lightweight dataset-specific PyTorch MLP (`input_dim=12`, `hidden_dims=[32, 32, 32]`) stored under `decoders/<name>/` (`config.json`, `model.safetensors`, `mean_delta_global.json`) that maps `(is_up, rank, len_up, len_down, 8-dim task one-hot)` and baseline expression into continuous predicted expression and log-fold change vectors.

## 4. Verified Pretrained Decoders and Target Gene Coverage

All 13 decoder directories present in `google/cellgemma-e4b` were programmatically inspected via their `config.json` and `mean_delta_global.json` vocabularies:

| Decoder | Perturbation Modality | Training Cell Context | Decoder Genes | Key Antigens Present (`CD19`, `CD22`, `MS4A1`, `CD79A`) | Known Regulators Present (`NUDT21`, `ZNF143`, `CUL1`, `CD81`, `SPPL3`) | Missing Targets / Compatibility Notes |
| --- | --- | --- | ---: | --- | --- | --- |
| `tahoe` | Small molecules (scRNA) | Tahoe-100M cancer cell lines | 19,720 | All 4 present | All 5 present | Solid/diverse cancer cell lines; verify B-cell line coverage before use |
| `emeraldbay` | Small molecules (scRNA) | EmeraldBay cancer pharmacology | 19,860 | All 4 present | All 5 present | Cancer cell lines; not B-ALL specific |
| `sciplex` | Small molecules (scRNA) | A549, K562, MCF7 | 18,947 | All 4 present | All 5 present | Includes K562 (CML), not B-ALL |
| `l1000` | Small molecules (bulk) | LINCS L1000 panel | 11,923 | All 4 present | `NUDT21`, `ZNF143`, `CUL1`, `CD81` present; **`SPPL3` missing** | **Also missing `CD276` (B7-H3)**; bulk assay cannot mix with single-cell decoders |
| `k562` | CRISPRi (scRNA) | K562 (CML) | 18,238 | All 4 present | All 5 present | Myeloid/erythroid CML line, not B-ALL |
| `jurkat` | CRISPRi (scRNA) | Jurkat (T-ALL) | 18,238 | All 4 present | All 5 present | T-cell lineage leukemia, not B-cell lineage |
| `hepg2` | CRISPRi (scRNA) | HepG2 (hepatocellular) | 18,238 | All 4 present | All 5 present | Non-hematopoietic epithelial context |
| `rpe1` | CRISPRi (scRNA) | RPE1 (retinal epithelial) | 18,238 | All 4 present | All 5 present | Non-malignant epithelial context |
| `norman` | Combinatorial CRISPRa | K562 | 18,149 | All 4 present | All 5 present | CRISPR activation in CML cells |
| `vcc` | CRISPR knockdown | Human embryonic stem cells | 18,080 | All 4 present | All 5 present | hESC developmental context |
| `parse` | Cytokine stimulation | Parse 10M human PBMCs | 18,330 | All 4 present | All 5 present | Primary immune cells (includes normal B cells, not B-ALL tumor blasts) |
| `dong` | Cytokine stimulation | Dong PBMC cohorts | 14,985 | All 4 present | All 5 present | Primary PBMCs, not malignant B-ALL |
| `tisch` | Clinical TME therapies | TISCH2 single-cell tumor cohorts | 18,542 | All 4 present | All 5 present | Tumor microenvironment clinical cohorts; context-dependent |

### Critical B-ALL Context Caveat

- **No B-ALL-specific pretrained `ExpressionDecoder` exists** in `google/cellgemma-e4b`.
- Decoders trained on K562 (CML), Jurkat (T-ALL), HepG2, RPE1, hESC, or epithelial cancer lines **must not be assumed to produce validated B-ALL predictions**.
- Any Phase 3+ B-ALL application must explicitly treat cross-context decoder outputs as unvalidated hypotheses unless evaluated on held-out B-cell/B-ALL ground truth or paired with a custom assay-matched `ExpressionDecoder` trained on B-cell data.

## 5. Input and Output Format Requirements

- **Wrapper:** `<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n` with `add_special_tokens=False`.
- **Prompt sections (strict fixed order):**
  1. Exact official `PREAMBLE` string from the model card.
  2. Perturbation specification:
     - Small molecules: `Drug name:`, `Drug SMILES:`, `Concentration:` (with units such as `0.5 uM`).
     - Genetic knockdown: `Gene knockdown:` followed by the official knowledge-graph description from `kg_sentences.json` (not bare gene symbol).
     - Cytokines / clinical: `GENE` + `kg_sentences.json` sentence, or plain-text clinical treatment name.
  3. `Source:` space-separated top 1,000 expressed protein-coding genes (uppercase HGNC symbols, descending expression after pseudobulking, library-size normalization, and `log1p`).
  4. `Mean Global prediction:` top 1,000 genes of `max(0, control + mean_delta_global)` for the selected decoder.
  5. `Target:`
- **Recommended generation settings:** `do_sample=True`, `temperature=0.7`, `max_new_tokens=8192` (stochastic output requiring `K` repeated samples to quantify uncertainty).

## 6. Hardware Requirements

- **Phase 0 & Phase 1 (Current):** **No GPU required.** All metadata retrieval, validation, registry exports, and the Streamlit dashboard run on standard CPU laptops and free-tier Streamlit hosting.
- **Phase 3+ Inference (Future):** Full `bfloat16` Stage 1 weights are **15.46 GB** on disk, requiring >= 24 GB GPU VRAM (e.g., L4/A10G/RTX 3090/4090) for comfortable KV-cache headroom during 8,192-token generations, or quantized loading (4-bit/8-bit) on free cloud GPUs (e.g., Google Colab T4 16 GB or Kaggle GPUs). Because `temperature=0.7` requires repeated sampling across genes and drugs, future screening must use tiered prioritization rather than unprioritized genome-wide sweeps.

## 7. Known Scientific and Technical Limitations

1. **RNA-Only Predictions:** CellGemma predicts transcriptional shifts (`+GENE`/`-GENE` mRNA), whereas CAR-T efficacy depends on **cell-surface protein presentation**. Post-translational mechanisms (e.g., *SPPL3* glycosylation/shedding, *CUL1*/*CD81* trafficking) and exon-skipping splicing isoforms remain partially or wholly blind to total gene-level RNA models.
2. **Assay Non-Transferability:** Stage 2 decoders do not transfer across technologies or normalizations (e.g., bulk L1000 vs. scRNA-seq).
3. **Training Data Leakage Risk:** CellGemma was pre-trained on CZ CELLxGENE / HCA / scBaseCount and fine-tuned on Tahoe-100M, SciPlex 3, EmeraldBay, LINCS L1000, Norman, Nadig/Replogle, VCC, Parse, Dong, and TISCH2. Phase 6 evaluations must strictly use held-out splits or independent GEO/clinical B-ALL cohorts not included in fine-tuning.
4. **Research-Only Restriction:** Outputs are strictly preclinical hypotheses; laboratory validation is mandatory.

## 8. Compatibility Summary with Discovered Phase 1 Datasets

- **Directly compatible with existing Stage 2 decoders (for cross-context / reference screening):** Tahoe-100M (`tahoe`), SciPlex 3 / `GSE139944` (`sciplex`), LINCS L1000 `GSE92742`/`GSE70138` (`l1000` — bulk only), Norman `GSE133344` (`norman`), Replogle/Nadig Perturb-seq (`k562`, `jurkat`, `hepg2`, `rpe1`), TISCH2 (`tisch`).
- **Independent validation / B-ALL context datasets requiring preprocessing or custom decoder calibration:** `GSE191007` (BCP-ALL `NUDT21`/`ZNF143` RNA-seq), `GSE255306` (`REH` CD19/CD22-low resistance RNA-seq), `GSE309375` (CART19/CART22 B-ALL scRNA-seq), `GSE342250` (`RHOA` loss / CD19 downregulation), `GSE283984` (CITE-seq B-cell surface protein + RNA), DepMap expression/CN/mutation/proteomics, Human Protein Atlas healthy tissue safety reference.
