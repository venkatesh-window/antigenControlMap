# Phase 6 Supplementary Methods, Audit Protocols, and Laboratory Validation Plan

## 1. Upstream CellGemma (`google/cellgemma-e4b`) Technical Verification

- **Pinned Revision Audited:** `6212145e0131d3744171739ea5232afc6aaa7c76` (`Apache-2.0`).
- **Model Configuration (`config.json` & `generation_config.json`):** `architectures: ["Gemma4ForCausalLM"]`, `model_type: "gemma4_text"`, `hidden_size: 2560`, `num_hidden_layers: 42`, `vocab_size: 282240`, `max_position_embeddings: 131072`, upstream reference `transformers_version: "5.18.0.dev0"` (current PyPI verified `5.27.1`).
- **Two-Stage Execution Protocol:**
  1. Stage 1 consumes exact non-conversational Gemma-4 turn syntax (`<bos><|turn>user\n...\nSource: ...\n\nMean Global prediction: ...\nTarget: <turn|>\n<|turn>model\n` with `add_special_tokens=False`), generating ordered residual `+GENE` / `-GENE` tokens (`temperature=0.7`, `do_sample=True`, `max_new_tokens=8192`).
  2. Baseline control profiles must match training normalization (`log1p` over library-size normalized counts). `convert_log2_baseline_to_log1p()` converts `GSE191007 sgROSA` `log2(CPM+1)` vectors into 10,000-count `log1p` vectors prior to Stage 1 ranking and Stage 2 `ExpressionDecoder` (`input_dim=12`, `hidden_dims=[32, 32, 32]`) forward inference.
  3. Resource gating refuses download whenever CUDA GPU VRAM `< 11.5 GB`, free disk `< 22.0 GB`, or installed `transformers < 5.18.0` (`skipped_model_incompatible` / `skipped_hardware`).

## 2. Dataset Audit & Rejection Criteria (`GSE169152` Case Study)

Before statistical ingestion, supplementary matrices undergo delimiter, scale, and decimal-syntax auditing:
- In `GSE169152_fpkm_genename.txt.gz`, `11,853 / 12,000` (`98.8%`) inspected entries contained multiple `.` delimiters (`681.963.223.297.151`, `112.772.795.401.493`, `943.682.949.564.375`), consistent with locale export converting English decimal points into thousands separators on variable-length floating-point mantissas (`10x` scale ambiguity). Rather than silently guessing decimal placement, the matrix was marked `EXCLUDED_CORRUPTED_DECIMALS`.

## 3. Multi-Preset Six-Pillar Scoring & Sensitivity Formula

Weighted Priority Index `I(p) = clip(min(sum_k w_k^{(p)} * S_k, 0.70), 0.0, 1.0)` across 5 presets from `config/scoring_config.yaml`:
- `primary`: `[0.15, 0.25, 0.15, 0.20, 0.10, 0.15]`
- `equal_weights`: `[0.1667, 0.1667, 0.1667, 0.1667, 0.1666, 0.1666]`
- `experimental_perturbation_heavy`: `[0.20, 0.35, 0.10, 0.15, 0.05, 0.15]`
- `safety_and_selectivity_conservative`: `[0.10, 0.15, 0.15, 0.35, 0.10, 0.15]`
- `surface_protein_strict`: `[0.15, 0.15, 0.30, 0.15, 0.10, 0.15]`

## 4. Proposed Future Wet-Lab Validation Protocol (Not Executed Computationally)

> **Evidence Boundary:** All computational prioritization in this repository derives from public datasets and statistical models. No laboratory experiments have been performed.

### 4.1 Authenticated B-ALL Models & Genetic Baseline Verification
- **Models:** Diploid *CD19* B-ALL cell lines (`NALM-6` WT and engineered promoter-low clones, `REH`, `697`, `SUP-B15`) alongside non-B control `Jurkat` (only as lineage contrast, never B-ALL surrogate).
- **Pre-perturbation Locus QC:** STR authentication, mycoplasma testing, exon 1–5 PCR/Sanger sequencing + copy-number qPCR for *CD19*, *PAX5*, *EBF1*, and *IKZF1* to exclude irreversible *CD19* deletions.

### 4.2 Controls, Perturbations, Dose & Time-Course Design
- **Positive Controls:** Isogenic `NALM-6 WT` high-CD19 comparator and *SPPL3* knockout/rescue benchmark (previously reported surface glycosylation restoration).
- **Negative Controls:** DMSO vehicle (`<= 0.1%` v/v), non-targeting `sgAAVS1` / `shScramble`, and isogenic `NALM-6 CD19-/-` CRISPR KO (essential to measure drug-induced cellular autofluorescence and confirm CAR-T antigen specificity).
- **Dose & Time-Course Matrix:** Sub-IC50 4-point titration (`0.25x`, `0.5x`, `1x`, `2x` IC20 for `Decitabine`, `5-Azacytidine`, `Panobinostat`, `Tucidinostat`, `Belinostat`, `Tirabrutinib`, `Fostamatinib`) assayed at **24h, 48h, and 72h** to capture slow epigenetic demethylation kinetics versus acute toxicity. Genetic perturbations (`PAX5`, `EBF1`, `ZNF143`, `SPPL3`, `NUDT21`) must use inducible dTAG or doxycycline-shRNA with rescue controls (`n >= 3` independent biological passages).

### 4.3 Orthogonal Readouts & Flow-Cytometry Gating Strategy
1. **Transcriptional RNA (`RT-qPCR` + RNA-seq):** Target panel (*CD19*, *CD22*, *MS4A1*, *CD79A*, *CD72*, *PAX5*) normalized to geometric mean of `GAPDH`, `ACTB`, `B2M`.
2. **Total Lysate Protein (Immunoblot):** C-terminal cytoplasmic anti-CD19 antibody comparing immature pre-Golgi vs mature glycosylated bands.
3. **Live-Gated Cell-Surface Epitope Flow Cytometry:** Strict hierarchical gating: `(1) FSC-A/SSC-A singlets -> (2) FSC-H/FSC-A doublet exclusion -> (3) Fixable Viability Dye eFluor 780 negative live gate (>= 70% viable required for valid MFI calling) -> (4) Non-permeabilized live surface staining using CAR-idiotype-matched anti-CD19 (clone FMC63) + CD22 (clone HIB22) + CD20 (2H7)`. Quantify Molecules of Equivalent Soluble Fluorochrome / **Antibodies Bound per Cell (`ABC`)** using BD Quantibrite PE calibration beads and normalize `ABC` to `FSC-A` cell-surface area to control G1 blast enlargement artifacts.

### 4.4 Viability, Off-Target Safety & Functional CAR-T Co-Culture
- Parallel CellTiter-Glo and Annexin V / 7-AAD apoptosis profiling.
- **Drug Washout:** Because HDAC/hypomethylating/BTK/SYK inhibitors directly suppress T-cell signaling (`IKZF1`, `LCK/ITK/SYK`), B-ALL cells must undergo 2x PBS/media washout prior to co-culture with FMC63-41BBz CAR-T vs untransduced donor T-cells (`E:T = 0.25:1, 0.5:1, 1:1, 2:1`, `>= 2` healthy donors, `n >= 3` biological replicates).
- **Secondary Escape & Off-Target Checks:** Simultaneously quantify `CD22`, `MS4A1`, and `CD79A` surface `ABC` at 72h and monitor healthy primary donor T/NK viability (`Annexin V`, CD107a, IFN-gamma ELISA) under residual drug exposure.
- **Statistical Threshold:** Mixed-effects linear model blocking by biological passage and donor, testing `(Treatment vs Vehicle)` with Benjamini-Hochberg `FDR < 0.05` and reporting standardized mean `ABC` fold-change with 95% confidence intervals.
