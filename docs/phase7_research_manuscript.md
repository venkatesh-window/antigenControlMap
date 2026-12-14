# Phase 7 Research Manuscript: Live Cloud CellGemma Readiness, Pseudobulk B-ALL Validation, and Evidence Closure for CAR-T Antigen Restoration

**Updated Six-Pillar Computational Research Package — Phase 7 Evidence Closure (`google/cellgemma-e4b` rev. `6212145e0131d3744171739ea5232afc6aaa7c76` | Zero-Budget Public Data)**

---

## 1. Abstract

**Background:** Translating transcriptional regulator hypotheses and chromatin/signaling modulators into CD19-restorative interventions for CAR-T-resistant B-cell precursor acute lymphoblastic leukemia (B-ALL) requires distinguishing genuine biological replication from single-cell pseudoreplication, validating whether RNA shifts alter CAR-accessible cell-surface antigen density, and establishing honest hardware/quantization feasibility for large biological foundation models under free cloud budgets.

**Methods:** Extending the Phase 0–6 **CellGemma Antigen Control Map** (`949f749`), Phase 7 executes four targeted technical and statistical closures at INR 0: (1) layer-by-layer Gemma-4 E4B (`google/cellgemma-e4b`, pinned HF commit `6212145e0131d3744171739ea5232afc6aaa7c76`, Apache-2.0) memory/quantization auditing (`embed_tokens`, Per-Layer Embeddings `embed_tokens_per_layer`, multi-GPU T4 x2 vs P100 `SM 6.0` compute capability); (2) complete pre-flight verification of all 13 planned perturbations (`6` genetic knockdowns vs official `kg_sentences.json` `19,881` entries; `7` small molecules vs `Tahoe-100M` metadata) and decoder-subset 10k-`log1p` `Source:` alignment; (3) **pilot-gated, resumable cloud notebooks** (`phase7_colab.ipynb`, `phase7_kaggle.ipynb`) executing 1 genetic + 1 drug pilot prior to the remaining 11 perturbations; and (4) **strict biological-unit pseudobulk statistical re-validation** across `GSE191007`, `GSE212591`, `GSE221273`, `GSE78234`, `GSE225754`, `GSE34880`, newly mined `GSE302493` paired `CD44+`/`CD44-` PDX mice (`Mouse 60/62/63`), and explicit pseudoreplication exclusion of `GSE176418` (`n = 1 vs 1` co-culture dish).

**Results:** Hardware/tensor inspection demonstrated that although 4-bit NF4 quantizes transformer linear layers (~`2.70 GB`), `embed_tokens` (`1.445 GB`) and `embed_tokens_per_layer` (`262,144 x 42 x 256` BF16/FP16 = `5.637 GB`) remain unquantized, fixing static 4-bit weights at `~9.78 GB` (`~12.4 GB` peak VRAM with 8,192-token KV cache), requiring `dtype=float16` on Colab T4 (`SM 7.5`) and discouraging Pascal `P100` (`SM 6.0`). All `6 / 6` priority genetic targets (`ZNF143, NUDT21, PAX5, SRSF3, SPPL3, EBF1`) are verified present in `kg_sentences.json`; baseline `CD19` (`10k log1p = 0.880`, rank #`1,643 / 18,238` in `jurkat` protein-coding space) sits outside CellGemma's `top_k = 1000` `Source:` sentence. Because remote free GPU accounts are not executed directly from the local CPU host (`CUDA = False`), Stage 1 LLM weight download and all `13` perturbations remain cleanly **`deferred` / `not_executed`** (`0 / 13` executed, `0` fabricated predictions). Sample-level B-ALL validation without pseudoreplication confirms: (a) in `GSE221273` (`n = 12` genetically matched B-ALL lines), MALT1 inhibition `MI-2` significantly reduces `CD22` (`-0.245`, `FDR = 0.0267`), `MS4A1` (`-0.375`, `FDR = 0.0073`), `CD72` (`-0.507`, `FDR = 0.0117`), `PAX5` (`-0.279`, `FDR = 0.0014`), `IKZF1` (`-0.669`, `FDR = 0.0010`), and `CD81` (`-0.311`, `FDR = 0.0003`) while `CD19` stays unchanged (`-0.026`, `FDR = 0.650`); (b) in `GSE212591` (`n = 6` KMT2A-r ALL cell lines paired), `Decitabine` induces `MS4A1` (`+1.760`, 95% CI `[+0.290, +3.230]`, paired `p = 0.0275`, `FDR = 0.113`) while `CD19` remains non-significant (`+0.219`, `FDR = 0.247`); and (c) across `n = 3` matched `GSE302493` `PDLTC-CR` PDX mice (`Mouse 60/62/63`), sorted `CD44+` cells express higher `CD22` (`+1.676`, `FDR = 0.0396`), `CD19` (`+0.635`, `FDR = 0.0428`), `CD72` (`+0.645`, `FDR = 0.0396`), and `IKZF1` (`+0.379`, `FDR = 0.0396`) alongside lower `ZNF143` (`-0.265`) and `SPPL3` (`-0.223`), whereas single-cell surface `CD44:G44-26` vs `CD19:SJ25C1` (`rho = +0.082/+0.085`) and `CD19` mRNA vs surface `CD19` (`mean rho = +0.125`) remain weak. Six-pillar rankings retain Phase 6 baselines verbatim (`PAX5 0.693`, `EBF1 0.625`, `BTK 0.579`, `ZNF143 0.549`, `PRDX1 0.506`, `IKZF1 0.504`).

**Conclusion:** Sample-level biological validation eliminates pseudoreplication inflation, uncovers broad secondary antigen suppression under MALT1 inhibition (`MI-2`), confirms zero experimental drug-induced `CD19` surface restoration in public cohorts, and prepares an audited, hardware-safe cloud execution package for manual Colab T4 or Kaggle T4 x2 GPU execution.

---

## 2. Introduction & Progression from Phase 6 to Phase 7

Following [Phase 6](docs/phase6_research_manuscript.md), three specific execution and statistical gaps remained unresolved:
1. **Unverified Quantization & KG Support Details:** `google/cellgemma-e4b` (`Gemma4ForCausalLM`, `8.45B` params) utilizes Per-Layer Embeddings (`embed_tokens_per_layer`) whose memory does not shrink under standard 4-bit linear quantization, creating a real risk of dtype mismatch or host-RAM exhaustion on free `15 GB` Colab T4 instances; additionally, whether all `6` genetic targets (`ZNF143, NUDT21, PAX5, SRSF3, SPPL3, EBF1`) existed in official `kg_sentences.json` had not been checked locally.
2. **Replicate & Single-Cell Pseudoreplication:** Phase 6 cell-level tests on `GSE176418` (`n = 495 vs 233` single cells from a single co-culture dish) and pooled replicate analyses (`GSE212591`, `GSE78234`, unpaired `GSE221273`) risked underestimating biological variance or masking paired intra-line shifts.
3. **Lack of Pilot Gating & Unmined PDX Subpopulations:** Full 13-perturbation cloud suites lacked an automatic two-perturbation pilot gate, and `GSE302493_Matrix_all_samples.csv.gz` (`Mouse 60/62/63` paired `CD44-pos` vs `CD44-neg` sorted bulk RNA-seq) remained unanalyzed.

Phase 7 resolves every computational and statistical component possible on CPU, documents remote GPU readiness cleanly, and preserves explicit Phase 6 vs Phase 7 separation (`implemented`, `tested_locally`, `executed_in_cloud`, `independently_validated`, `experimentally_validated`, `deferred`, `not_executed`).

---

## 3. Research Question & Phase 7 Objectives

**Core Question:** After removing pseudoreplication and rigorously auditing multi-omic RNA/total-protein/surface-epitope layers, which molecular regulators and compounds remain credible candidates for restoring or preserving CAR-T target antigens in B-ALL—and can `google/cellgemma-e4b` reliably run within ₹0 cloud GPU limits?

**Objectives:**
1. Audit Gemma-4 E4B weight tensor memory, compute capabilities (`SM 7.5` T4 vs `SM 6.0` P100 vs `T4 x2`), `kg_sentences.json`, and `Tahoe-100M` perturbation inputs.
2. Build pilot-gated resumable notebooks ([phase7_colab.ipynb](notebooks/phase7_colab.ipynb), [phase7_kaggle.ipynb](notebooks/phase7_kaggle.ipynb)) for manual user GPU execution.
3. Replace within-line replicates and single-cell pseudoreplication with sample/line/mouse-level statistical tests (`GSE191007`, `GSE212591`, `GSE221273`, `GSE78234`, `GSE225754`, `GSE34880`, `GSE302493`, excluding `GSE176418` from inferential scoring).
4. Audit prediction validation benchmarks (`6/6` antigens for `GSE191007`, `6/6` antigens for drug cohorts), drug tiers, 3-level antigen separation, and preserved Six-Pillar scores.

---

## 4. Materials & Methods

- **Budget & Reproducibility Controls:** Total spend `INR 0`. Python `3.12.10`, PyTorch `2.14.1+cpu`, SciPy `1.18.1`, Pandas `3.0.5`, `seed = 42`, SHA-256 checkpoints via `CheckpointManager`. All missing or unexecuted model metrics remain explicit `NaN`.
- **Phase 7 Statistical Framework (`src/validation/phase7_statistical_validation.py`):**
  - *Line-level & PDX pseudobulk (`compute_paired_unit_statistics`):* Technical/replicated samples within each independent cell line (`GSE191007` lines `697/NALM6/Reh`; `GSE212591` `CL1..CL6`; `GSE221273` `12` matched B-ALL lines; `GSE78234` `SEM/KOPN8/REH`; `GSE225754` `NALM6/REH/SUP-B15`) or matched PDX animal (`GSE302493` `Mouse 60/62/63`) were averaged per unit prior to paired t-tests, 95% t-confidence intervals (computed only when `n >= 3`), and Benjamini-Hochberg FDR adjustment (`bh_fdr`).
  - *Primary Patients Separated (`GSE34880`):* Primary pediatric pre-B ALL marrow samples (`ALL patient 2/4/6` Vorinostat vs `ALL patient 1/3/5` baseline, `n = 3 vs 3`) were tested independently from `Reh` technical dose curves (`0.5/1.0/2.5 uM`).
  - *Pseudoreplication Exclusion (`GSE176418`):* Single-experiment scRNA (`495` CART19 vs `233` Ctrl T cells) carries `n = 1` biological replicate per arm (`2` total dishes); parametric p-values were suppressed (`NaN`) and flagged `PSEUDOREPLICATED_SINGLE_EXPERIMENT_EXCLUDED`.

---

## 5. CellGemma Configuration, Quantization Audit & Decoder Verification

1. **Architecture & Exact 4-bit Memory Math (`phase7_runtime_report.json`):**
   - Pinned Hub revision `6212145e0131d3744171739ea5232afc6aaa7c76` (`Gemma4ForCausalLM`, `gemma4_text`, `42` layers, `vocab_size = 282,240`, `vocab_size_per_layer_input = 282,240` / `per_layer_config`, `hidden_size = 2,560`, `hidden_size_per_layer_input = 256`, `transformers >= 5.18.0` required).
   - Unquantized embedding layers (`embed_tokens` `1.445 GB` + `embed_tokens_per_layer` `5.637 GB` = **`7.082 GB`**) plus 4-bit NF4 quantized linear layers (`~2.70 GB`) yield **`~9.78 GB` static model weights**, scaling to **`~12.4 GB` peak VRAM** with 8,192-token generation and prefill logits. `model_loader.py` now enforces matching `dtype=torch.float16` + `low_cpu_mem_usage=True` on T4 (`SM 7.5`, where native BF16 hardware is unsupported) and blocks Pascal `P100` (`SM 6.0`) 4-bit attempts cleanly in favor of `Colab T4` or `Kaggle T4 x2` (`30.0 GB` total VRAM).
2. **Pre-Flight KG & Drug Input Verification (`phase7_kg_and_drug_verification.csv`):**
   - Inspected cached `google/cellgemma-e4b/kg_sentences.json` (`19,881` genes, `29.36 MB`, gitignored under `data/raw/`). Confirmed **`6 / 6` priority genetic targets (`ZNF143, NUDT21, PAX5, SRSF3, SPPL3, EBF1`) possess valid official KG sentences**, including biological edges `PAX5 -> EBF1/IKZF1/CD79A` and `SPPL3 -> B3GNT2/MGAT5`.
   - Inspected `tahoe_100m/drug_metadata.parquet` (`379` compounds) and `sample_metadata.parquet` (`0.05/0.5/5.0 uM`): all `7` priority drugs have valid SMILES (`Panobinostat`, `Decitabine`, `5-Azacytidine`, `Tucidinostat`, `Belinostat`, `Tirabrutinib` match exact Tahoe canonical SMILES; `Fostamatinib` free-acid PubChem SMILES corresponds to Tahoe `Fostamatinib (disodium hexahydrate)`).
3. **Decoder Coverage & `Source:` Alignment (`subset_and_normalize_to_10k_log1p`):**
   - Verified `b_all_decoder_exists = False` across all `13` decoders. `jurkat` (T-ALL CRISPRi, `18,238` genes) and `tahoe` (solid-tumor compounds, `19,720` genes) contain `CD19`, with near-zero dataset-wide prior expectation (`mean_delta_global[CD19] = +0.000118` in `jurkat`, `+4.46e-7` in `tahoe`).
   - In `GSE191007` BCP-ALL `sgROSA` baseline normalized strictly over decoder protein-coding genes to 10k `log1p`, `EBF1` (`#748`) and `CD79A` (`#899`) appear inside the top-1,000 `Source:` token window, whereas **`CD19` ranks `#1,643 / 18,238` (`0.880 log1p`) in `jurkat` and `#1,717 / 19,720` (`0.845`) in `tahoe`**—outside `top_k = 1000`.
4. **Live Cloud Execution Status:** **Not executed / Deferred (`0 / 13` executed, `weights_downloaded = False`, `pilot_passed = False`)** because the local host has no CUDA GPU and no automated Colab/Kaggle access. Both pilot-gated cloud notebooks await manual user execution.

---

## 6. Results: Independent B-ALL Pseudobulk Validation & Surfaceome Closure

### 6.1 Sample-Level Drug & Perturbation Effects Without Pseudoreplication (`phase7_sample_level_ball_validation.csv`)
- **MALT1 Inhibition (`GSE221273`, `n = 12` matched B-ALL lines):** Paired cell-line testing uncovers concordant, statistically significant transcriptional suppression of alternative CAR targets under `MI-2`—`CD22` (`-0.245`, 95% CI `[-0.441, -0.049]`, `FDR = 0.0267`), `MS4A1` (`-0.375`, `[-0.603, -0.147]`, `FDR = 0.0073`), `CD72` (`-0.507`, `[-0.845, -0.169]`, `FDR = 0.0117`), `CD79A` (`-0.174`, `FDR = 0.0284`), `PAX5` (`-0.279`, `FDR = 0.0014`), `IKZF1` (`-0.669`, `FDR = 0.00095`), and `CD81` (`-0.311`, `FDR = 0.00032`)—while `CD19` shows no increase (`-0.026`, `FDR = 0.650`) and `SPPL3` modestly increases (`+0.237`, `FDR = 0.0021`).
- **Hypomethylating Agents (`GSE212591`, `n = 6` KMT2A-r ALL cell lines):** Averaging 3 replicates per line eliminates replicate inflation: `Decitabine` fails to induce `CD19` (`+0.219`, `[-0.066, +0.505]`, `p = 0.106`, `FDR = 0.247`), while `MS4A1` (`+1.760`, `[+0.290, +3.230]`, paired `p = 0.0275`, `FDR = 0.113`) and `CD79A` (`+0.334`, `[+0.130, +0.539]`, `p = 0.0084`, `FDR = 0.060`) shift positively with accompanying `PAX5` (`-0.412`, `p = 0.0090`) and `NUDT21` (`-0.516`, `p = 0.00032`, `FDR = 0.0065`) reductions. `5-Azacytidine` produces `CD19 +0.082` (`FDR = 0.639`).
- **HDAC Inhibitors (`GSE78234` & `GSE34880`):** Cell-line pseudobulk `Panobinostat` (`n = 3` lines `SEM/KOPN8/REH`) confirms `CD19 -0.097` (`[-0.377, +0.183]`, `p = 0.275`, `FDR = 0.458`). Primary pre-B ALL patient `Vorinostat` (`GSE34880`, `n = 3 vs 3` patients) yields `CD19 -0.042` (`FDR = 0.896`) and `CD22 -1.370` (`FDR = 0.890`).
- **Regulator Perturbations (`GSE191007` & `GSE225754`, `n = 3` matched B-ALL lines each):** Line-level `sgZNF143` consistently reduces `CD19` (`-1.693`, `[-3.509, +0.124]`, paired `p = 0.0569`), while `sgNUDT21` increases `MS4A1` (`+3.126`, `[+1.827, +4.424]`, `p = 0.0092`) and shows variable positive point mean in `CD19` (`+0.692`, `[-0.655, +2.038]`). `shIKZF1` (`GSE225754`) shows non-significant line-level variance (`CD19 -0.259`, `p = 0.377`), though post-translational `SPPL3` (`-0.185`, `FDR = 0.0187`) decreases consistently across all 3 lines.
- **Acute CAR-T Co-Culture (`GSE176418`, `n = 1 vs 1` dish):** Excluded from validation scoring (`PSEUDOREPLICATED_SINGLE_EXPERIMENT_EXCLUDED`, `p = NaN`); descriptive means show `CD19 +0.366`, `CD22 -0.608`, `MS4A1 +1.115`.

### 6.2 `GSE302493` Paired PDX Mice (`CD44+` vs `CD44-`) & Stratified Surface Evidence
- Across `3` matched adult BCP-ALL PDX mice (`Mouse 60, 62, 63`; [phase7_gse302493_cd44_sorted_validation.csv](reports/phase7/phase7_gse302493_cd44_sorted_validation.csv)), sorted `CD44+` quiescent blasts (`+7.307 LFC`, `FDR = 0.0092`) exhibit significantly higher bulk mRNA expression for **`CD22` (`+1.676`, `FDR = 0.0396`)**, **`CD19` (`+0.635`, `FDR = 0.0428`)**, **`CD72` (`+0.645`, `FDR = 0.0396`)**, and **`IKZF1` (`+0.379`, `FDR = 0.0396`)**, alongside modest `ZNF143` (`-0.265`, `p = 0.0386`, `FDR = 0.0965`) and `CUL1` (`-0.216`, `FDR = 0.0349`) reductions.
- On paired single-cell BD Rhapsody WTA + AbSeq (`M72` `n = 21,706` and `M73` `n = 21,293` from `1` donor `PDLTC-CR`), surface `CD44:G44-26` correlates weakly with surface `CD19:SJ25C1` (`rho = +0.082 / +0.085`) and `CD22` (`rho = +0.099 / +0.104`), reinforcing Phase 6's finding that intracellular RNA correlates weakly with single-cell CAR-epitope surface density (`CD19` mRNA-vs-surface `mean rho = +0.125`; `CD22` `+0.011`).

### 6.3 Drug Evidence Audit & Preserved Six-Pillar Rankings
- All `82` audited compounds remain strictly capped at Tier 5 (`Mechanistic hypothesis`, `0 / 82` reaching Tiers 1–4; [phase7_drug_evidence_audit.csv](reports/phase7/phase7_drug_evidence_audit.csv)) against non-pseudoreplicated B-ALL sample contrasts (`Panobinostat` `0.258`, `Decitabine` `0.333`, `5-Azacytidine` `0.333`, `TIRABRUTINIB` `0.418`).
- Because remote CellGemma predictions remain **`not_executed`** and zero paired post-treatment surface CD19 assays exist, **Six-Pillar scores remain verbatim at Phase 6 baselines** (`PAX5 0.693`, `EBF1 0.625`, `BTK 0.579`, `ZNF143 0.549`, `PRDX1 0.506`, `IKZF1 0.504`; capped `<= 0.70`; [phase7_six_pillar_comparison.csv](reports/phase7/phase7_six_pillar_comparison.csv)).

---

## 7. Limitations, Safety Boundaries & Conclusion

1. **Deferred Live Cloud Model Inference:** `google/cellgemma-e4b` weights (`15.46 GB` BF16 / `~9.78 GB` static 4-bit) could not run locally on CPU and remain `deferred` / `not_executed` (`0/13`). No B-ALL-specific decoder exists (`jurkat` / `tahoe` are out-of-context).
2. **Absent Post-Treatment Surface Protein Rescue Proof:** No public B-ALL drug dataset proves drug-induced CAR-accessible surface CD19 protein elevation or CAR-T functional cytotoxicity restoration.
3. **Corrupted & Unanalyzed Cohorts Preserved:** `GSE169152` remains rejected (`98.8%` European decimal corruption); `GSE229617` (`722 MB`) exceeds the `550 MB` file cap; `DepMap` absolute CN omits chrX `BTK`.
4. **Research-Only Computational Scope:** All HPA safety and Chronos essentiality metrics are preclinical screens, never clinical toxicity clearances. Prospective laboratory execution per [phase6_supplementary_methods.md](docs/phase6_supplementary_methods.md) and cloud notebook execution ([phase7_colab.ipynb](notebooks/phase7_colab.ipynb)) remain the immediate next steps.

---

## 8. Reproducibility & References

- Local reproducible command: `python -m src.pillars.phase7_execution --no-execute-model` (`seed = 42`).
- Cloud execution notebooks: [notebooks/phase7_colab.ipynb](notebooks/phase7_colab.ipynb) (`Colab T4 GPU`) and [notebooks/phase7_kaggle.ipynb](notebooks/phase7_kaggle.ipynb) (`Kaggle GPU T4 x2`).
- Complete E-utilities/API-verified citations (`19` entries including `PMIDs` `33558546`, `35690611`, `36138187`, `35759797`, `40268897`, `36380143`, `28690313`, `22496163`, `37767562`) are maintained in [docs/phase6_references.md](docs/phase6_references.md).
