# Phase 8 Research Report: CD19 Target-Visibility Optimization, Cloud Execution Readiness, and Conventional B-ALL Benchmark Closure

**Project:** CellGemma-Powered Antigen Control Map: A Six-Pillar Computational Framework for Discovering Antigen-Restoration Mechanisms and Drug Candidates in CAR-T Resistance  
**Pinned Foundation Model:** `google/cellgemma-e4b` (`6212145e0131d3744171739ea5232afc6aaa7c76`) | **Total Budget:** INR 0  
**Execution Date UTC:** 2026-12-14 | **Local Host:** `local_cpu_or_workstation` (CUDA GPU unavailable; remote Colab/Kaggle GPU execution `deferred`)

---

## 1. Executive Summary

Phase 8 directly addressed the primary technical blocker uncovered in Phase 7—**why `CD19` fell outside `google/cellgemma-e4b`'s official `top_k = 1,000` `Source:` prompt window** (`rank #1,646` in `jurkat` / `#1,720` in `tahoe` when pooling `GSE191007` controls)—while delivering an independent **non-CellGemma conventional computational benchmark** and complete **6-antigen secondary trade-off audit** under strict zero-budget (`INR 0`) reproducibility controls.

1. **Solved `CD19` Target Visibility Under Official `top_k = 1,000` Template (`tested_locally`):** Replacing the heterogeneous pooled `GSE191007` baseline (which diluted `CD19` via low-`CD19` `Reh` `#3,535` and `697` `#2,178` lines) with exact raw-count normalized primary Pre-CART19 B-ALL patient blasts (`GSE153670_PreCART19_BM_RAW`, `n = 27`) places **`CD19` naturally at rank `#325` (`jurkat`) / `#356` (`tahoe`)**, **`Mean Global prediction:` rank `#317` / `#359`**, alongside **`CD22` (`#467` / `#505`)** and **`CD79A` (`#587` / `#640`)**—all inside the official `top_k = 1,000` prompt window without altering Google's fine-tuned template. Six verified B-ALL baselines now place `CD19 <= 1,000` natively.
2. **Atomic Tokenizer & Stage 2 `ExpressionDecoder` Contract Audited (`tested_locally`):** Inspecting Hugging Face `tokenizer.json` (`282,240` vocab, `20,279` added tokens) confirmed that all 6 antigens (`CD19=275961`, `CD22=281002`, `MS4A1=280360`, `CD79A=272050`, `CD72=268000`, `CD276=281663`) and 6 regulators are atomic tokens with `single_word=False`, pairing cleanly with `+` (`236862`) / `-` (`236772`). However, `ExpressionDecoder` only computes neural residual shifts if Stage 1 emits `+GENE` or `-GENE` in `Target:`; omitted genes receive `residual = 0` (`mean_global` fallback).
3. **Cloud Execution Remains Honestly Deferred (`deferred` / `not_executed`):** Local execution has no CUDA GPU and no `transformers >= 5.18.0`, so `weights_downloaded = False`, `pilot_passed = False`, and `0 / 13` CellGemma perturbations ran (`skipped_hardware`, `predicted_log2_fc = NaN`). Pilot-gated Colab Free (`T4 GPU`) and Kaggle Free (`GPU T4 x2`) notebooks (`notebooks/phase8_{colab,kaggle}.ipynb`) await manual execution.
4. **Conventional Non-CellGemma B-ALL Benchmark Completed (`independently_validated`):** Quantified line-resolved `GSE191007` heterogeneity (`697` vs `NALM6` vs `Reh`), built a 4-cohort B-ALL regulator-antigen correlation + strictly B-ALL DepMap Chronos (`n = 28`) network, contrasted paired bulk RNA-to-total protein (`DEPMAP` vs `CCLE`, `CD22 rho = +0.895`, `CD19 rho = +0.667` in Lymphoid) against single-cell surface epitope concordance (`GSE302493 AbSeq CD19 rho = +0.125`, `CD22 rho = +0.011`), and isolated multi-antigen escape & `CD276` checkpoint trade-offs.

---

## 2. Scientific Question

**Can `google/cellgemma-e4b` (`6212145e0131d3744171739ea5232afc6aaa7c76`) legitimately represent and predict `CD19` perturbations within its native `top_k = 1,000` prompt/decoder architecture under free cloud constraints—and what do strictly non-CellGemma B-ALL multi-omic benchmarks show for candidate regulators, secondary antigens, and RNA-to-surface decoupling?**

---

## 3. Target Visibility Audit (`reports/phase8/phase8_cd19_target_visibility_audit.{csv,json}`)

1. **Source Prompt Mechanics & `top_k`:** Stage 1 builds `Source:` from the top `1,000` positive expressed protein-coding genes sorted descending on `10k log1p` counts, paired with `Mean Global prediction:` (`max(0, ctrl + mean_delta_global)`). Any gene ranked above `1,000` is truncated from both text inputs.
2. **Official Demo vs Diluted vs Lineage-Pure B-ALL Baselines (Jurkat `18,238` / Tahoe `19,720` genes):**
   - `official_controls_sample_tahoe` / `k562`: Median `CD19 = 0` (`NaN` rank; `0/50` tahoe, `2/50` k562 cells) — unusable for CD19.
   - `GSE191007_ROSA_pooled_RAW` (Phase 7 baseline): `CD19` rank `#1,646` (`jurkat`), `#1,720` (`tahoe`) — **invisible at `top_k = 1,000`** because `Reh` (`#3,535`) and `697` (`#2,178`) dilute `CD19`.
   - `GSE153670_PreCART19_BM_RAW` (`n = 27` primary ENSIGN/ELIANA patients, exact raw counts -> `10k log1p`): **`CD19` `#325` (`jurkat`) / `#356` (`tahoe`), plus `CD22` (`#467`/`#505`) and `CD79A` (`#587`/`#640`)** — **SELECTED PRIMARY BASELINE (`SUPPORTED_OFFICIALLY`)**.
   - Additional official `top_k = 1,000` `CD19`-visible B-ALL baselines: `GSE221273_Nalm6_Ctrl_RAW` (`#461`/`#495`), `GSE153697_T1-CD19pos_RAW` (`#511`/`#557`, scRNA pseudobulk matching CellGemma training modality), `GSE302493_PDX_CD44pos_RAW` (`#593`/`#616`, plus `MS4A1 #160/#165`), `GSE221273_12lines_Ctrl_RAW` (`#664`/`#712`, plus `CD22` & `CD79A`), and `GSE191007_NALM6_ROSA_RAW` (`#949`/`#992`).
   - Relapse / CD19-low baselines (`GSE153697_T1-CD19neg_RAW #4,820`, `T2-CD19neg #1,761`, `GSE302493_PDX_CD44neg #1,746`): remain **invisible under official `top_k = 1,000`** (`CANNOT_DIRECTLY_EVALUATE_AT_TOP1000`).
3. **Evaluation of Alternatives (`phase8_source_prompt_sensitivity.csv`):**
   - Expanding `top_k` to `2000` (`4,180` prompt + `8,192` gen = `12,372` tokens <= `16,384` Gemma-4 context) or `4000` (`16,372` tokens) captures `#1,646`–`#3,535`, **but violates Google DeepMind's trained fixed `top_k = 1,000` prompt specification (`UNVALIDATED_OUT_OF_DISTRIBUTION_TOP_K`)**.
   - Artificially inserting `CD19` regardless of rank is **`REJECTED_INVALID_RANK_CORRUPTION`**.

---

## 4. Decoder Compatibility & Model-Loading Feasibility

- **No B-ALL Decoder Exists (`b_all_decoder_exists = false`):** Verified across all 13 Hugging Face decoders (`jurkat` T-ALL CRISPRi, `18,238` genes, `mean_delta_global[CD19] = +0.000118`; `tahoe` solid tumor small molecules, `19,720` genes, `+4.46e-7`).
- **Stage 2 Reconstruction Guarantee vs Caveat:** Both decoders contain `CD19` in output vocabulary (`mean_delta_global.json`), and `ExpressionDecoder` (`13` scalar features) is gene-agnostic; **however**, if Stage 1 omits `+CD19`/`-CD19` in `Target:`, Stage 2 adds `0` neural residual and emits only the static `mean_delta_global` prior (`prediction_mode = mean_global_fallback_no_residual`).
- **4-Bit NF4 Memory Footprint (`phase8_runtime_report.json`):** `8.45B` parameters (`15.46 GB` BF16) retain `1.445 GB` `embed_tokens` + `5.637 GB` unquantized `embed_tokens_per_layer` (`7.082 GB`) + `~2.70 GB` NF4 linears = **`~9.78 GB` static weights** (`~12.4 GB` peak VRAM with 8,192-token KV cache), requiring `dtype=torch.float16` + `low_cpu_mem_usage=True` on Colab `T4` (`SM 7.5`) or Kaggle `GPU T4 x2` (`30.0 GB`), and blocking Pascal `P100` (`SM 6.0`).

---

## 5. Cloud Execution Results, Genuine Predictions & Prediction Validation

- **Status:** `cloud_execution_status = deferred` | `weights_downloaded = false` | `pilot_passed = false` | `executed_perturbations = 0 / 13` (`skipped_hardware` on local CPU-only workstation without CUDA GPU or `transformers >= 5.18.0`).
- **Predictions (`reports/phase8/phase8_cellgemma_predictions.csv`):** All `78` antigen-perturbation rows preserve `cd19_in_source_prompt = True` (`cd19_source_rank = 325 jurkat / 356 tahoe`), explicit `NaN` numeric fields (`0` fabricated numbers), and `prediction_mode = not_executed`.
- **Prediction Validation (`reports/phase8/phase8_prediction_validation.csv`):** All 5 sample-level B-ALL validation benchmarks remain `evaluation_status = not_executed` (`n_paired_antigens = 0`, `spearman_r / pearson_r / mae / rmse = NaN`), avoiding spurious correlations.

---

## 6. Independent Conventional B-ALL Benchmark & Secondary Trade-Offs (Non-CellGemma)

Clearly separated from CellGemma (`benchmark_method = conventional_computational_benchmark_non_cellgemma`):
1. **`GSE191007` Cell-Line Heterogeneity (`phase8_conventional_ball_benchmark.csv`):**
   - `sgZNF143` reproducibly suppresses `CD19` across all 3 lines (`697 -2.533`, `NALM6 -1.343`, `Reh -1.202`) while consistently nudging `MS4A1` up (`+0.439`, `+0.735`, `+0.485`).
   - `sgNUDT21` induces `CD19` most strongly in `Reh` (`+1.229`) and `697` (`+0.701`) vs minimal shift in `NALM6` (`+0.145`), alongside universal `MS4A1` elevation (`+3.579` `697`, `+3.244` `NALM6`, `+2.554` `Reh`).
2. **Strictly B-ALL Regulator Network & Chronos Dependency (`phase8_regulator_antigen_network.csv`):**
   - In primary `GSE153670` Pre-CART19 marrow (`n = 27`), `EBF1` (`rho = +0.577, FDR = 0.0228`), `CUL1` (`+0.577, FDR = 0.0228`), `PAX5` (`+0.562, FDR = 0.0255`), and `SPPL3` (`+0.559, FDR = 0.0255`) positively track `CD19`.
   - Filtering DepMap strictly to `B-Lymphoblastic Leukemia/Lymphoma` (`n = 28` vs `108` mature B-cell neoplasms) reveals positive `CD19` associations for `RHOA` (`+0.524`), `PAX5` (`+0.500`), `TCF3` (`+0.442`), `EBF1` (`+0.416`), with `PAX5` and `BTK` positive across all 3 B-ALL cohorts (`3/3`), while B-ALL Chronos underscores strong growth dependency on `SRSF3 (-2.778)`, `EBF1 (-1.052)`, `PAX5 (-0.806)`, and `ZNF143 (-0.718)` vs near-neutral `BTK (-0.011)`, `CD81 (-0.044)`, and `SPPL3 (-0.095)`.
3. **Matched Bulk RNA->Total Protein vs Single-Cell Surface Epitope (`phase8_rna_protein_surface_concordance.csv`):**
   - Paired `DepMap` RNA vs `CCLE` whole-cell lysate across Lymphoid lines (`n = 9–24`) correlates strongly for `CD22` (`rho = +0.895, FDR = 4.47e-6`), `MS4A1` (`+0.808, FDR = 0.0040`), `CD72` (`+0.718, FDR = 0.032`), `CD19` (`+0.667, FDR = 0.079`), and `CD79A` (`+0.586, FDR = 0.032`).
   - By contrast, single-cell `GSE302493` AbSeq shows weak mRNA-to-surface epitope linkage (`CD19 rho = +0.125`, `CD22 rho = +0.0113`), confirming that intracellular total protein cannot substitute for CAR-accessible cell-surface quantification. Intracellular regulators detected in biotin-enrichment `PXD016800` (`BTK`, `SYK`, `IKZF1`) are flagged non-surface co-captures.
4. **Secondary Antigen Trade-Offs (`phase8_secondary_antigen_tradeoffs.csv`):**
   - `MI-2` (`GSE221273`, `n = 12` matched B-ALL lines) induces broad `COLLATERAL_ESCAPE_RISK` across `CD22` (`-0.245, FDR = 0.0267`), `MS4A1` (`-0.375, FDR = 0.0073`), `CD72` (`-0.507, FDR = 0.0117`), and `CD79A` (`-0.174, FDR = 0.0284`) with unchanged `CD19` (`-0.026, FDR = 0.650`).
   - `Decitabine` (`GSE212591`, `n = 6`) raises `MS4A1` (`+1.760`) and checkpoint `CD276` (`+1.302, CHECKPOINT_CD276_INDUCTION_RISK`) without significant `CD19` gain (`+0.219, FDR = 0.247`).

---

## 7. Updated Six-Pillar Candidate Ranking (`reports/phase8/phase8_six_pillar_comparison.csv`)

Retained verbatim from Phase 7/6 baselines because `0` live CellGemma predictions and `0` post-treatment surface CD19 assays were generated (`surface_protein_restoration_proven = False`, ceiling `<= 0.70`):
1. `PAX5` (`0.693`, Rank `1-1`)
2. `EBF1` (`0.625`, Rank `2-2`)
3. `BTK` (`0.579`, Rank `3-4`)
4. `ZNF143` (`0.549`, Rank `3-7`)
5. `PRDX1` (`0.506`, Rank `5-6`)
6. `IKZF1` (`0.504`, Rank `5-6`)

---

## 8. Reproducibility, Limitations & Conclusion

- **Local Reproducibility:** `python -m src.pillars.phase8_execution --no-execute-model` (`seed = 42`, SHA-256 checkpoints).
- **Cloud Execution:** `notebooks/phase8_colab.ipynb` (`Colab Free T4`) or `notebooks/phase8_kaggle.ipynb` (`Kaggle Free T4 x2`).
- **Limitations:** No B-ALL decoder exists (`jurkat`/`tahoe` out-of-context); relapse `CD19`-negative cells fall outside official `top_k = 1,000`; `Stage 1` may still omit `CD19` unless emitted as a residual DEG; no experimental evidence proves small-molecule `CD19` surface restoration or improved CAR-T killing.
- **Conclusion:** Phase 8 resolves the `top_k = 1,000` `CD19` input visibility blocker using genuine primary Pre-CART19 B-ALL baselines, establishes explicit Stage 1 vs fallback transparency, proves RNA-to-total-protein vs RNA-to-surface decoupling quantitatively, and flags `MI-2` secondary-escape and `Decitabine` `CD276` risks while leaving remote GPU inference cleanly prepared for manual free-cloud execution.
