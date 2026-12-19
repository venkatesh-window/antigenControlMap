# Phase 15 Baseline Audit

**Audited Repository:** `https://github.com/venkatesh-window/antigenControlMap` (`main` branch)  
**Exact Starting Commit:** `007bce36c8b755dac3b7da9d50c4d047324e0034` (`feat: implement phase14 car-t dataset integration, multimodal analysis and platform upgrade`)  
**Previous Phase 13 Base:** `e20e5c1` | **Phase 12 Base:** `2ed3a48` | **Phase 11:** Confirmed absent (0 commits, 0 artifacts)  
**Total Budget:** INR 0 | **Audit Date (UTC):** `2026-12-19`

## 1. Existing Documents & Artifacts Inspected

- `PHASE14_FINAL_REPORT.md` — 21-item report confirming `27` cataloged datasets (`22 ANALYSED`, `4 BLOCKED`, `1 ACCESS_VERIFIED`), `93` passing tests, `HTTP_STATUS=200`, `0` CellGemma GPU executions, `0` wet-lab validations.
- `CELLGEMMA_INFERENCE_REPORT.md` — confirms `google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76` remained `NOT EXECUTED` (`BLOCKED_LOCAL_HARDWARE_AND_NO_B_ALL_DECODER`), `0/12` pilot runs executed (`70` `NOT EXECUTED` + `14` `UNSUPPORTED` = `84` rows, all `NaN`).
- `SCIENTIFIC_VALIDATION_REPORT.md` — verifies `GSE153697` (`n=1` patient, `2,919` cells), `GSE176418` (`0` patients, `728` RNA + `245` CAR-T-only ATAC cells), `MENDELEY_X6KKJP7XYV` (`n=3` matched pairs, `32,973` singlets, surface `CD19` collapse `-2.3822` to `-2.9292` CLR vs RNA `+0.0305` to `-0.1293` log1p), `GSE225755` (`SPPL3` FDR `0.0187`), `GTEx v8` (`PRDX1` `51/51` non-lymphoid `>= 10 TPM`, max `790.598`), Top 6 regulator baseline (`PAX5 0.6926` .. `IKZF1 0.5043`), `85` drugs (`0` high-confidence two-route), and AntigenBench (`2/5` Top-5 reg, `3/5` Top-10 reg, `2/3` Top-5 drug).
- `DATASET_INTEGRATION_REPORT.md` — verifies strict separation of `sample_count`, `patient_count`, `cell_count`, and isolation of `GSE235760` (`52,499` T cells) and `GSE197215` (metadata only) as `secondary_cart_product_immune`.
- `LIMITATIONS.md` & `REPRODUCIBILITY.md` — 14 documented scientific limitations and exact CPU reproduction steps.
- `notebooks/phase14_cellgemma_pilot.ipynb`, `notebooks/phase12_preflight.ipynb`, `notebooks/phase12_cloud_execution.ipynb`.
- Core modules: `src/cellgemma/upstream_audit.py`, `src/cellgemma/model_loader.py`, `src/cellgemma/decoder_registry.py`, `src/cellgemma/inference_engine.py` (18 functions including `run_phase9_cellgemma_inference`, `evaluate_phase9_pilot_go_no_go_gate`), `src/cloud/cloud_runtime.py`, `src/pillars/phase10_execution.py`, `src/pillars/phase12_execution.py`, `src/pillars/phase14_scoring_and_validation.py`.

## 2. Existing Prediction Status

| Phase Track | Planned Perturbations | Executed | Prediction Rows | Non-Null Predictions | Outcome / Status |
| --- | ---: | ---: | ---: | ---: | --- |
| Phase 12 (`reports/phase12/phase12_predictions.csv`) | 13 | 0 | 78 | 0 | `OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE` (`deferred`) |
| Phase 14 (`reports/phase14/phase14_cellgemma_pilot_predictions.csv`) | 12 | 0 | 84 | 0 | `BLOCKED_LOCAL_HARDWARE_AND_NO_B_ALL_DECODER` (`70 NOT EXECUTED`, `14 UNSUPPORTED`) |
| Wet-lab validation | — | 0 | — | 0 | `NOT EXECUTED` (`surface_cd19_restoration_proven = False`) |

## 3. Code Audit Findings — Supported Interfaces & Gaps Found

### Working Reusable Interfaces (Preserved)
- `src/cellgemma/model_loader.py`: Exact `ExpressionDecoder` (`nn.BatchNorm1d` + MLP + `exp` clamp), `load_expression_decoder`, `download_cellgemma_snapshot_to_ephemeral_cache`, `load_cellgemma_stage1_model` (uses `dtype=compute_dtype`, `low_cpu_mem_usage=True`, duplicate-failure lock, `mem_get_info` VRAM snapshots), `run_controlled_model_loading_smoke_test`.
- `src/cellgemma/upstream_audit.py`: `inspect_pinned_upstream_cellgemma(inspect_shard_headers=...)` with HTTP Range safetensors header probes, `run_phase10_preflight`, tiny 64x64 BitsAndBytes NF4 sanity check.
- `src/cellgemma/inference_engine.py`: `evaluate_phase9_pilot_go_no_go_gate`, `_classify_ingested_rows`, `run_phase9_cellgemma_inference`, `subset_and_normalize_to_10k_log1p`, `verify_phase7_perturbation_support`.
- `src/cloud/cloud_runtime.py`: `audit_phase7_runtime`, `check_gemma4_transformers_support` (`transformers >= 5.18.0`, `Gemma4ForCausalLM`), SM >= 7.0 & native-BF16 checks.
- `config/ball_primary_baseline_gse153670.json`: Portable 19,238-gene median-CPM Pre-CART19 B-ALL baseline (`GSE153670`, `n=27` primary bone marrow samples) — `CD19` naturally appears inside Google's official `top_k=1000` Source prompt window (verified Phase 8: `#325` `jurkat`, `#356` `tahoe`).

### Real Defects Identified in `notebooks/phase14_cellgemma_pilot.ipynb` (Fixed in Phase 15 Notebooks)
1. **API arg mismatch:** Passed `torch_dtype=torch.float16` to `AutoModelForCausalLM.from_pretrained(...)` instead of `dtype=torch.float16` (standardized in `model_loader.py` for `transformers >= 5.18.0`).
2. **Incomplete execution flow:** Ignored 4 decoder folders without downloading `decoders/{jurkat,tahoe}/*` or `kg_sentences.json`, and stopped after printing `"Run src.pillars.phase12_execution..."` rather than invoking Stage 1 + Stage 2 generation, repeated-seed checks, or ZIP bundle export.
3. **Missing platform separation & bundle download:** Did not call `setup_colab_workspace` / `setup_kaggle_workspace` or separate Colab (`15 GB` Drive limit) vs Kaggle (`/tmp` vs `/kaggle/working` `19.5 GiB` limit) ephemeral model caching.
4. **No standalone preflight abort log:** Stopped via `print(...)` rather than saving a timestamped JSON preflight report and environment manifest.

## 4. Dataset Availability Summary (From Phase 14 Registry)

- **`ANALYSED` (22):** `GSE153697`, `GSE176418`, `MENDELEY_X6KKJP7XYV`, `GSE225755`, `GSE225752`, `GSE225754`, `GSE235760`, `GTEX_V8`, `CHEMBL_REST_V35`, `GSE191007`, `GSE153670`, `GSE302493`, `DEPMAP_24Q4_PUBLIC`, `CCLE_PROTEOMICS_2020`, `PXD016800`, `HPA_ANTIGEN_PANEL`, `GSE212591`, `GSE221273`, `GSE78234`, `GSE34880`, `GSE283984`, `TAHOE_100M`.
- **`ACCESS_VERIFIED` (1):** `GSE197215` (4x ~1.01 GB Seurat `.rds.gz` skipped; secondary immune CAR-T product).
- **`BLOCKED` (4):** `CYTOBANK_121064`, `CYTOBANK_121078`, `CYTOBANK_121091` (HTTP 302 login), `DRUGBANK_PUBLIC` (academic registration).
- **Quarantined:** `GSE169152` (98.8% corrupted decimals).
- **Pretraining Overlap (excluded from independent validation):** `TAHOE_100M`, `FIGSHARE_29498366`, `GSE92742`, `GSE139944`, `GSE133344`.

## 5. Unresolved Limitations Carried Into Phase 15

1. Local host has `NVIDIA GeForce RTX 3050 6GB Laptop GPU` (`6.0 GiB` VRAM < `9.071 GiB` static / `~12.2 GiB` peak NF4), `torch 2.14.1+cpu`, and no `transformers`/`accelerate`/`bitsandbytes`/`safetensors`/`huggingface_hub`.
2. Zero B-ALL-specific decoder exists among the 13 `google/cellgemma-e4b` decoders.
3. No direct access to user Google Colab or Kaggle accounts from local agent environment — Phase 15 must execute local preflight honestly, ship turnkey zero-cost Colab & Kaggle notebooks + ingestion validator, and NEVER fake cloud execution.
4. `GSE153697` gene-count matrices lack intron/splice-junction counts (raw SRA `PRJNA643723` accessibility to be checked via metadata-only API probe in Task 7).
5. `MENDELEY_X6KKJP7XYV` lacks a `CD22` AbSeq epitope (`n=3` matched pre/relapse pairs); `GSE176418` scATAC lacks control cells (`0/245`).
6. No random Monte Carlo baseline or systematic leave-one-component-out drug-route ablation existed yet — implemented in Task 6.
