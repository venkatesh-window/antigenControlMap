# Phase 26 — Genuine Stage 1 -> Stage 2 Integration Design (NALM6 `noNK`)

**Date:** 2026-12-20
**Status:** Design complete; Stage 1 prompt package prepared and verified locally (`17 / 17` prompts); live Stage 1 GPU execution pending free Kaggle `T4 x2`. **No fake perturbation tokens, no random embeddings, no CellGemma fine-tuning, no surface-antigen restoration claims.**

---

## 1. Context & Phase 25 Baseline Anchor

Phase 25 (`reports/phase25/phase25_metrics.json`, preserved unmodified) trained a Stage 2-only `ExpressionDecoder` (`12 + 1 -> bn0 + bn -> [32, 32, 32] -> 1`, `2,699` state elements) across `17` perturbation-gene-grouped LOTO folds on `CROPseq_NALM6_noNK` (`13,881` cells; `0` NK co-culture cells):

| Baseline / Model (All `21,501` Genes) | Mean MAE | Mean RMSE | Mean Pearson `r_raw` | Mean Pearson `r_res` |
|---|---:|---:|---:|---:|
| Zero-delta baseline | `0.005110` | `0.009996` | N/A | N/A |
| Global mean-delta baseline (LOTO) | `0.004502` | `0.008919` | `0.468966` | N/A |
| Phase 25 Stage 2-only decoder (no Stage 1) | `0.004727` | `0.009050` | `0.439234` | `0.082378` |

Phase 25 beat Zero-delta on `17 / 17` folds (`Wilcoxon p = 1.53e-05`), but **lost to Global mean-delta on `16 / 17` folds by RMSE (`p = 4.58e-05`) and `17 / 17` folds by MAE (`p = 1.53e-05`)**. Two root causes motivated Phase 26:
1. Absence of genuine perturbation-specific Stage 1 residual rankings (`+GENE` / `-GENE` from `google/cellgemma-e4b`).
2. Rare binary-feature variance amplification inside `BatchNorm1d(13)`: `is_self_target_gene = 1.0` occurred in only `16 / 344,016` (`0.0046%`) training rows per fold, producing extreme z-scores and volatile self-gene errors (`RAPGEF6`, `IFNGR2`, `SPPL3`).

---

## 2. Verified `CROPseq_NALM6_noNK` Stage 1 Input Preparation

Exported by isolated module `src/validation/phase26_stage1_prep.py` to `data/processed/phase26/nalm6_noNK_stage1_prompts.jsonl` (strict read-only reuse of Phase 25 cache + `src/cellgemma/input_formatter.py` + `src/cellgemma/perturbation_adapter.py`):

- **Source integrity:** `data/raw/cropseq_nalm6.rds` (`909,186,356` B, SHA-256 `c9cedcba1a47bd0e967e9b8c127f854af8b47c7ea8189fc7e56754dbcc135ad2`), strictly filtered to `CROPseq_NALM6_noNK` (`13,881` cells: `1,706` `sgCtrl.1-6` NT controls + `12,175` perturbed across `17` targets; **`0` NK co-culture cells**).
- **Gene universe:** `21,501` total NALM6 genes -> `14,793` genes present verbatim in `tokenizer.json` `added_tokens` (`12,695` positive in `ctrl_mean`; rank-1000 expression cutoff `0.7237` log1p-CP10k).
  - *Preprocessing caveat:* Official `README.md` instructs subsetting to protein-coding genes. Intersecting with `added_tokens` retains `MT-` protein-coding genes (`MT-CO1`, `MT-CO2`, `MT-CO3`, `MT-ATP6`) and removes unmapped symbols, but strict Ensembl protein-coding biotype filtering has not yet been performed.
- **Perturbation descriptions (`kg_sentences.json`, `19,881` keys):** `16 / 17` targets match verbatim + `1 / 17` via documented HGNC alias `KIAA0922 -> TMEM131L` (`1,887` chars, `token_id = 270319`; matrix `gene_names` already stores `TMEM131L`). Note short KG entry `CMIP` (`69` chars) as a potential Stage 1 conditioning limitation.
- **Leakage-free `Mean Global prediction:`:** For each held-out target `t`, computes `max(0, ctrl_mean + mean_{j != t}(delta[j]))` strictly from the other `16` `CROPseq_NALM6_noNK` perturbations (zero held-out leakage, zero mixing with out-of-context `jurkat` T-ALL deltas).
- **Observed biological QC caveats in `CROPseq_NALM6_noNK`:** `IFNGR2` has `ctrl_mean = 0.0` (`self_delta = 0.0`); `KLF16` (`+0.077651`) and `SPPL3` (`+0.019350`) show positive self-deltas rather than RNA depletion; all `17` perturbations represent `1` pooled biological replicate (`3` sgRNAs each, not independent biological replicates).

---

## 3. Target Visibility Audit (`top_k = 1000` Official Input Window)

Exact ranks computed by `phase26_stage1_prep.py` (`reports/phase26/phase26_target_visibility.csv`):

| Gene | Role | `ctrl_mean` | Rank (`all_21501`) | Rank (`tok_14793` Prompt) | `noNK` LOTO `MG` (`tok_14793`) | Rank (`jurkat` OOC `13,864`) | Visible in `tok_14793` `Source:` (`<= 1000`)? |
|---|---|---:|---:|---:|---:|---:|---|
| `SRSF3` | Regulator | `2.0408` | `170` | `165` | `160-161` | `152` | **Yes** |
| `CD81` | Co-receptor | `1.6503` | `252` | `245` | `242-245` | `225` | **Yes** |
| `EBF1` | Regulator | `0.8287` | `857` | `828` | `822-829` | `773` | **Yes** |
| `PAX5` | Regulator | `0.7091` | `1073` | `1033` | `1035-1048` | `968` (OOC only) | No (`#1033`) |
| `CD79A` | Antigen | `0.6362` | `1240` | `1191` | `1225-1268` | `1117` | No |
| `NUDT21` | Regulator | `0.5821` | `1393` | `1338` | `1333-1351` | `1255` | No |
| `BTK` | Regulator | `0.5159` | `1677` | `1613` | `1601-1615` | `1520` | No |
| **`CD19`** | **Primary Antigen** | **`0.4762`** | **`1833`** | **`1767`** | **`1725-1741`** | **`1666`** | **No** |
| `IKZF1` | Regulator | `0.3085` | `2909` | `2795` | `2802-2826` | `2643` | No |
| `ZNF217` | Regulator | `0.2763` | `3206` | `3082` | `3116-3144` | `2919` | No |
| `CD72` | Antigen | `0.2661` | `3332` | `3206` | `3312-3379` | `3041` | No |
| `CD22` | Antigen | `0.2582` | `3438` | `3311` | `3380-3420` | `3142` | No |
| `SPPL3` | Regulator / Target | `0.1704` | `4754` | `4573` | `4441-4486` | `4332` | No |
| `ZNF143` | Regulator | `0.1454` | `5256` | `5059` | `5133-5169` | `4791` | No |
| `CD33` | Antigen | `0.0162` | `10161` | `9321` | `9115-9171` | `8813` | No |
| `MS4A1` | Antigen | `0.0091` | `10957` | `9807` | `9558-9638` | `9268` | No |
| `CD276` | Antigen | `0.0001` | `17283` | `12687` | `11776-11900` | `11929` | No |

**Critical scientific finding:**
- **`0 / 7` CAR-T antigens** (`CD19`, `CD22`, `MS4A1`, `CD79A`, `CD72`, `CD276`, `CD33`) fall inside the official `top_k = 1000` `Source:` window in `CROPseq_NALM6_noNK` mean control (`CD19` is `#1767` in `tok_14793` vs `#1666` in out-of-context `jurkat`-shared).
- **`0 / 17` NALM6 perturbation targets** fall inside `top_k = 1000` in `Source:` (closest: `SPN` `#1203`, `CHD7` `#1544`, `JAK1` `#1565`).
- Stage 1 **can still emit** `+CD19` / `-CD19` (since `CD19 = 275961` is a single added token), and we do **not** artificially alter `top_k = 1000` or inject `CD19` into `Source:`. However, absence from `Source:` means CellGemma cannot directly read `CD19`'s baseline rank in the `noNK` pseudobulk mean control.

---

## 4. Genuine Stage 1 -> Stage 2 Pipeline Architecture

```mermaid
flowchart LR
    A["CROPseq_NALM6_noNK<br/>(13,881 cells, 0 NK)"] --> B["Leakage-free LOTO<br/>mean_global per fold"]
    K["kg_sentences.json<br/>(16 verbatim + KIAA0922->TMEM131L)"] --> P["Official Gemma 4 Prompt<br/>(top_k=1000, no think)"]
    B --> P
    P --> G1["Gate 1: Kaggle T4<br/>JAK1, max_new_tokens=256<br/>finite logits (0 NaN/Inf)"]
    G1 -->|"Pass"| G2["Gate 2: 16 Remaining<br/>Single model load<br/>max_new_tokens=1024"]
    G2 --> R["Raw +GENE / -GENE<br/>parse_official_residual_tokens()"]
    R --> F["Genuine Stage 1 Features<br/>(emitted flag, sign, rank, lengths)<br/>+ Continuous Baseline Stats"]
    F --> D["Isolated Phase 27 Decoder<br/>Split-Branch (NO BatchNorm on rare binary flags!)"]
    D --> E["17-Fold LOTO Evaluation vs:<br/>1) Global Mean (0.008919)<br/>2) Phase 25 Decoder (0.009050)"]
```

### Gate Design (No Premature Execution, No Fake Fallbacks)
- **Frozen Stage 1 only:** CellGemma weights are **never** fine-tuned.
- **Gate 1 (smoke check):** `JAK1` (`ctrl_mean = 0.5245`, `self_delta = -0.1417`, `kg_len = 3,357` chars), `max_new_tokens = 256`, `temperature = 0.7`, `seed = 42`, checking `logits_nan_count == 0` and `logits_inf_count == 0`.
- **Gate 2 (full pilot):** Reuses the single loaded model across the remaining `16` prompts (`max_new_tokens = 1024`, same seed/temperature). Saves every raw string, token count, parsed `up`/`down` lists, `cd19_emitted` boolean, VRAM peak, and SHA-256 checksum to `phase26_stage1_raw_outputs.jsonl`.
- **Non-emitted genes:** Remain explicitly tagged `stage1_emitted = 0` (`residual_from_stage1 = 0.0`, i.e., `mean_global` fallback — **never** labeled genuine perturbation-specific residual predictions).

---

## 5. Isolated Stage 2 Decoder Design & Fix for Phase 25 `BatchNorm1d` Issue

To preserve Phase 25 untouched and eliminate the rare binary-feature variance amplification discovered in Phase 25, the planned **isolated Phase 27 decoder** (to be built **only after genuine Stage 1 outputs exist** from Kaggle) uses a **split-branch architecture**:

### Feature Partitioning (Zero Leakage Within Every Fold)
1. **Continuous branch `x_cont` (scaled strictly using training-fold `16` targets' mean/std — zero held-out statistics):**
   - Official Stage 1 residual features (for emitted genes only): `rank_norm = rank / max(1, n_emitted_dir)`, `log1p(len_up)`, `log1p(len_down)`, `inv_sqrt_rank = 1.0 / sqrt(1.0 + rank)` (default `0.0` when `stage1_emitted == 0`).
   - Leakage-free NALM6 control statistics from `sgCtrl.1-6` (`ctrl_mean`, `ctrl_std`, `ctrl_det`, `ctrl_cv`, `ctrl_raw_umi_log1p`, `ctrl_rank_pct`, `ctrl_sg_between_sd`, plus fold-computed `loto_mean_delta_other16`, `baseline_expr = max(0, ctrl_mean + loto_mean_delta_other16)`).
   - **Normalization:** `LayerNorm` or fold-fitted `RobustScaler` / `StandardScaler` with variance floor (`eps = 1e-4`), **replacing** the stacked `bn0 + mlp.0` double `BatchNorm1d` used in Phase 25.
2. **Binary / sparse indicator branch `x_bin` (NO `BatchNorm1d`, NO z-scoring — raw `{0.0, 1.0}` passed directly into a linear residual gate or separate low-capacity branch):**
   - `stage1_emitted` (`1.0` if gene appears in Stage 1 `+GENE`/`-GENE`, else `0.0`)
   - `stage1_is_up` (`1.0` if `+GENE`, `0.0` otherwise)
   - `stage1_is_down` (`1.0` if `-GENE`, `0.0` otherwise)
   - `is_self_target_gene` (`1.0` if gene == target HGNC symbol — only `16 / 344,016` rows in Phase 25, previously spiked by `BatchNorm1d`!)
   - `in_source_top_1000` (`1.0` if visible in Stage 1 `Source:`)
   - `ctrl_is_zero_var` (`1.0` if unexpressed/constant across controls)
3. **Output formulation (residual over fold-computed `loto_mean_global`):**
   - Predict `delta_hat = loto_mean_global + gate(x_bin) * residual_mlp([norm(x_cont), x_bin])`, with `L2` weight decay and optional Huber loss (`delta = 0.05`) so rare `self_target` outliers cannot destabilize global gene weights.
   - Apply the same ELU-like non-negativity guard only at reconstruction (`predicted_expr = max(0, baseline + residual_hat)`), so negative residuals stay bounded by `-baseline`.

### Mandatory Ablations & Leakage Controls (Future Phase 27)
Every training step will enforce bit-exact zero-leakage testing (matching Phase 25's unit test) and compare strictly on identical `17`-fold LOTO splits:
1. Global mean-delta baseline (`0.008919` RMSE reference).
2. Phase 25 Stage 2-only decoder (`0.009050` RMSE reference).
3. Split-branch decoder **without** Stage 1 features (isolates architectural fix from `BatchNorm1d`).
4. Split-branch decoder **with genuine Kaggle Stage 1 features** (tests whether real CellGemma residuals add predictive signal beyond Global mean-delta!).
5. **Pre-registered success criterion:** Must beat `0.008919` RMSE (and/or `MAE < 0.004502`) across held-out perturbations under paired Wilcoxon test (`n = 17`) with honest reporting if it fails; even success represents a **1-cell-line RNA-only proof-of-concept**, not B-ALL generalization or surface CD19 restoration.

---

## 6. Exact Next Minimum Step (Zero Cost)

1. Upload `src/validation/phase26_stage1_prep.py`, `data/processed/phase26/nalm6_noNK_stage1_prompts.jsonl`, and read-only `src/cellgemma/{decoder_registry,input_formatter,perturbation_adapter,gene_mapping}.py` (or clone the repo after a user-approved commit) into a **free Kaggle `GPU T4 x2` notebook**.
2. Install `"transformers==5.24.1" "bitsandbytes==0.51.0" accelerate safetensors` and verify `Gemma4ForCausalLM` imports cleanly.
3. Run Gate 1 smoke test first (does **not** run all 17 yet):
   ```bash
   python -m src.validation.phase26_stage1_prep --execute-gpu --allow-download --models-cache-dir /kaggle/tmp/hf_models_cache
   ```
4. Only if `phase26_stage1_run_status.json` reports `EXECUTED_STAGE1_SMOKE_ONLY`, `logits_nan_count == 0`, `logits_inf_count == 0`, and valid `+GENE`/`-GENE` tokens, re-run with `--run-all-17` (single session; avoid reloading) to collect `phase26_stage1_raw_outputs.jsonl`.
5. Return raw Kaggle outputs locally and run the Phase 27 split-branch ablation above.

**Strict exclusions preserved:** `src/cellgemma/decoder_registry.py`, `src/cellgemma/inference_engine.py`, B-ALL eligibility gates, `data/raw/cropseq_nalm6.rds`, Phase 24 outputs, and Phase 25 outputs are **all unmodified**.
