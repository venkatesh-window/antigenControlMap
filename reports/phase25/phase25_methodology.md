# Phase 25: Leakage-Free `NALM6` `noNK` Stage 2 `ExpressionDecoder` POC

> [!IMPORTANT]
> **STRICT SCIENTIFIC SCOPE:** Isolated CPU proof-of-concept using **`CROPseq_NALM6_noNK` monoculture cells ONLY** (`13,881` cells: `1,706` `Control` NT + `12,175` perturbed across `17` NK-evasion target genes; **`0` NK co-culture cells**). **NOT** generalizable B-ALL performance, **NOT** surface antigen restoration, **NOT** CellGemma Stage 1 fine-tuning, and **zero** changes to `decoder_registry.py`, `inference_engine.py`, or eligibility gates.

- **Generated UTC:** `2026-12-20T05:47:44Z`
- **Source RDS (unmodified):** `data/raw/cropseq_nalm6.rds` (`SHA-256: c9cedcba1a47bd0e967e9b8c127f854af8b47c7ea8189fc7e56754dbcc135ad2`)
- **Model:** [phase25_expression_decoder.py](file:///c:/Users/gsven/antigenControlMap/src/models/phase25_expression_decoder.py) (`12` features + `1` `ctrl` scalar = `13` inputs → `bn0` + `bn` → `[32, 32, 32]` ReLU → `1`; **`2699`** total state elements)
- **Hyperparameters:** `seed=42` (per fold `seed + fold_idx`), `epochs=8`, `batch_size=8192`, `AdamW(lr=0.001, weight_decay=0.01)`, `MSELoss` on residual `y - mean_delta_global`, CPU PyTorch `2.14.1+cpu` (`77.88s`)
- **Normalization:** `mean over cells of log1p(10,000 * raw_umi / cell_total_umi)`

---

## 1. Feature Representation (`12` Leakage-Free Features + `1` Control Scalar)

Because live Stage 1 CellGemma (`Gemma4ForCausalLM`) `+GENE`/`-GENE` residual tokens are unavailable locally without GPU/fine-tuning, this POC deliberately uses **only strictly perturbation-agnostic, control-only, or fold-training-only features** (zero held-out target information!):

1. **NT Control-only (`sgCtrl.1–6`, `n=1,706`, disjoint from all `17` KO targets):** `ctrl_std_10k_log1p`, `ctrl_det_rate`, `ctrl_cv`, `ctrl_log1p_raw_umi_mean`, `ctrl_rank_pct`, `ctrl_is_zero_var`, `ctrl_sg_between_guide_sd` (+ separate `ctrl_mean_10k_log1p` scalar as input #13).
2. **Fold-training-only gene responsiveness (inner leave-one-out over `15` other training genes for each training row; all `16` training genes for the held-out test target):** `train_mean_delta_g`, `train_sd_delta_g`, `train_mean_abs_delta_g`, `train_frac_pos_g`.
3. **Known intervention indicator:** `is_self_target_gene` (`1.0` if gene equals knocked-out target symbol, mapping `KIAA0922 -> TMEM131L`).

---

## 2. Aggregate 17-Fold Gene-Grouped LOTO CV Results

| Subset | Zero-Delta RMSE | Global-Mean RMSE | Decoder RMSE | Zero MAE | Global-Mean MAE | Decoder MAE | Glob `r_raw` | Dec `r_raw` | Dec `r_res` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **All `21,501` genes** | `0.009996` | `0.008919` | `0.00905` | `0.00511` | `0.004502` | `0.004727` | `0.468966` | `0.439234` | `0.082378` |
| **Expressed (`ctrl>=0.05`, `8251` genes)** | `0.015824` | `0.014132` | `0.01426` | — | — | — | `0.467006` | `0.444875` | `0.09244` |
| **Priority panel (`17` genes)** | `0.019731` | `0.019206` | `0.020585` | — | — | — | — | — | — |

- **Folds where Decoder beats Zero-Delta RMSE:** **`17 / 17`** (paired Wilcoxon `p=1.526e-05`, mean diff `-0.000946`)
- **Folds where Decoder beats Global-Mean RMSE:** **`1 / 17`** (paired Wilcoxon `p=4.578e-05`, mean diff `+0.000131`)
- **Folds where Decoder beats Global-Mean MAE:** **`0 / 17`** (paired Wilcoxon `p=1.526e-05`, mean diff `+0.000225`)
- *Note on undefined correlations:* Zero-delta raw Pearson `r` and Global-Mean residual Pearson `r` are mathematically undefined (`NaN`/`None`) because those predictions are constant vectors; never replaced with `0`.

---

## 3. Per-Target Leave-One-Target-Out Results (`17` Folds)

| Fold | Target | `n` cells | `>=5 DEG` | Zero RMSE | Global-Mean RMSE | Decoder RMSE | `Dec - Glob` RMSE | Glob `r_raw` | Dec `r_raw` | Dec `r_res` |
| ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | `CASP8` | 683 | False | 0.0087 | 0.0076 | 0.0078 | +0.00017 | 0.5047 | 0.4688 | 0.0865 |
| 2 | `CHD7` | 330 | True | 0.0134 | 0.0129 | 0.0129 | +0.00005 | 0.2958 | 0.2746 | 0.0558 |
| 3 | `CMIP` | 480 | True | 0.0146 | 0.0136 | 0.0136 | +0.00009 | 0.3783 | 0.3651 | 0.0409 |
| 4 | `FADD` | 654 | False | 0.0088 | 0.0077 | 0.0077 | +0.00002 | 0.4946 | 0.4787 | 0.1070 |
| 5 | `HMG20A` | 883 | False | 0.0079 | 0.0068 | 0.0068 | +0.00006 | 0.5377 | 0.5105 | 0.1019 |
| 6 | `IFNGR2` | 904 | False | 0.0082 | 0.0065 | 0.0068 | +0.00036 | 0.6200 | 0.5641 | 0.0556 |
| 7 | `JAK1` | 785 | False | 0.0083 | 0.0073 | 0.0073 | -0.00001 | 0.4965 | 0.4900 | 0.1781 |
| 8 | `JAK2` | 665 | False | 0.0090 | 0.0076 | 0.0076 | +0.00008 | 0.5478 | 0.5310 | 0.0619 |
| 9 | `KIAA0922` | 868 | True | 0.0104 | 0.0101 | 0.0102 | +0.00007 | 0.3186 | 0.2953 | 0.0972 |
| 10 | `KLF16` | 906 | True | 0.0145 | 0.0136 | 0.0136 | +0.00006 | 0.3426 | 0.3246 | 0.0411 |
| 11 | `PRKCQ` | 731 | False | 0.0086 | 0.0079 | 0.0080 | +0.00013 | 0.4491 | 0.4138 | 0.1117 |
| 12 | `RAPGEF6` | 813 | False | 0.0086 | 0.0072 | 0.0076 | +0.00040 | 0.5590 | 0.4859 | 0.0432 |
| 13 | `RFXAP` | 680 | True | 0.0135 | 0.0127 | 0.0129 | +0.00021 | 0.3497 | 0.3121 | 0.0477 |
| 14 | `SPN` | 731 | False | 0.0089 | 0.0074 | 0.0076 | +0.00020 | 0.5539 | 0.5159 | 0.1147 |
| 15 | `SPPL3` | 597 | False | 0.0092 | 0.0080 | 0.0084 | +0.00033 | 0.4903 | 0.4299 | 0.0389 |
| 16 | `STAT1` | 608 | False | 0.0092 | 0.0080 | 0.0080 | +0.00002 | 0.5002 | 0.4885 | 0.0868 |
| 17 | `ZC3H11A` | 857 | False | 0.0079 | 0.0068 | 0.0068 | +0.00001 | 0.5339 | 0.5181 | 0.1316 |

---

## 4. Honest Scientific Interpretation & Limitations

1. **Lack of biological replication:** `CROPseq_NALM6_noNK` comes from **one single pooled 10x lane** (`n = 1` biological replicate). Neither individual cells (`13,881`) nor multiple sgRNAs (`3` guides/gene) constitute independent biological replicates.
2. **Stage 2 without Stage 1 perturbation signals:** Without genuine Stage 1 `+GENE`/`-GENE` residual tokens (or rich perturbation embeddings), the residual `ExpressionDecoder` can only learn generic shrinkage / `is_self_target_gene` depletion effects — so residual Pearson `r_res` honestly diagnoses whether perturbation-specific generalization occurred beyond the shared global mean shift.
3. **Narrow target universe:** `17` NK-evasion genes only (`SPPL3` present; `PAX5`, `EBF1`, `ZNF143`, `NUDT21`, `SRSF3`, `ZNF217` absent as perturbations); only `5 / 17` (`KLF16`, `RFXAP`, `KIAA0922`, `CMIP`, `CHD7`) showed `>=5` DEGs in the original study.
4. **RNA-only:** No protein or cell-surface flow-cytometry validation; RNA predictions never prove surface-antigen restoration.
5. **Next minimum step toward genuine CellGemma integration:** Generate genuine Stage 1 `+GENE`/`-GENE` predictions on the `17` `NALM6` KOs (in a free Kaggle GPU `T4 x2` run of `google/cellgemma-e4b`) and test whether adding **Stage 1 tokens** lifts `r_res` above the Stage 2-only baseline here — keeping `decoder_registry.py` and the B-ALL eligibility gate unchanged until a much larger, biologically replicated B-ALL perturbation screen is available.
