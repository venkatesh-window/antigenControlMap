# Prediction Validation Report — Phase 15

**CellGemma Prediction Status:** **`NOT EXECUTED`** (all CellGemma MAE, RMSE, Pearson `r`, Spearman `rho`, directional agreement, and repeated-seed stability fields remain **`NaN`**)  
**Independent Empirical B-ALL Contrasts Benchmarked:** **`9`** (`0` CellGemma pretraining-overlapping datasets)  
**Excluded Pretraining-Overlapping Sources:** `TAHOE_100M`, `FIGSHARE_29498366`, `GSE92742`, `GSE139944`, `GSE133344`  
**Surface CD19 Restoration Proven:** **`False`**  
**Artifacts:** `reports/phase15/phase15_baseline_benchmark.csv`, `reports/phase15/phase15_prediction_validation_table.csv`, `reports/phase15/phase15_validation_summary.json`, `reports/phase15/figures/p15_fig3_empirical_ball_benchmarks.png`

## 1. Validation Metrics Implemented & Unit-Tested

`src/validation/phase15_prediction_validation.py` implements MAE, RMSE, Pearson `r`, Spearman `rho`, directional sign agreement, sign-flip count, repeated-seed pairwise Spearman stability + mean absolute difference, and 1,000-draw bootstrap 95% confidence intervals. All metrics are verified mathematically in `tests/test_phase15_validation.py` using isolated synthetic arrays (never written into scientific results). Empty or `NOT EXECUTED` inputs cleanly return `NaN`.

## 2. Non-CellGemma Independent B-ALL Empirical Reference Benchmarks

These sample-level (non-pseudoreplicated) contrasts define the empirical baseline bars that any future cloud-executed CellGemma output must be evaluated against (note: RNA only, NOT surface protein!).

| Dataset | Contrast | Role | `n` | `CD19` RNA `log2FC` (95% CI) | BH FDR | Null MAE (`0`-pred) | Null RMSE (`0`-pred) | CellGemma Status |
| --- | --- | --- | ---: | --- | ---: | ---: | ---: | --- |
| `GSE191007` | `sgNUDT21_vs_ROSA` | `POSITIVE_CONTROL_REPRESSOR_KO` | 3 lines | `+0.6919` (`-0.6547` to `+2.0385`) | `0.2618` | `0.5749` | `0.8830` | `NOT EXECUTED` (`NaN`) |
| `GSE191007` | `sgZNF143_vs_sgROSA` | `POSITIVE_CONTROL_ACTIVATOR_KO` | 3 lines | `-1.6928` (`-3.5093` to `+0.1238`) | `0.2847` | `0.2073` | `0.4189` | `NOT EXECUTED` (`NaN`) |
| `GSE221273` | `MALT1_MI2_MatchedPairs` | `NEGATIVE_CONTROL_COLLATERAL_LOSS` | 12 lines | `-0.0264` (`-0.1211` to `+0.0683`) | `0.6496` | `0.2335` | `0.2849` | `NOT EXECUTED` (`NaN`) |
| `GSE78234` | `Panobinostat_LinePseudobulk` | `DRUG_COMPARATOR_BALL_RNA` | 3 lines | `-0.0970` (`-0.3770` to `+0.1831`) | `0.4578` | `0.2191` | `0.2912` | `NOT EXECUTED` (`NaN`) |
| `GSE212591` | `Decitabine_LinePseudobulk` | `DRUG_COMPARATOR_BALL_RNA` | 6 lines | `+0.2193` (`-0.0664` to `+0.5050`) | `0.2470` | `0.2962` | `0.5293` | `NOT EXECUTED` (`NaN`) |
| `GSE212591` | `Azacitidine_LinePseudobulk` | `DRUG_COMPARATOR_BALL_RNA` | 6 lines | `+0.0820` (`-0.1555` to `+0.3194`) | `0.6392` | `0.1101` | `0.1658` | `NOT EXECUTED` (`NaN`) |
| `GSE34880` | `Vorinostat_PrimaryPatient` | `DRUG_COMPARATOR_PRIMARY_RNA` | 6 patients | `-0.0417` (`-0.6504` to `+0.5670`) | `0.8959` | `0.2271` | `0.3783` | `NOT EXECUTED` (`NaN`) |
| `GSE225754` | `shIKZF1_LinePseudobulk` | `GENETIC_COMPARATOR_IKAROS` | 3 lines | `-0.2586` (`-1.2463` to `+0.7292`) | `0.5117` | `0.2363` | `0.2970` | `NOT EXECUTED` (`NaN`) |
| `GSE302493` | `PDLTC_CR_CD44pos_vs_neg` | `PDX_STATE_REFERENCE` | 3 mice | `+0.6351` (`+0.3223` to `+0.9478`) | `0.0428` | `0.2973` | `0.4858` | `NOT EXECUTED` (`NaN`) |

## 3. Model Performance vs Biological Relevance Separation

- **Zero-change null MAE across drug cohorts is tight (`0.1101–0.2962` log2FC):** Most tested drugs barely perturb RNA for the 20-gene panel, meaning a trivial zero-prediction model already scores low MAE — directional accuracy on genuine nonzero positive/negative controls (`sgNUDT21`, `sgZNF143`, `MI-2`) is far more informative than raw MAE alone.
- **RNA != Surface Protein (`MENDELEY_X6KKJP7XYV`):** Across `3` paired primary pre/relapse B-ALL patients (`32,973` singlets), `CD19` RNA shifted only **`-0.1293` to `+0.0305` log1p**, whereas surface `CD19` AbSeq collapsed **`-2.9292` to `-2.3822` CLR**. Therefore, even a perfectly accurate RNA predictor cannot prove surface antigen restoration.
- **No Jurkat / Tahoe Mislabeling:** Pilot A (`jurkat`, T-ALL) and Pilot B (`tahoe`, solid tumors) comparisons are explicitly flagged `OUT_OF_CONTEXT_DECODER` and never treated as B-ALL biological validation.
