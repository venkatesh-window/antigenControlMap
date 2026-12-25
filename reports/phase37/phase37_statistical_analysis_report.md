# Phase 37 — Pre-Registered Statistical Analysis Report

Implementation: [statistics.py](file:///c:/Users/gsven/antigenControlMap/src/pipeline/phase37/statistics.py)  
**Pre-Registered Design Source:** [phase36_statistical_analysis_plan.md](../phase36/phase36_statistical_analysis_plan.md)

## Implemented Methods

| Condition / Tier | Primary Method | Sensitivity / Companion Metrics | Safeguards |
| --- | --- | --- | --- |
| **Genuine pairing (`n_pairs >= 3`) — Tiers A & B** | Two-sided **paired `t`-test** (`scipy.stats.ttest_rel`) | Two-sided **Welch's `t`-test** (`equal_var=False`), **exact Wilcoxon signed-rank test** (`method="exact"`), **Hedges' `g_z`**, 95% `t`-interval on paired differences | Notes exact Wilcoxon lower bounds (`0.250` at `n=3`, `0.125` at `n=4`); guards zero-variance series explicitly |
| **No genuine pairing (`n_trt >= 3`, `n_veh >= 3`) — Tiers A & B** | Two-sided **Welch's `t`-test** (`equal_var=False`) | Welch-Satterthwaite 95% CI | Never runs a paired test without genuine `pairing_id` matching |
| **Insufficient `n < 3`** | `INSUFFICIENT_SAMPLE_SIZE` | Raw descriptive mean diff only | `p_primary = NaN`; never fabricates significance |
| **Multiple-testing correction** | **Benjamini–Hochberg FDR (`fdr_bh`)** within each `(cell_line, tier)` family | **Holm–Bonferroni (`holm`)** across co-primary antigens (`CD22`, `MS4A1`) | Exact match verified directly against `statsmodels.stats.multitest.multipletests` |
| **Tier D — Functional CAR-T** | `statsmodels` **`mixedlm`** random-intercept model: `pct_specific_lysis ~ is_pano * is_cart + et_ratio_num` grouped by `donor_id` (`reml=False`) | Donor-level difference-in-differences (`(PANO CART-UTD) - (VEH CART-UTD)`), `donors_positive_did`, and separate `KO-NEG` excess-lysis check (`parent_cell_line` strips `_KO-NEG` suffix without pooling into WT model) | Explicit `model_converged` flag and exception capture (`MIXEDLM_DID_NOT_CONVERGE` / `MIXEDLM_ERROR:*`) |

## Strict Rules Enforced
- **Zero cross-line pooling:** `KOPN-8`, `NALM6`, `REH`, and `SEM` are analyzed strictly independently.
- **No test switching / `p`-hacking:** Primary test is determined solely by experimental design (`pairing_id` and calibrated `MESF` availability).
- **No pseudoreplication:** Technical wells are collapsed to unique biological replicates (`bio_rep_id`) prior to inference.
- **No zero imputation:** Missing `Cq`, missing `MESF` calibration, and failed QC rows remain `NaN`/excluded.
