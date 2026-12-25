# Phase 37 — Outcome Classification Logic Report

Implementation: [outcomes.py](file:///c:/Users/gsven/antigenControlMap/src/pipeline/phase37/outcomes.py)  
**Authoritative Primary Hypotheses Evaluated Per Cell Line:** `Panobinostat -> CD22` and `Panobinostat -> MS4A1`.

## 1. Independent Four-Tier Endpoint Evaluation

| Tier | `PASS` Criterion | `FAIL` Criterion | `INSUFFICIENT_DATA` / `NOT_PROVIDED` |
| --- | --- | --- | --- |
| **Tier A — RNA** | `n >= 3`, `q_bh_fdr < 0.05`, `log2fc_rna >= +0.585` (`>= 1.5x`) | Powered (`n >= 4`) QC-passed data fail threshold | `n < 3`, missing stats, or underpowered null (`n = 3`) |
| **Tier B — Surface Protein** | `n >= 3`, `q_bh_fdr < 0.05`, (`mesf_log2fc >= +0.585` with `MESF_CALIBRATED` **OR** `pct_pos_delta_pp >= +20.0`), and `FSC-A` density non-negative when reported | Powered (`n >= 4`) calibrated data fail threshold | Missing `MESF` calibration (when `%+ < +20 pp`), `FSC-A` swelling artifact, `n < 3`, or underpowered null (`n = 3`) |
| **Tier C — Cell Health** | All evaluated `PANOBINOSTAT` replicates `>= 70%` live (`AnnV-/7-AAD-` and `CTG` when present) | Any treated replicate `< 70%` live | Missing viability measurements |
| **Tier D — Functional CAR-T** | `n_donors >= 2`, `UTD` & `KO-NEG` present, `mixedlm` converged, `q_bh_fdr < 0.05`, positive `is_pano:is_cart` interaction, `>= 2` donors positive DiD, and `KO-NEG` excess lysis abolished (`<= 10 pp` or `<= 25%` of WT) | All controls/model valid yet fails significance/direction | Optional CSV absent (`NOT_PROVIDED`), `< 2` donors, missing `UTD`/`KO-NEG`, non-convergence, or non-abolished `KO-NEG` lysis |

**Collateral escape check:** Flags secondary antigen surface loss (`<= 0.75x`, `q < 0.05`) on `CD19`, `CD22`, `MS4A1`, `CD33`, `CD79A`, `CD72` or `CD276` surge (`>= 2.0x`, `q < 0.05`).

## 2. Final 4-Label Taxonomy (Exact Precedence)

| Final Outcome | Trigger Rule | Phase 36 Sub-Label Examples |
| --- | --- | --- |
| **`INSUFFICIENT_DATA`** | `Tier C == FAIL` (viability `< 70%`), OR insufficient/missing/uncalibrated data without any passing expression/surface endpoint | `INCONCLUSIVE_TOXICITY_CONFOUNDED`, `INSUFFICIENT_DATA_OR_INCOMPLETE_CONTROLS` |
| **`SUCCESS`** | `Tier B == PASS` AND `Tier C == PASS` AND `Tier D == PASS` AND no collateral-risk flags | `FUNCTIONALLY_VALIDATED_CART_SENSITIZATION_IN_VITRO` |
| **`PARTIAL_SUCCESS`** | (a) `Tier B == PASS` & `Tier C == PASS` without clean `Tier D == PASS` (or with collateral flag), OR (b) `Tier A == PASS` & `Tier C == PASS` (**RNA alone can NEVER yield `SUCCESS`!**) | `RNA_ONLY_EFFECT_NOT_SURFACE_RESTORED`, `SURFACE_GAIN_NO_FUNCTIONAL_PROOF`, `ANTIGEN_TRADEOFF_OR_ESCAPE_RISK` |
| **`FAILURE`** | `Tier B == FAIL` (adequately powered `n >= 4`, calibrated, QC-passed) AND `Tier C == PASS` AND `Tier A != PASS` | `NULL_OR_NO_RESTORATION` |

Every record carries `rna_alone_treated_as_success = False` and `clinical_efficacy_claimed = False`.
