# Phase 37 — Validation & Regression Verification Report

**Base Commit:** `18504a12632654a1f3164cf27187bdd6ac7e443a` (`main`)  
**Real Wet-Lab Data Status:** `AWAITING_REAL_EXPERIMENTAL_DATA` (`0` real experimental packages ingested; all pipeline verification used strictly isolated `SYNTHETIC_TEST_FIXTURE` packages in pytest `tmp_path`).

---

## 1. Test Execution Summary (Verbatim Outputs)

| Suite / Check | Command | Result |
| --- | --- | --- |
| **Syntax compilation** | `python -m py_compile src/pipeline/phase37/*.py dashboard/pages/phase29_drug_prioritization_page.py tests/phase37/*.py` | **Exit `0` (PASS)** |
| **Targeted regression (`P29 + P32 + P35 + P36 + P37`)** | `pytest tests/phase29/ tests/phase32/ tests/phase35/ tests/phase36/ tests/phase37/ -v --tb=short` | **`25 passed in 101.63s (0:01:41)`** |
| **Complete repository `pytest` suite** | `pytest -q --tb=short` | **`175 passed, 1 warning in 386.15s (0:06:26)`** |

*(The single warning is the pre-existing benign SciPy `RuntimeWarning` in `tests/test_phase6_validation.py::test_phase6_decimal_corruption_abseq_and_divergent_tradeoffs`. Zero failures.)*

---

## 2. Phase 29 Frozen Invariants Verified

| Invariant | Required | Observed | Status |
| --- | ---: | ---: | :---: |
| Total hypotheses | `296` | **`296`** | **PASS** |
| Prioritization queue | `285` | **`285`** | **PASS** |
| Quarantined watchlist | `11` | **`11`** | **PASS** |
| `HIGH` / `MODERATE` / `LOW` / `INSUFFICIENT_EVIDENCE` | `0 / 2 / 224 / 70` | **`0 / 2 / 224 / 70`** | **PASS** |
| `Panobinostat -> CD22` | `0.355` | **`0.355`** (`MODERATE`) | **PASS** |
| `Panobinostat -> MS4A1` | `0.355` | **`0.355`** (`MODERATE`) | **PASS** |
| `Dexamethasone -> CD33` | `0.120` | **`0.120`** (`LOW`) | **PASS** |
| `cellgemma_weight` | `0.0` | **`0.0`** | **PASS** |

All prior phase manifests (`P29`, `P30`, `P33`, `P34`, `P35`, `P36`) passed exact byte-size and SHA-256 verification via `tests/phase36/test_phase36_handoff_and_dashboard.py::test_phase36_manifest_and_historical_manifests_intact`.

---

## 3. Defects Found & Fixed During Phase 37 Verification

1. **`cart_cytotoxicity_results.csv` `condition_role` & `is_ko_neg_target` backfilling (`ingestion.py`):** Phase 36 Template B omits `condition` in CAR-T rows; backfilled safely from master `sample_tracking_log.csv` via `sample_id`.
2. **`KO-NEG` group-check exemption (`ingestion.py`):** Exempted dedicated isogenic `KO-NEG` specificity-control target lines from requiring matched `VEHICLE` drug arms while enforcing full `VEHICLE` + `PANOBINOSTAT` checks on all WT B-ALL lines.
3. **Pandas 3.0 `fillna(ndarray)` compatibility (`reporting.py`):** Replaced `sub["ci95_low"].fillna(vals)` with `np.where(np.isfinite(...), ..., vals)`.
4. **`KO-NEG` parent-line matching (`statistics.py`):** Added `_parent_cell_line()` so `_KO-NEG` specificity controls pair with their parent line (`KOPN-8`) for `has_ko_neg_control` and `ko_neg_excess_lysis_pp` **without** pooling `KO-NEG` rows into the wild-type mixed-effects regression.

---

## 4. Synthetic Coverage Checklist

All required scenarios verified under `tests/phase37/test_phase37_pipeline.py`:
- Valid ingestion, `SUCCESS` outcome, output manifest SHA-256, and raw-file immutability
- Missing mandatory column, SHA-256 mismatch, unknown FK `sample_id`, duplicate primary key, missing `VEHICLE` group
- QC exclusions (undetermined `Cq`, tech-rep `SD > 0.3`, `< 10,000` live flow events, `ab_pos_control_pass == False`), missing `MESF` calibration (`!= 0`), and technical-replicate collapsing
- All four outcome classifications (`SUCCESS`, `PARTIAL_SUCCESS` incl. `RNA_ONLY_EFFECT_NOT_SURFACE_RESTORED` & missing CAR-T, `FAILURE`, `INSUFFICIENT_DATA` incl. `< 70%` viability & `n = 2`)
- Statistical test selection (paired vs Welch unpaired), exact BH-FDR & Holm verification vs `statsmodels`, reproducibility across consecutive runs
- Collateral `CD33` surface-loss downgrade, synthetic-output directory guard, dashboard `AWAITING_REAL_EXPERIMENTAL_DATA` & `BLOCKED_NON_REAL_DATA` guards, and `AppTest` 6-tab rendering
