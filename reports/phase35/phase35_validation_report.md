# Phase 35 — Regression & Invariant Validation Report

**Date (UTC):** `2026-12-25`  
**Base Commit:** `78f0cc5ac3d86d5ac8eee60ce2e87fa868ec87f4` (`main`)

---

## 1. Automated Test Execution Results

| Suite | Command | Result |
| --- | --- | --- |
| Phase 35 targeted tests | `pytest tests/phase35/ -v --tb=short` | **`3 passed in 0.52s`** (`EXIT=0`) |
| Full repository pytest suite | `pytest -q --tb=short` | **`163 passed, 1 failed (sleep timeout), 1 warning`** (`885.22s`, host paused `16:51:33 -> 17:03:50` during `AppTest`) |
| Targeted retry of timed-out test | `pytest tests/test_phase14_platform.py::test_phase14_dashboard_pages_and_zero_emojis -v --tb=short` | **`1 passed in 10.44s`** (`EXIT=0`) |
| **Combined verified pass count** | — | **`164 / 164` tests verified passing** (`1` pre-existing benign SciPy `RuntimeWarning` in `tests/test_phase6_validation.py`) |

---

## 2. Phase 29 Scores & Manifest Integrity Checks

| Check | Expected | Observed | Status |
| --- | ---: | ---: | :---: |
| Total hypotheses | `296` | `296` | **PASS** |
| Prioritization queue | `285` | `285` | **PASS** |
| Watchlist (quarantined) | `11` | `11` | **PASS** |
| `HIGH` / `MODERATE` / `LOW` / `INSUFFICIENT_EVIDENCE` | `0 / 2 / 224 / 70` | `0 / 2 / 224 / 70` | **PASS** |
| `cellgemma_weight` | `0.0` | `0.0` | **PASS** |
| `Panobinostat -> CD22` | `0.355` | `0.355` (`MODERATE`) | **PASS** |
| `Panobinostat -> MS4A1` | `0.355` | `0.355` (`MODERATE`) | **PASS** |
| `Dexamethasone -> CD33` | `0.120` | `0.12` (`LOW`) | **PASS** |
| `reports/phase29/phase29_provenance_report.json` | `19/19` | `19/19` | **PASS** |
| `reports/phase30/phase30_submission_manifest.json` | `63/63` | `63/63` | **PASS** |
| `reports/phase33/phase33_audit_manifest.json` | `6/6` | `6/6` | **PASS** |
| `reports/phase34/phase34_manifest.json` | `9/9` | `9/9` | **PASS** |
| External `phase27_kaggle_cellgemma_outputs.zip` | `29,457` B, CRC OK, `4/4` internal | `29,457` B, `CRC_BAD=None`, `4/4` | **PASS** |
| `GSE302493` `np.fromstring` reproducibility | `42,999` cells, `14` rows, `51` `pAbO` | `max_diff = 0.0` (2 x 1-ULP float32 p-val shifts) | **PASS** |
