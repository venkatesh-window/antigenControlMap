# Phase 38 — Validation & Regression Verification Report

**Base Commit:** `2ed362049cfe711246dc0a86062aaa1c9214dc3e` (`main`)  
**Real Bulk RNA-seq Data Status:** `AWAITING_REAL_BULK_RNASEQ_DATA` (`0` real experimental datasets uploaded; all tests used strictly isolated `SYNTHETIC_TEST_FIXTURE` counts in pytest `tmp_path`).

---

## 1. Test Execution Summary (Verbatim Outputs)

| Suite | Command | Result |
| --- | --- | --- |
| **Syntax compilation** | `python -m py_compile` on all Phase 38 modules, dashboard page, and tests | **Exit `0` (PASS)** |
| **Targeted regression (`P29 + P32 + P35 + P36 + P37 + P38`)** | `pytest tests/phase29/ tests/phase32/ tests/phase35/ tests/phase36/ tests/phase37/ tests/phase38/ -v --tb=short` | **`29 passed in 52.52s`** (`0` warnings) |
| **Full repository `pytest` suite** | `pytest -q --tb=short` | **`179 passed, 1 warning in 212.53s (0:03:32)`** |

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

---

## 3. Cleanups Applied During Verification

1. Removed deprecated `ref_level` kwarg from `DeseqDataSet(...)` in `deseq2_adapter.py` (eliminated all `pydeseq2 0.7.0` deprecation warnings while retaining explicit categorical ordering and `contrast=["condition", treated_level, reference_level]`).
2. Updated fractional-count unit test (`c_frac = cdf.astype({cdf.columns[1]: float})`) for Pandas 3.0 strict `int64` copy-on-write safety.

---

## 4. Synthetic Coverage Checklist (All Passed)

- Valid raw integer-count PyDESeq2 (`~batch + condition`), target-antigen summary (`CD22`, `MS4A1` `RNA_UP`, `NOT_MEASURED_BY_RNASEQ`), PCA/heatmap/volcano PNGs, output SHA-256 manifest, reproducibility, and raw-file immutability
- Rejection of TPM/normalized filename hint, fractional counts, negative counts, duplicate gene IDs, duplicate sample IDs, missing metadata columns, confounded batch/condition design, insufficient bio replicates (`n = 2`), missing sample group, and SHA-256 checksum mismatch
- Safe upload workflow rejecting `.py` executables and `../` path traversal, blocking execution without explicit provenance & confirmation, executing Phase 37 + Phase 38 independently without pooling RNA-seq & RT-qPCR, and rendering `MISSING_NOT_PROVIDED` scaffolds cleanly
- Dashboard `AWAITING_REAL_BULK_RNASEQ_DATA` / `BLOCKED_NON_REAL_DATA` guards, synthetic output directory firewall, 7-tab `AppTest`, zero hardcoded Windows paths, and frozen Phase 29 scores
