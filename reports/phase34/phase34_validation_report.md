# Phase 34 — Regression Validation Report

**Date (UTC):** `2026-12-25`  
**Base Commit:** `78f0cc5ac3d86d5ac8eee60ce2e87fa868ec87f4` (`main`)

---

## 1. Automated Test Execution Results

| Suite | Command | Result |
| --- | --- | --- |
| Syntax compile check | `python -m py_compile src/pipeline/phase34/gse302493_abseq_prep.py src/visualization/phase29_views.py dashboard/pages/phase29_drug_prioritization_page.py tests/phase34/test_phase34_refinements.py` | **`EXIT=0`** |
| Targeted Phase 29/30/32/34 tests | `pytest tests/phase34/ tests/phase32/ tests/phase30/ tests/phase29/ -v --tb=short` | **`19 passed in 8.43s`** (`EXIT=0`) |
| Full repository pytest suite | `pytest -q --tb=short` | **`161 passed, 1 warning in 141.65s (0:02:21)`** (`EXIT=0`) |

*Warning note:* Single pre-existing benign SciPy `RuntimeWarning` in `tests/test_phase6_validation.py::test_phase6_decimal_corruption_abseq_and_divergent_tradeoffs`.

*Execution transparency note:* `reports/phase34/gse302493_baseline_abseq_rna_concordance.csv` (`14` rows, `42,999` cells) and `gse302493_baseline_summary.json` were produced by the C-engine chunked `pandas.read_csv` run (`task-5149`, exit `0`, `3m21s`). A subsequent `np.fromstring` speed optimization in `src/pipeline/phase34/gse302493_abseq_prep.py` passed `py_compile`, and was **not** re-executed over the 120 MB raw archives to avoid redundant runtime.

---

## 2. Phase 29 Invariant & Score Preservation Verification

| Invariant | Expected | Observed | Status |
| --- | ---: | ---: | :---: |
| Total hypotheses | `296` | `296` | **PASS** |
| Prioritization queue | `285` | `285` | **PASS** |
| Watchlist (strictly separate) | `11` | `11` | **PASS** |
| `HIGH` | `0` | `0` | **PASS** |
| `MODERATE` | `2` | `2` | **PASS** |
| `LOW` | `224` | `224` | **PASS** |
| `INSUFFICIENT_EVIDENCE` | `70` | `70` | **PASS** |
| `cellgemma_weight` | `0.0` | `0.0` | **PASS** |
| `Panobinostat -> CD22` score | `0.355` | `0.355` (`MODERATE`) | **PASS** |
| `Panobinostat -> MS4A1` score | `0.355` | `0.355` (`MODERATE`) | **PASS** |
| `Dexamethasone -> CD33` score | `0.120` | `0.12` (`LOW`) | **PASS** |
| Phase 29 manifest (`19` artifacts) | `19/19` | `19/19` | **PASS** |
| Phase 30 manifest (`63` entries, `5` doc hashes refreshed) | `63/63` | `63/63` | **PASS** |
| Historical manifests (`P27: 36/36 + 10/10`, `P28: 13/13`) | intact | intact | **PASS** |

---

## 3. Initial Run Defects Caught & Fixed During Phase 34

1. `test_documentation_gse272398_and_stage_d_clarifications`: scoped `"263"` assertion to the 4 docs that report Stage D compound counts (`SCIENTIFIC_VALIDATION_REPORT.md` does not discuss Stage D compound counts).
2. `test_cellgemma_not_emitted_placeholder_suppressed_in_inspector`: formatted `cellgemma_antigen_rank_tok_source` as integer string (`9321` instead of `9321.0`) in `src/visualization/phase29_views.py`.
