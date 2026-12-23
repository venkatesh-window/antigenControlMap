# Phase 27 — Automated Test Report

**Executed UTC:** `2026-12-22T07:28:44Z`  
**Command:** `pytest -v --tb=short`  
**Overall Result:** **`133 passed, 1 warning in 156.09s (0:02:36)`**  
**Exit Code:** `0` (`0` failed, `0` skipped, `1` pre-existing SciPy `RuntimeWarning`)

## Phase 27 Tests (`10 / 10` Passed)

```text
tests/phase27/test_phase27_addendum.py::test_original_36_manifest_outputs_preserved_untouched PASSED [  0%]
tests/phase27/test_phase27_addendum.py::test_addendum_bugfixes_and_dynamic_chembl_cohort_resolution PASSED [  1%]
tests/phase27/test_phase27_addendum.py::test_consolidated_kaggle_notebook_valid_and_bundle_consistent PASSED [  2%]
tests/phase27/test_phase27_addendum.py::test_addendum_manifest_hashes_and_no_duplicate_keys PASSED [  3%]
tests/phase27/test_phase27_pipeline.py::test_phase27_stage_a_real_outputs_and_validator PASSED [  3%]
tests/phase27/test_phase27_pipeline.py::test_phase27_stage_b_real_outputs_separate_lines_and_uncertainty PASSED [  4%]
tests/phase27/test_phase27_pipeline.py::test_phase27_stage_c_non_pseudoreplication_and_ora_unit PASSED [  5%]
tests/phase27/test_phase27_pipeline.py::test_phase27_stage_d_dynamic_no_hardcoded_compounds PASSED [  6%]
tests/phase27/test_phase27_pipeline.py::test_phase27_stage_e_cellgemma_fail_closed_and_ceiling PASSED [  6%]
tests/phase27/test_phase27_pipeline.py::test_phase27_manifest_hashes_figures_and_no_emojis PASSED [  7%]
```

## Pre-Existing Warning (Unchanged, Outside Phase 27)
- `tests/test_phase6_validation.py::test_phase6_decimal_corruption_abseq_and_divergent_tradeoffs`: `RuntimeWarning: Precision loss occurred in moment calculation due to catastrophic cancellation.` (SciPy `stats`)

## Protected Integrity & Seam Verification
- `git diff --stat`: clean (zero tracked files from Phases 0-10 / 12-15 modified).
- Original `phase27_provenance_manifest.json`: **`36 / 36` SHA-256 checksums intact**.
- Addendum `phase27_addendum_manifest.json`: **`10 / 10` SHA-256 checksums intact** (refreshed after notebook hardening and Mendeley cartridge disambiguation).
- Zero duplicate composite keys in `phase27_antigen_restoration_evidence_table.csv` (`174` rows) and `phase27_final_shortlist_corrected.csv` (`380` rows).
- Notebook-to-validator round-trip seam verified: `validate_output_rows()` and `validate_and_ingest_cellgemma_bundle()` agree on valid and negative cases (duplicate target, NK leak, empty generation, `b_all_decoder_matched=True`, negative counts).
- `kaggle_stage1_bundle.zip`: `testzip() == None`, `71 / 71` internal manifest OK, zero workspace drift.
