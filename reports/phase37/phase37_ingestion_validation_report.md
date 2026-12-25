# Phase 37 — Ingestion Validation Report

Implementation: [ingestion.py](file:///c:/Users/gsven/antigenControlMap/src/pipeline/phase37/ingestion.py)  
**Real Wet-Lab Packages Ingested:** `0` (`AWAITING_REAL_EXPERIMENTAL_DATA`).

## Validation Gates Enforced

1. **Explicit provenance declaration:** Rejects any call omitting or invalidating `data_provenance_class` (`REAL_EXPERIMENTAL_DATA` vs `SYNTHETIC_TEST_FIXTURE`).
2. **Immutable SHA-256 verification:** Streams file digests without altering bytes on disk; auto-detects `sha256sums.txt` or accepts `expected_sha256`; rejects missing hashed files, malformed lines, or digest mismatches with exact expected vs observed hex values.
3. **Mandatory schema & type checks:** Rejects missing required files, missing mandatory columns, non-numeric entries in numeric columns, non-integer counts (`passage`, `live_singlet_events`), invalid booleans, malformed `fcs_sha256` digests, and invalid `et_ratio` strings.
4. **Value-range validation:** Rejects out-of-range percentages (`< 0` or `> 100`), invalid `Cq` (`< 0` or `> 60`), negative concentrations/durations/events/cytokines; warns on `dmso_pct > 0.1% v/v`.
5. **Duplicate detection:** Rejects primary-key collisions across all 5 tables with exact CSV row numbers.
6. **Foreign-key & identifier consistency:** Verifies every assay `sample_id` exists in `sample_tracking_log.csv` and that `cell_line`, `bio_rep_id`, and `pairing_id` match the master tracking log verbatim.
7. **Experimental-group completeness:** Verifies every non-`KO-NEG` wild-type cell line includes both `VEHICLE` and `PANOBINOSTAT` arms (warns if `UNTREATED` absent); exempts dedicated `KO-NEG` specificity control lines (`_KO-NEG` / `is_ko_neg_target = True`) from requiring matched `VEHICLE` drug arms.
8. **Synthetic output firewall:** `run_phase37_pipeline()` raises `IngestionError` if `SYNTHETIC_TEST_FIXTURE` attempts to write into any non-test `experimental/` directory.

All rejection branches (missing column, SHA-256 mismatch, unknown FK `sample_id`, duplicate PK, missing `VEHICLE` group, and raw-file immutability before/after execution) are verified under `tests/phase37/test_phase37_pipeline.py`.
