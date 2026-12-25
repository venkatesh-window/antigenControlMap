# Phase 37 — Reproducibility, Synthetic Isolation & Limitations

## 1. Reproducibility Controls

- **Deterministic CPU-only execution:** Zero GPU, zero paid APIs, zero network calls.
- **Immutable inputs:** Input directories are never written to; verified by before/after SHA-256 directory comparison in `test_valid_ingestion_success_outcome_and_raw_immutability`.
- **Reproducible outputs:** Repeated runs on identical input produce byte-identical `phase37_rna_stats.csv` (verified in `test_all_four_outcomes_and_statistical_test_selection`) and complete SHA-256 output manifests (`phase37_run_manifest.json`).
- **Strict synthetic isolation:**
  - All synthetic fixtures live exclusively inside `tests/phase37/` (`tests/phase37/fixtures/README.md`, `tests/phase37/fixture_builder.py`) and run in pytest `tmp_path` directories.
  - `run_phase37_pipeline()` blocks writing `SYNTHETIC_TEST_FIXTURE` outputs into non-test `experimental/` directories.
  - All generated Markdown reports and PNG figures watermark `SYNTHETIC TEST FIXTURE — NOT EXPERIMENTAL DATA` whenever `data_provenance_class != "REAL_EXPERIMENTAL_DATA"`.
  - `load_phase37_dashboard_state()` blocks non-real data from displaying in the Phase 37 dashboard tab.
- **Zero hardcoded Windows paths** across `src/pipeline/phase37/*.py`.

## 2. Known Limitations

1. **No real wet-lab data yet:** Real experimental validation remains `AWAITING_REAL_EXPERIMENTAL_DATA`; Phase 37 validates the software pipeline only.
2. **Bulk RNA-seq `DESeq2` integer-count path:** Phase 37 currently ingests RT-qPCR (`rna_rtqpcr_results.csv`, Phase 36 Template B). If Stage 2 generates bulk RNA-seq integer counts, extend with a separate R/`pydeseq2` adapter rather than mixing count data into the RT-qPCR CSV.
3. **Optional metadata columns in Template B:** Because Phase 36's baseline Template B header omits `reference_genes` and flow control boolean columns (`ab_pos_control_pass`, `fmo_control_present`, etc.), absence of those optional columns generates explicit `NOT_REPORTED` QC warnings rather than assuming passage. Labs returning data should append those columns whenever available.
4. **Tier D `mixedlm` small-sample note:** `mixedlm` requires `>= 2` donors, `CART` + `UTD`, `PANO` + `VEH`, and `>= 12` WT rows; singular or sparse designs fall back explicitly to `model_converged = False` with descriptive donor-level DiD values rather than silently dropping warnings.
5. **External Phase 27 Stage 1 archive:** `phase27_kaggle_cellgemma_outputs.zip` (`29,457` B) remains unpublished pending explicit user approval for GitHub Release `v1.0-phase27-stage1`.
6. **Zero biological/clinical claims:** `clinical_efficacy_claimed = False`; even an *in vitro* `SUCCESS` outcome requires independent replication, antigen-low primary blasts, and *in vivo* safety/PK-PD studies before any translational claim.
