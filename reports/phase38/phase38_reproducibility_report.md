# Phase 38 — Reproducibility Report

- **CPU-only & offline:** Zero GPU, zero paid APIs, zero external network downloads.
- **Immutable raw inputs:** Input SHA-256 digests are checked before execution and confirmed unchanged after execution (`test_valid_deseq2_workflow_reproducibility_and_raw_immutability`).
- **Deterministic outputs:** Repeated PyDESeq2 runs on identical synthetic raw counts produce byte-identical `deseq2_results_full.csv` and SHA-256-verified `output_sha256_manifest.json`.
- **Full software provenance:** `software_versions.json` records exact installed versions (`python`, `pydeseq2`, `anndata`, `numpy`, `pandas`, `scipy`, `statsmodels`, `scikit-learn`, `matplotlib`, `streamlit`).
- **Complete execution audit:** Every run writes `analysis_config.json`, `execution.log`, `input_sha256_manifest.json`, `output_sha256_manifest.json`, and `phase38_reproducibility_summary.md`.
- **Zero hardcoded Windows paths** in `src/pipeline/phase38/*.py`.
- **Strict synthetic isolation:** Fixtures exist exclusively in `tests/phase38/`; plots/reports watermark `SYNTHETIC TEST FIXTURE — NOT EXPERIMENTAL DATA`; non-test `experimental/` output targets are blocked.
