# Phase 40 — Fresh-Clone Reproducibility Audit

## 1. Documentation & Historical Manifest Lock Audit
- **`README.md` (`LOCKED` by Phase 30 manifest):** `README.md`, `LIMITATIONS.md`, `REPRODUCIBILITY.md`, `DATA_PROVENANCE.md`, `CELLGEMMA_INFERENCE_RESULTS.md`, and `SCIENTIFIC_VALIDATION_REPORT.md` are SHA-256-locked inside `reports/phase30/phase30_submission_manifest.json` (`63/63 OK`). They were intentionally left **unmodified** to preserve historical reproducibility hashes.
- **Note for fresh-clone users:** `README.md` accurately describes Phases 0–30 and instructs `pip install -r requirements.txt` + `streamlit run app.py`. Phases 32–40 added the 7-tab `Phase 29 Drug Prioritization Explorer`, Phase 34–35 safety/baseline context, Phase 36 wet-lab handoff, Phase 37 ingestion/analysis pipeline, Phase 38 PyDESeq2 bulk RNA-seq adapter & safe upload workflow, and Phase 39 exploratory `GSE214319` validation — all documented under `reports/phase33/`–`reports/phase40/`.

## 2. Dependencies & Python Environment Verified
- **Python:** `3.12.10` (`win32`, CPU-only).
- **`requirements.txt` completeness check:** Includes `streamlit>=1.38.0,<2.0.0`, `pandas>=2.2.0,<4.0.0`, `numpy>=2.0.0,<3.0.0`, `scipy>=1.13.0,<2.0.0`, `statsmodels>=0.14.0,<1.0.0`, `scikit-learn>=1.5.0,<2.0.0`, `anndata>=0.10.0,<1.0.0`, `pydeseq2>=0.7.0,<1.0.0`, `matplotlib>=3.8.0,<4.0.0`, `pyarrow>=16.0.0,<27.0.0`, and `pytest>=8.0.0,<10.0.0`.
- **Installed verified versions:** `pydeseq2 0.7.0`, `anndata 0.13.5`, `scikit-learn 1.9.0`, `statsmodels 0.15.0`, `scipy 1.18.1`, `pandas 3.0.5`, `numpy 2.5.2`, `matplotlib 3.11.2`, `streamlit 1.68.0`, `pytest 9.1.1`.
- **Optional GPU dependencies:** `torch` is commented out as optional in `requirements.txt`; cloud GPU packages reside in `requirements-cloud.txt`.

## 3. Tracked vs Gitignored vs External Data Requirements

| Data Layer | Location / Status | Required for 7-Tab Explorer Demo? |
| --- | --- | :---: |
| Authoritative Phase 27–39 tables, manifests & figures | Tracked in Git under `reports/` | **Yes (included in clone)** |
| `kaggle_stage1_bundle.zip` (`12.90 MB`) | Tracked in Git root | No (cloud re-run only) |
| Raw/processed public cohorts (`data/raw/`, `data/processed/`, ~`6.75 GB` incl. `cropseq_nalm6.rds`, `GSE302493`, `GSE214319`, `DepMap 24Q4`) | Gitignored (re-downloadable from public sources / Synapse free auth) | **No** (required only to re-run upstream ETL / `GSE214319` validation) |
| Future wet-lab experimental return CSVs | Not yet collected (`AWAITING_REAL_EXPERIMENTAL_DATA`) | **No** (Explorer shows clean awaiting state) |
| `phase27_kaggle_cellgemma_outputs.zip` (`29,457` B, SHA-256 `b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561`) | External local archive (release `v1.0-phase27-stage1` prepared, NOT published) | **No** (already summarized in `reports/phase28/` & `phase29/`) |

## 4. Missing-Data Resilience Verified (Zero Crashes)
Tested explicitly in `tests/phase40/test_phase40_hardening_and_qa.py` against an empty `tmp_path` reports directory:
- `load_phase29_bundle(reports_dir=tmp_path)` -> `is_ready = False`, lists `3` missing required files, `0` crashes.
- `load_phase35_supplemental_bundle(reports_dir=tmp_path)` -> `is_any_ready = False`, lists `6` missing files, `0` crashes.
- `load_phase37_dashboard_state(reports_dir=tmp_path)` -> `status = "AWAITING_REAL_EXPERIMENTAL_DATA"`, `payload = None`.
- `load_phase38_dashboard_state(reports_dir=tmp_path)` -> `status = "AWAITING_REAL_BULK_RNASEQ_DATA"`, `payload = None`.
