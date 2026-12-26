# Phase 39 — Reproducibility & Historical Manifest Audit

## 1. All `11` Historical Phase Manifests Verified (`193 / 193` OK)

| Manifest | Key | Verified |
| --- | --- | :---: |
| `reports/phase27/phase27_provenance_manifest.json` | `outputs` | **`36 / 36 OK`** |
| `reports/phase27/phase27_addendum_manifest.json` | `outputs` | **`10 / 10 OK`** |
| `reports/phase28/phase28_provenance_report.json` | `generated_artifacts` | **`13 / 13 OK`** |
| `reports/phase29/phase29_provenance_report.json` | `generated_artifacts` | **`19 / 19 OK`** |
| `reports/phase30/phase30_submission_manifest.json` | `entries` | **`63 / 63 OK`** |
| `reports/phase33/phase33_audit_manifest.json` | `generated_reports` | **`6 / 6 OK`** |
| `reports/phase34/phase34_manifest.json` | `deliverables` | **`9 / 9 OK`** |
| `reports/phase35/phase35_manifest.json` | `deliverables` | **`11 / 11 OK`** |
| `reports/phase36/phase36_manifest.json` | `deliverables` | **`9 / 9 OK`** |
| `reports/phase37/phase37_manifest.json` | `deliverables` | **`9 / 9 OK`** |
| `reports/phase38/phase38_manifest.json` | `deliverables` | **`8 / 8 OK`** |

## 2. Phase 39 Exploratory `GSE214319` Run Manifests (`45 / 45` OK)
- `data/processed/phase39_gse214319_exploratory/runs/nalm6/output_sha256_manifest.json`: **`15 / 15 OK`**
- `data/processed/phase39_gse214319_exploratory/runs/reh_wt/output_sha256_manifest.json`: **`15 / 15 OK`**
- `data/processed/phase39_gse214319_exploratory/runs/reh_gcr/output_sha256_manifest.json`: **`15 / 15 OK`**

## 3. Software Environment Verified
- `python`: `3.12.10`
- `pydeseq2`: `0.7.0`, `anndata`: `0.13.5`, `scikit-learn`: `1.9.0`
- `numpy`: `2.5.2`, `pandas`: `3.0.5`, `scipy`: `1.18.1`, `statsmodels`: `0.15.0`
- `matplotlib`: `3.11.2`, `streamlit`: `1.68.0`, `pytest`: `9.1.1`

## 4. Fresh-Clone & Missing-Data Verification
- Missing optional files gracefully emit warnings without crashing (`test_missing_file_handling_graceful`, `test_phase35_supplemental_missing_files_graceful`, `load_phase37_dashboard_state`, `load_phase38_dashboard_state`).
- Core Explorer reads strictly repository-relative CSV/JSON/PNG files under `reports/` with zero hardcoded Windows paths in Phase 32–39 source code.
