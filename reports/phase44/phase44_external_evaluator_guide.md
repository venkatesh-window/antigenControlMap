# Phase 44 — External Evaluator Guide

This guide enables an independent researcher to install, launch, inspect, and verify `antigenControlMap` from a fresh clone of the repository (`main` branch, base commit `4037c8a016ad0cb0c7dd8f8d7c57045ccf75bda7`) with **zero GPU, zero paid services, and zero model downloads**.

---

## 1. Choose the Right Dependency Profile (Phase 43)

| Goal | Requirements File | Includes PyTorch? | Test Scope |
| --- | --- | --- | --- |
| **Launch dashboard & inspect Phases 29–44** | `requirements.txt` | No (lightweight) | `28` torch-free test files (`113` tests) |
| **Run full 185-test suite on CPU** | `requirements-dev.txt` (pulls `requirements.txt` + `requirements-cellgemma-cpu.txt`) | Yes (CPU-only `torch>=2.2.0,<3.0.0`, no CUDA) | All `42` test files (**`185` tests**) |
| **Cloud GPU CellGemma execution (optional, not required)** | `requirements-cloud.txt` | Yes (GPU / Colab / Kaggle) | Historical Stage 1 execution only |

### Recommended Quickstart (Windows PowerShell)

```powershell
git clone https://github.com/venkatesh-window/antigenControlMap.git
cd antigenControlMap
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements-dev.txt
```

### Recommended Quickstart (Linux / macOS)

```bash
git clone https://github.com/venkatesh-window/antigenControlMap.git
cd antigenControlMap
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-dev.txt
```

*(If you only want the interactive dashboard without running legacy PyTorch unit tests, replace `requirements-dev.txt` with `requirements.txt`.)*

---

## 2. Launch the Application & Inspect the Leading Hypotheses

```bash
streamlit run app.py
```

1. Open the local URL printed by Streamlit (default `http://localhost:8501`).
2. Navigate to the **Phase 29 Drug Prioritization** page.
3. Expand **`Scientific Interpretation & Confidence-Tier Guide (Read First)`** to review scoring ceilings (`0.70`), tier definitions (`HIGH = 0`, `MODERATE = 2`), and `cellgemma_weight = 0.0`.
4. **Reproduce the leading hypothesis filter:**
   - Set **Antigens** to `CD22` and `MS4A1` -> observe `Prioritization Queue (85 / 285)` and `Quarantined Watchlist (3 / 11)`.
   - Enter `Panobinostat` in **Drug Search** -> observe `Prioritization Queue (2 / 285)`:
     - Rank `1`: `DIRECT::PANOBINOSTAT::CD22` (`MODERATE`, `0.355`)
     - Rank `2`: `DIRECT::PANOBINOSTAT::MS4A1` (`MODERATE`, `0.355`)
   - Download the filtered CSV (`2` rows, `26` columns) or Markdown summary (`3,259` bytes).
5. **Inspect `Dexamethasone -> CD33` (Rank `3`, `LOW`, `0.120`):**
   - Clear filters, select `CD33`, search `Dexamethasone`, and inspect the **Evidence Inspector** tabs (`Baseline Surface Protein`, `Baseline Total Lysate`, `Post-Treatment Surface & Unprocessed`).
6. **Inspect Quarantined Watchlist (`11` rows):**
   - Confirm `Panobinostat -> CD33` (rank `10`), `Dexamethasone -> CD19` (rank `6`), `Dexamethasone -> CD22` (rank `11`), `Malt1-Mi2` (`5` rows), and `CD276` checkpoint rows are separated from the queue.
7. **Inspect Phase 35 Supplemental Safety (`CD33`, `CD38`, `GPNMB`):**
   - Confirm GTEx v8, HPA, DepMap 24Q4 CN, and `GSE302493` are displayed read-only with `Phase 29 Score Impact = NONE`.
8. **Verify Prospective Wet-Lab Tabs (Phase 37 & Phase 38):**
   - Confirm both display `AWAITING_REAL_EXPERIMENTAL_DATA` / `AWAITING_REAL_BULK_RNASEQ_DATA` and `Data Provenance = NONE_SUPPLIED`.

---

## 3. Independently Verify Authoritative Tables & Invariants

```python
from src.visualization.phase29_views import load_phase29_bundle, compute_phase29_summary
bundle = load_phase29_bundle()
summary = compute_phase29_summary(bundle)
assert summary["total_hypotheses"] == 296
assert summary["prioritization_rows"] == 285
assert summary["watchlist_rows"] == 11
assert summary["HIGH"] == 0 and summary["MODERATE"] == 2
assert summary["LOW"] == 224 and summary["INSUFFICIENT_EVIDENCE"] == 70
assert summary["max_cellgemma_weight"] == 0.0
assert summary["post_treatment_surface_statuses"] == ["NOT_EXPERIMENTALLY_MEASURED"]
print("INVARIANTS_OK", summary)
```

Key authoritative CSV files to inspect directly:
- `reports/phase29/phase29_candidate_prioritization.csv` (`285` rows)
- `reports/phase29/phase29_adverse_and_unresolved_watchlist.csv` (`11` rows)
- `reports/phase29/phase29_rna_evidence.csv` (`232` rows)
- `reports/phase29/phase29_surface_and_total_protein_evidence.csv` (`171` rows)
- `reports/phase29/phase29_chembl_drug_target_evidence.csv` (`272` rows)
- `reports/phase29/phase29_cellgemma_technical_emissions.csv` (`86` rows)
- `reports/phase29/phase29_cohort_safety_context.csv` (`34` rows)
- `reports/phase28/phase28_qc_summary.json` (CellGemma Stage 1 technical QC)
- `reports/phase35/phase35_safety_summary.csv` (`CD33`, `CD38`, `GPNMB`)

---

## 4. Run the Automated Regression Suite & Verify SHA-256 Manifests

- **Full test suite (requires `requirements-dev.txt`):**
  ```bash
  pytest -q --tb=short
  ```
  Verified baseline in Phase 44: **`185 passed, 1 warning in 194.27s (0:03:14)`** (1 pre-existing benign SciPy `RuntimeWarning` in `tests/test_phase6_validation.py::test_phase6_decimal_corruption_abseq_and_divergent_tradeoffs`).
- **SHA-256 manifests (`16/16` hash-bearing JSONs, `278/278` entries verified OK in Phase 44):**
  - `reports/phase27/phase27_addendum_manifest.json` (`10/10`)
  - `reports/phase27/phase27_provenance_manifest.json` (`36/36`)
  - `reports/phase28/phase28_provenance_report.json` (`17/17`)
  - `reports/phase29/phase29_provenance_report.json` (`59/59`: `40` hashed inputs + `19` generated artifacts)
  - `reports/phase30/phase30_submission_manifest.json` (`63/63`, locks the 6 root submission documents)
  - `reports/phase33/`–`reports/phase43/` manifests (`93/93` combined: `6+9+11+9+9+8+15+6+7+7+6`)
  - `reports/phase44/phase44_manifest.json` (verifies the `7` Phase 44 markdown deliverables)

---

## 5. Notes on Excluded External Files

- Large raw datasets (e.g., `cropseq_nalm6.rds`) and the Kaggle execution ZIP (`phase27_kaggle_cellgemma_outputs.zip`, `29,457` bytes, SHA-256 `b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561`) are intentionally kept outside Git. All derived QC summaries and integration tables are committed under `reports/phase27/`–`reports/phase44/`.
- Do **not** rerun CellGemma Stage 1 inference unless evaluating a future B-ALL-matched decoder; existing Stage 1 outputs are frozen and excluded from biological scoring (`cellgemma_weight = 0.0`).
