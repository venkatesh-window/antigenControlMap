# Phase 42 — Release Candidate Report & Draft Release Notes

**Proposed RC Identifier:** `v1.0.0-rc1` (**NOT tagged or published** — explicit human approval required)  
**Verified Base Commit:** `f6065b5db674de9703ff48f4437107da17926fc4` (`main`)

---

## 1. Required Source, Dashboard & Archive Verification

| Component | Repository Path / Location | Status |
| --- | --- | :---: |
| Streamlit entrypoint & unified Explorer | `app.py`, `dashboard/pages/phase29_drug_prioritization_page.py`, `src/visualization/phase29_views.py` | Verified |
| Authoritative Phase 29 outputs & provenance | `reports/phase29/` (`19/19` manifest OK) | Verified |
| Phase 30 locked manuscript & root docs | `docs/phase30_final_manuscript.md`, `README.md`, `LIMITATIONS.md`, `REPRODUCIBILITY.md`, `DATA_PROVENANCE.md`, `CELLGEMMA_INFERENCE_RESULTS.md`, `SCIENTIFIC_VALIDATION_REPORT.md` (`63/63` OK) | Verified |
| Phase 35 supplemental safety & `GSE302493` baseline | `reports/phase35/` (`11/11` OK), `reports/phase34/` (`9/9` OK) | Verified |
| Phase 36 wet-lab handoff package | `reports/phase36/` (`9/9` OK) | Verified |
| Phase 37 prospective experimental pipeline | `src/pipeline/phase37/`, `reports/phase37/` (`9/9` OK) | Verified |
| Phase 38 bulk RNA-seq PyDESeq2 adapter & upload | `src/pipeline/phase38/`, `reports/phase38/` (`8/8` OK) | Verified |
| Phase 39 exploratory `GSE214319` validation | `src/pipeline/phase39/`, `reports/phase39/` (`15/15` OK) | Verified |
| Phase 40–41 hardening, QA & consistency audits | `reports/phase40/` (`6/6` OK), `reports/phase41/` (`7/7` OK) | Verified |
| Tracked Kaggle Stage 1 execution bundle | `kaggle_stage1_bundle.zip` (`12.90 MB`, tracked) | Verified |
| External Phase 27 Stage 1 outputs archive | External local archive: `phase27_kaggle_cellgemma_outputs.zip` (`29,457` B, SHA-256 `b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561`, `CRC_BAD = None`, `4` files, `0` weights) | Verified (NOT uploaded) |

## 2. External & Gitignored Data Dependencies (Blockers Only for Full Upstream ETL)
- **Not required** to install, launch `streamlit run app.py`, or explore the 7-tab `Phase 29 Drug Prioritization Explorer`: all authoritative CSV/JSON/PNG outputs are committed under `reports/`.
- **Clean-venv `pytest -q` finding (documented honestly):** Because `torch` is intentionally commented out in `requirements.txt` (avoiding a multi-GB download for CPU-only dashboard users), running bare `pytest -q` inside a `requirements.txt`-only venv fails collection on `14` legacy `src/cellgemma/` / PyTorch test files (`ModuleNotFoundError: No module named 'torch'`: Phases `4–10`, `12`, `14–15`, `25–26`). External evaluators can either run the `torch`-free Phase 29–40 suite directly, or install CPU-only PyTorch (`pip install torch --index-url https://download.pytorch.org/whl/cpu`) to run all `185` tests.
- **Required only** to re-run upstream ETL from raw downloads (~`6.75 GB`, gitignored under `data/raw/` and `data/processed/`): `E-MTAB-13204` (`cropseq_nalm6.rds`, free Synapse auth), `GSE302493` AbSeq `.csv.gz`, `GSE214319` raw counts parquet, `DepMap 24Q4`, `CCLE_PROTEOMICS_2020`, and `PXD016800`.
- **Remaining non-computational items before clinical/biological claims:** prospective collaborating-lab wet-lab execution (Phase 36), live Chrome visual spot-check of `streamlit run app.py`, and explicit human approval for publishing GitHub Release `v1.0-phase27-stage1`.

## 3. Draft Release Notes (For Human Review — DO NOT PUBLISH AUTOMATICALLY)

> **Title:** `antigenControlMap v1.0.0-rc1 — Computational Research Release Candidate`  
> **Summary:** Reproducible, CPU-only computational framework for prioritizing drug candidates that may restore or increase CAR-T target antigen expression (`CD19`, `CD22`, `MS4A1`, `CD33`, `CD276`) in resistant B-ALL. Includes frozen Phase 29 multi-modal prioritization (`296` hypotheses, `HIGH=0`, `MODERATE=2`, `cellgemma_weight=0.0`), Phase 35 supplemental `GTEx v8`/`HPA`/`DepMap CN` context, Phase 36 prospective wet-lab validation protocols, Phase 37 experimental ingestion/QC/stats/outcome pipeline, Phase 38 PyDESeq2 bulk RNA-seq adapter & safe upload workflow, and Phase 39 exploratory `GSE214319` reproduction (`max_abs_diff = 0.0` vs Phase 27).  
> **Scientific Boundary:** **Computational hypotheses only.** Zero prospective `Panobinostat` wet-lab validation has been performed; post-treatment surface-antigen restoration is `NOT_EXPERIMENTALLY_MEASURED`; `CAR-T` efficacy validation is `NOT_PERFORMED`; `0/13` official CellGemma decoders match B-ALL (`cellgemma_weight = 0.0`). Not clinical advice.
> **Optional Companion Asset (separate approval):** `phase27_kaggle_cellgemma_outputs.zip` (`29,457` B, SHA-256 `b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561`, `0` model weights).
