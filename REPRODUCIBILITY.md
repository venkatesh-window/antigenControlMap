# Reproducibility Guide — Phases 0–29 (Authoritative Phase 30 Edition)

**Repository:** `https://github.com/venkatesh-window/antigenControlMap` (`main` branch)  
**Authoritative Commit:** `68b8609441917a87f35a4b432dcf8568217f80ca`  
**Budget:** INR 0 (CPU-only local execution; optional free Kaggle/Colab GPU for Stage 1 reproduction)  
**Detailed Checklist:** [docs/phase30_reproducibility_checklist.md](docs/phase30_reproducibility_checklist.md)

## 1. Tested Local Environment

- **OS:** Windows 11 (`10.0.26300`), Windows PowerShell 5.1
- **Python:** `3.12.10` (`12` CPU cores, `15.64 GiB` RAM; CPU-only for Phases 0–29 analysis)
- **Key installed package versions:** `pydeseq2 0.7.0`, `pandas 3.0.5`, `numpy 2.5.2`, `scipy 1.18.1`, `matplotlib 3.11.2`, `streamlit 1.68.0`, `pytest 9.1.1`, `torch 2.14.1` *(optional for Phase 25 Stage 2 POC; commented in `requirements.txt`)*
- **Cloud GPU environment used for Phase 27 Stage 1 (recorded inside execution ZIP):** Kaggle `GPU T4 x2`, `torch 2.11.0+cu130`, `transformers 5.24.1`, `bitsandbytes 0.51.0`, `accelerate 1.15.0`, `safetensors 0.8.0`, `huggingface_hub 1.33.0` (`single_best_gpu`, GPU `1` only)

## 2. Base Installation

```powershell
git clone https://github.com/venkatesh-window/antigenControlMap.git
cd antigenControlMap
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

Cloud GPU dependencies (`transformers>=5.18.0`, `bitsandbytes`, `accelerate`, `safetensors`, `huggingface_hub`) remain isolated in `requirements-cloud.txt`. PyTorch is intentionally optional in `requirements.txt` (needed only for Phase 25 Stage 2 POC or cloud GPU execution).

## 3. Reproducing Phases 27–29 (CPU-Only)

```powershell
# Phase 27 (Stages A-F; requires downloaded raw inputs / cached APIs for full rebuild)
python -m src.pipeline.phase27_pipeline

# Phase 28 read-only QC on the real Kaggle Stage 1 output ZIP
python -m src.pipeline.phase28.qc_analysis --input-zip <path-to>/phase27_kaggle_cellgemma_outputs.zip

# Phase 29 CPU-only conservative biological evidence integration
python -m src.pipeline.phase29.run_phase29 --downloads-zip <path-to>/phase27_kaggle_cellgemma_outputs.zip

# Run Phase 30 submission doc checks & full test suite
pytest tests/phase30/ -v --tb=short
pytest -q
```

**Important fresh-clone input note:** Of Phase 29's `40` hashed local inputs, **`31/40` are tracked in Git**, **`8/40` are gitignored under `data/`** (`~49.6 MB`), and **`1/40` is external** (`phase27_kaggle_cellgemma_outputs.zip`, `29,457` B, SHA-256 `b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561`). A fresh clone can inspect all committed reports/figures immediately, but re-executing Phases 28–29 requires supplying that ZIP and regenerating/restoring the 8 gitignored `data/` files. See [docs/phase30_reproducibility_checklist.md](docs/phase30_reproducibility_checklist.md).

## 4. Historical Phases 0–26 Reproduction (Preserved)

- **Phases 0–3:** `python -m src.data.dataset_discovery --sync-registry`, `python -m src.data.data_downloader --max-size-mb 550`, `python -m src.preprocessing.preprocessing_pipeline`
- **Phases 4–13:** `python -m src.pillars.phase4_pipeline`, `phase5_pipeline`, `phase6_consolidation`, `phase7_execution --no-execute-model` through `phase12_execution --no-execute-model`, `phase13_integration` *(Phase 11 intentionally absent)*
- **Phase 14 (historical baseline):** `python -m src.data.phase14_downloader`, `src.data.phase14_dataset_registry`, `src.preprocessing.phase14_multimodal`, `src.cellgemma.phase14_inference_audit`, `src.pillars.phase14_scoring_and_validation` (`seed_42 = 0.9844`, `seed_123 = 1.0000`, `seed_2026 = 0.9935`)
- **Phases 18–19:** `python -m src.validation.phase18_external_evidence`, `python -m src.validation.phase19_prioritization`
- **Phases 24–26:** `src/validation/phase24_nalm6_rds_audit.py`, `src/validation/phase25_stage2_poc.py`, `src/validation/phase26_stage1_prep.py` (requires `data/raw/cropseq_nalm6.rds`, `867.07 MiB`, gitignored)
- **Streamlit UI (Phases 0–15 views):** `streamlit run app.py`
- **Kaggle Stage 1 execution bundle (optional GPU re-run):** `notebooks/phase27_kaggle_cellgemma_end_to_end.ipynb` + `kaggle_stage1_bundle.zip` (`12,895,781` B, SHA-256 `2ce489b46c439327bd1eff17c2d09991065de97922948305c6ce4f8523d6f87f`)

## 5. Key Manifests & SHA-256 Integrity

- `reports/phase27/phase27_provenance_manifest.json` (`36/36` verified)
- `reports/phase27/phase27_addendum_manifest.json` (`10/10` verified)
- `reports/phase28/phase28_provenance_report.json` (`13/13` verified)
- `reports/phase29/phase29_provenance_report.json` (`19/19` verified; `40/40` input immutability verified)
- `reports/phase30/phase30_submission_manifest.json` (live-hashed submission index)
