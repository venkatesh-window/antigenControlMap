# Phase 35 — Clean Fresh-Clone Reproducibility Guide

**Repository:** `https://github.com/venkatesh-window/antigenControlMap` (`main`)  
**Total Budget:** INR 0 (CPU-only local workflow; zero paid APIs or cloud subscriptions)

---

## 1. Zero-Extra-Download Dashboard & Audit Quick Start

Works immediately from a clean clone using only Git-tracked CSVs, manifests, figures, and docs:

```powershell
git clone https://github.com/venkatesh-window/antigenControlMap.git
cd antigenControlMap
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
pytest tests/phase30/ tests/phase32/ tests/phase34/ tests/phase35/ -v --tb=short
streamlit run app.py
```

Open **Phase 29: Unified Drug Prioritization -> Phase 29 Drug Prioritization Explorer** in the left sidebar.

### Core Dependencies (`requirements.txt`)
- Base CPU stack: `streamlit`, `pandas`, `numpy`, `scipy`, `statsmodels`, `scikit-learn`, `scanpy`, `anndata`, `gseapy`, `matplotlib`, `seaborn`, `openpyxl`, `requests`, `PyYAML`, `pydantic`, `python-dotenv`, `GEOparse`, `lxml`, `pyarrow`, `pydeseq2>=0.7.0,<1.0.0`, `pytest`.
- Optional PyTorch (`# torch>=2.0.0`) only for Phase 25 Stage 2 POC or cloud notebooks.
- Cloud GPU stack (`requirements-cloud.txt`): `huggingface_hub`, `safetensors`, `transformers>=5.18.0`, `accelerate`, `bitsandbytes`, `psutil`, `nbformat`.

---

## 2. Re-Executing Phases 28 & 29 on a Fresh Clone

Requires (a) the external `29,457` B Phase 27 ZIP and (b) the `8` gitignored public-source inputs (`49.6 MB`):

### External CellGemma Archive (once published or downloaded manually)
- Filename: `phase27_kaggle_cellgemma_outputs.zip` (`29,457` B)
- Expected SHA-256: `b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561`
- Verify: `Get-FileHash <path>\phase27_kaggle_cellgemma_outputs.zip -Algorithm SHA256`

### Eight Gitignored Phase 29 Inputs (`49,612,873` B total; NOT uploaded to Git)

| # | Path | Bytes | Public Origin / Rebuild |
|---:| --- | ---: | --- |
| 1 | `data/processed/phase27/gse214319_gene_mapping.csv` | `3,034,408` | `src.pipeline.phase27_pipeline` Stage A (NCBI GEO `GSE214319`) |
| 2 | `data/processed/protein/PXD016800/pxd016800_surfaceome_log2.parquet` | `705,772` | Phase 2 PRIDE `PXD016800` |
| 3 | `data/processed/protein/PXD016800/pxd016800_sample_metadata.csv` | `3,061` | Phase 2 metadata |
| 4 | `data/raw/geo/phase6/GSE302493_Matrix_all_samples.csv.gz` | `12,260,336` | NCBI GEO `GSE302493` (existence/hash check) |
| 5 | `data/processed/protein/CCLE_PROTEOMICS_2020/ccle_total_protein_normalized.parquet` | `33,579,505` | Gygi Lab / DepMap CCLE (total lysate only) |
| 6 | `data/processed/protein/CCLE_PROTEOMICS_2020/ccle_protein_sample_metadata.csv` | `23,436` | Phase 2 metadata |
| 7 | `data/processed/protein/HPA_ANTIGEN_PANEL_P5/hpa_20gene_expanded_evidence.csv` | `5,742` | HPA public API (Phase 5) |
| 8 | `data/processed/perturbation/GSE190841/GSE190841_cd19_apa_events.csv` | `613` | Empty (`0` data rows, NCBI GEO `GSE190841`) |

### Commands (Repository-Relative Overrides; Never Rely on Hardcoded Windows Paths)

```powershell
python -m src.pipeline.phase28.qc_analysis --input-zip <path>/phase27_kaggle_cellgemma_outputs.zip --reports-dir reports/phase28
python -m src.pipeline.phase29.run_phase29 --downloads-zip <path>/phase27_kaggle_cellgemma_outputs.zip --reports-dir reports/phase29
```

---

## 3. Known Restrictions & Excluded Data

- **Never uploaded to Git:** Raw datasets (`data/raw/`, `data/processed/`, `469` files / `6.75 GB`), `cropseq_nalm6.rds` (`867.07 MiB`, free Synapse `syn53165493`), `google/cellgemma-e4b` model weights, auth-gated `CYTOBANK_121064/121078/121091` and `DRUGBANK_PUBLIC`.
- **Full Phases 0–27 rebuild:** Requires downloading those public repositories + free Kaggle GPU for Stage 1.
- **Historical provenance JSONs:** Retain original author Windows paths for exact audit traceability; CLI flags `--input-zip` and `--downloads-zip` work cross-platform.
