# Phase 4 Reproducibility & Provenance Protocol

## 1. Deterministic Seeding & Execution Tracking

- **Fixed Random Seed:** `42` applied identically across Python `random`, NumPy, `PYTHONHASHSEED`, CellGemma repeated-sampling seeds, and Colab/Kaggle notebooks.
- **Machine-Readable Execution Manifest:** Every run persists `reports/phase4/phase4_manifest.json` capturing:
  - ISO-8601 UTC execution timestamp
  - Git commit SHA (`git rev-parse HEAD`)
  - Platform detection (`google_colab`, `kaggle_notebook`, `local_cpu_or_workstation`)
  - Full `runtime_resource_report.json` hardware/software snapshot (OS, Python version, CPU count, system RAM, disk free, CUDA availability, GPU name/VRAM, PyTorch & ML package versions)
  - `cellgemma_inference_executed` and `cellgemma_weights_downloaded` boolean status flags
  - Decoder compatibility and `ball_decoder_exists: false`
  - Dataset verification results (`cloud_input_audit.csv`)
  - Complete output paths and known limitations

## 2. Reproducible Commands

### Local CPU Verification (Conventionals + Live API Caching + Registry/Six Pillars)
```bash
python -m src.pillars.phase4_pipeline
pytest -v
streamlit run app.py
```

### Cloud GPU Notebook Execution (Colab Free / Kaggle Free)
Open `notebooks/phase4_colab.ipynb` (or `notebooks/phase4_kaggle.ipynb`) and run Cells 1–10 sequentially with `RANDOM_SEED = 42`. Stages persist SHA-256 checksums to `phase4_checkpoints.json` for safe resume after runtime interruption.

## 3. Git & Storage Separation Policy

Never stage or commit:
- `models/` or downloaded `*.safetensors` weights (~15.46 GB)
- `data/raw/` or `data/processed/` matrices and cached parquet/H5AD files
- Temporary `checkpoints/` or export `.zip` bundles
- `.env` secrets or Google Drive credential files
