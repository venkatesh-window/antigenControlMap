# Phase 5 Cloud & Local Execution Guide

## 1. Local CPU Verification (Developer Workstation)
Run all non-LLM Phase 5 modules (DepMap 227.75 MB Absolute CN streaming, 20-gene HPA expansion, 4 B-ALL GEO cohorts, live HF decoder compatibility audit, Drug Refinement, Six-Pillar comparison, Wet-Lab protocol, and static PNG figures):

```bash
python -m src.pillars.phase5_pipeline
pytest -v
streamlit run app.py
```

On CPU-only hosts (`cuda_available=False`), CellGemma logs `skipped_hardware` honestly without downloading the 15.46 GB BF16 shards.

## 2. Google Colab Free GPU Execution
1. Open [https://colab.research.google.com/](https://colab.research.google.com/) and load `notebooks/phase5_colab.ipynb` from `https://github.com/venkatesh-window/antigenControlMap` (`main`).
2. Select **Runtime -> Change runtime type -> T4 GPU** (free tier).
3. Run Cells 1–4 to clone the repo, install `requirements-cloud.txt`, verify >=11.5 GB GPU VRAM (for 4-bit NF4 quantization; note 15.46 GB BF16 + 8,192 KV cache exceeds 16 GB T4 without quantization), optionally mount Google Drive, and inspect the 13 CellGemma decoders.
4. Run Cell 5 to execute Stage 1 + Stage 2 perturbations with per-task SHA-256 checkpoints alongside B-ALL, CN, HPA, and drug refinement analyses.
5. Run Cell 6 to verify checkpoint checksums and download `phase5_reports_bundle.zip`.

## 3. Kaggle Notebooks Free (Backup)
Upload `notebooks/phase5_kaggle.ipynb` to [https://www.kaggle.com/code](https://www.kaggle.com/code), enable **Internet: ON** and **GPU P100** or **GPU T4 x2** in Notebook Settings, run Cells 1–4, and download `phase5_reports_bundle.zip` from the Kaggle Output pane.
