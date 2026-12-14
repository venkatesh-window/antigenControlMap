# Phase 7 Reproducibility & Provenance Report

- **Generated UTC:** 2026-12-14T05:09:37Z
- **Git Commit (pre-commit HEAD):** `949f749fd291d42b1d2a0ea2f480aa150d33b4b8`
- **Python / OS:** `3.12.10` / `Windows-11-10.0.26300-SP0`
- **Platform / CUDA / Total GPU VRAM / RAM:** `local_cpu_or_workstation` / `False` (None, `None` GB) / `15.64 GB`
- **Random Seed:** `42`
- **Model & Pinned Revision:** `google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76`
- **Exact Phase 7 Gemma-4 NF4 Static Footprint:** `9.78 GB` (`1.445 GB` embed_tokens + `5.637 GB` unquantized PLE table + `~2.70 GB` NF4 linear weights; `~12.4 GB` peak with 8,192-token KV cache).
- **Local Run Command:** `python -m src.pillars.phase7_execution --no-execute-model`
- **Cloud Run Instruction:** Open `notebooks/phase7_colab.ipynb` (Colab Free T4 >= 15 GB) or `notebooks/phase7_kaggle.ipynb` (Kaggle Free T4 x2 recommended; avoid P100 SM 6.0 for 4-bit BnB) and Run All.
