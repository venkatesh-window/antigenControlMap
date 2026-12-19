# Reproducibility Guide — Phase 14

**Repository:** `https://github.com/venkatesh-window/antigenControlMap` (`main` branch)  
**Budget:** INR 0 (CPU-only local execution; optional free Colab/Kaggle GPU for CellGemma pilot)

## 1. Tested Local Environment

- **OS:** `Windows-11-10.0.26300-SP0`
- **Python:** `3.12.10` (`12` CPU cores, `15.64 GiB` RAM, `~196 GB` free disk)
- **GPU present:** `NVIDIA GeForce RTX 3050 6GB Laptop GPU` (`6.0 GiB` VRAM; **NOT** used because `torch 2.14.1+cpu` and `< 9.071 GiB` required for 4-bit NF4 CellGemma)
- **Key installed package versions:** `pandas 3.0.5`, `numpy 2.5.2`, `scipy 1.18.1`, `scanpy 1.12.6`, `anndata 0.13.5`, `matplotlib 3.11.2`, `seaborn 0.13.2`, `scikit-learn 1.9.0`, `streamlit 1.68.0`, `pyyaml 6.0.3`, `requests 2.34.2`, `openpyxl 3.1.5`, `pyarrow 26.0.1`, `pytest 9.1.1`, `torch 2.14.1+cpu`

## 2. Exact CPU Reproduction Commands (Windows PowerShell 5.1)

```powershell
# 1. Clone and install dependencies
git clone https://github.com/venkatesh-window/antigenControlMap.git
cd antigenControlMap
pip install -r requirements.txt

# 2. Download verified public Phase 14 datasets (~2.2 GB into git-ignored data/raw/)
python -m src.data.phase14_downloader

# 3. Build central Phase 14 dataset registry (27 datasets)
python -m src.data.phase14_dataset_registry

# 4. Run multi-modal bioinformatics pipeline (GSE153697, GSE176418, IKAROS 2025, Mendeley CITE-seq, GSE235760, GTEx, ChEMBL)
python -m src.preprocessing.phase14_multimodal

# 5. Run CellGemma two-stage compatibility & hardware audit (does NOT download 15.46 GB weights)
python -m src.cellgemma.phase14_inference_audit

# 6. Run Six-Pillar scoring, two-route drug ranking, AntigenBench & leakage audit
python -m src.pillars.phase14_scoring_and_validation

# 7. Generate 300 DPI Phase 14 figures (reports/phase14/figures/)
python -c "from src.visualization.phase14_plots import generate_phase14_figures; print(generate_phase14_figures())"

# 8. Run full Phase 0-14 test suite
pytest -v

# 9. Launch Streamlit dashboard (local CPU, no GPU required)
streamlit run app.py
```

## 3. Prior Phases (0–13) Preservation

All prior phase modules and commands remain reproducible without modification:
- Phase 2/3: `python -m src.data.data_downloader --max-size-mb 550`, `python -m src.preprocessing.preprocessing_pipeline`
- Phases 4–12: `python -m src.pillars.phase4_pipeline`, `phase5_pipeline`, `phase6_consolidation`, `phase7_execution --no-execute-model`, `phase8_execution --no-execute-model`, `phase9_execution --no-execute-model`, `phase10_execution --no-execute-model`, `phase12_execution --no-execute-model`
- Phase 13: `python -m src.pillars.phase13_integration` (reproduces `285` ledger rows, `82` drugs, `6` figures, `PAX5 0.6926`)

## 4. Random Seeds & Stability

Phase 14 ranking bootstrap and sensitivity checks use explicit seeds (`42`, `123`, `2026`). Verified inter-seed Spearman stability (`reports/phase14/phase14_ranking_stability.json`):
- `seed_42`: `0.9844`
- `seed_123`: `1.0000`
- `seed_2026`: `0.9935`

## 5. Free Cloud CellGemma Pilot Execution (INR 0)

- Notebook: `notebooks/phase14_cellgemma_pilot.ipynb`
- Pinned model: `google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76` (`apache-2.0`, `gated: false`)
- Supported free cloud tiers: Google Colab Free (`T4 16 GB`), Kaggle Notebooks Free (`GPU T4 x2`).
- Preflight cell runs **before** any weight download to verify `mem_get_info` free VRAM, PyTorch CUDA, `transformers`, and tiny NF4 kernel support. Model artifacts cache in ephemeral VM storage (never Drive quota).

## 6. Key Configuration Files

- `config/phase14_config.yaml`: Phase 14 dataset targets, antigen panel, CellGemma pilot list, and safety rules.
- `config/project_config.yaml`, `config/phase5_config.yaml`–`phase13_config.yaml`, `config/settings.py`: Preserved Phase 0–13 configs.
