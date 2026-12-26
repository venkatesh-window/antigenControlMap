# Phase 43 — Separated Dependency Profiles & Configuration

All dependency changes are minimal, backward-compatible, and require **zero GPU/CUDA wheels** for local usage or full `185`-test verification.

## 1. Dependency Profile Matrix

| Profile File | Dependency Group(s) Included | GPU / CUDA? | Install Command | Intended Use & Expected Test Coverage |
| --- | --- | :---: | --- | --- |
| **`requirements.txt`** | Core App + Research Pipeline (`pydeseq2`, `anndata`, `scanpy`, `gseapy`, `GEOparse`, `lxml`) + `pytest` | **No** | `pip install -r requirements.txt` | Lightweight Explorer (`streamlit run app.py`) & `28` `torch`-free test files (**`113` tests**) |
| **`requirements-cellgemma-cpu.txt`** | Everything in `requirements.txt` + **CPU-only `torch>=2.2.0,<3.0.0`** (`--extra-index-url https://download.pytorch.org/whl/cpu`) | **No** | `pip install -r requirements-cellgemma-cpu.txt` | Full **`42`-file / `185`-test** repository suite (`pytest -q`), zero CUDA wheels |
| **`requirements-dev.txt`** | Local development/CI alias (`-r requirements-cellgemma-cpu.txt`) | **No** | `pip install -r requirements-dev.txt` | Recommended fresh-clone developer setup (`streamlit run app.py` + `pytest -q`) |
| **`requirements-cloud.txt`** | Everything in `requirements.txt` + `huggingface_hub`, `safetensors`, `transformers`, `accelerate`, `bitsandbytes`, `psutil`, `nbformat` | Cloud GPU (Colab/Kaggle T4) | `pip install -r requirements-cloud.txt` | Remote cloud GPU CellGemma Stage 1 execution only |

## 2. Pytest Configuration (`pyproject.toml`)
- Preserves `pythonpath = ["."]` and `testpaths = ["tests"]`.
- Adds documented marker `cellgemma_torch` (`tests requiring optional CPU-compatible PyTorch via requirements-cellgemma-cpu.txt or requirements-dev.txt`).
- **Zero silent skips:** No historical tests were skipped, deleted, or modified.

## 3. Files Modified / Added in Phase 43 (No `src/` Edits)
- Modified: `requirements.txt` (explicit 4-group section headers preserving every package), `pyproject.toml` (documented marker).
- Added: `requirements-cellgemma-cpu.txt`, `requirements-dev.txt`.
- Unchanged: `requirements-cloud.txt`, `src/cellgemma/__init__.py`, `kaggle_stage1_bundle.zip`, and all Phase 0–42 scientific files.
