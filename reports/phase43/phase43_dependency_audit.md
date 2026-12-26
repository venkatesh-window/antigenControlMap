# Phase 43 — PyTorch & Dependency Audit

## 1. Root Cause of Phase 42 Clean-Venv Collection Errors
- Across all **`42` test files (`185` tests)**, static AST inspection confirmed the **only** third-party package imported by any test file outside `requirements.txt` is **`torch`** (zero test files import `transformers`, `accelerate`, `bitsandbytes`, `safetensors`, `huggingface_hub`, `psutil`, or `nbformat`).
- All `14` failing legacy files (`72` tests) fell into two distinct categories:
  1. **Direct `import torch` (`6` files, `35` tests):** mock tensors, quantization helpers, or Phase 25 CPU PyTorch POC (`0` require a real GPU/CUDA device).
  2. **Transitive import via `src/cellgemma/__init__.py` (`8` files, `37` tests):** `src/cellgemma/__init__.py` eagerly imports `inference_engine` (`model_loader` -> `import torch`) and `upstream_audit` (`import torch`). Leaving `src/cellgemma/__init__.py` untouched preserves compatibility with the tracked `kaggle_stage1_bundle.zip` (`71` internal SHA-256 hashes) and avoids unnecessary source refactoring.

## 2. Exact Per-File Audit of the `14` Legacy Files (`72` Tests)

| Test File | Tests | Direct `import torch`? | Imports `src.cellgemma`? | Mentions `cuda`? | Real GPU Required? |
| --- | ---: | :---: | :---: | :---: | :---: |
| `tests/test_phase4_cloud_cellgemma.py` | `6` | Yes | Yes | Yes (mocked) | No |
| `tests/test_phase5_cellgemma.py` | `3` | No | Yes | No | No |
| `tests/test_phase6_execution.py` | `2` | No | Yes | No | No |
| `tests/test_phase6_pillars.py` | `1` | No | No (via `src.pillars`) | No | No |
| `tests/test_phase7_execution_and_validation.py` | `4` | Yes | Yes | Yes (mocked) | No |
| `tests/test_phase8_visibility_and_inference.py` | `5` | Yes | Yes | Yes (mocked) | No |
| `tests/test_phase9_live_validation.py` | `9` | No | Yes | Yes (mocked) | No |
| `tests/test_phase10_cloud_feasibility.py` | `5` | No | Yes | Yes (mocked) | No |
| `tests/test_phase12_recovery_validation.py` | `4` | No | Yes | Yes (mocked) | No |
| `tests/test_phase14_platform.py` | `7` | No | Yes | No | No |
| `tests/test_phase15_fixes.py` | `6` | Yes | Yes | No | No |
| `tests/test_phase15_validation.py` | `6` | No | Yes | No | No |
| `tests/test_phase25_stage2_poc.py` | `3` | Yes | No | No | No |
| `tests/test_phase26_stage1_prep.py` | `11` | Yes | Yes | Yes (mocked) | No |
| **Total (`14` files)** | **`72`** | `6` direct | `12` direct `src.cellgemma` | `7` mocked CUDA | **`0` require GPU** |

## 3. Manifest Lock Check
Zero historical manifests hash `requirements.txt`, `requirements-cloud.txt`, `pyproject.toml`, or `src/cellgemma/__init__.py`.
