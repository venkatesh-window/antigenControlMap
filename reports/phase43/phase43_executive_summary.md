# Phase 43 — Executive Summary: Fresh-Clone Reproducibility & Test Dependency Correction

**Project:** *CellGemma-Powered Antigen Control Map* (`antigenControlMap`)  
**Base Commit:** `7ded09daf58e06c82d49b2c3fb25078d58507c8d` (`main`)  
**Code Changes in `src/`:** **None** (zero source refactoring; `kaggle_stage1_bundle.zip` and all historical scientific outputs untouched).

---

## 1. Problem Resolved

In Phase 42, a clean `requirements.txt`-only virtual environment ran `app.py` and all `14` Explorer tabs cleanly, while bare `pytest -q` hit `14` collection errors (`ModuleNotFoundError: No module named 'torch'`). Phase 43 audited all `42` test files (`185` tests) and established explicit, zero-CUDA dependency profiles:

- **`requirements.txt`** (updated headers only; backward-compatible `# torch>=2.0.0` marker retained): Core App + Research Pipeline + `pytest` (`28` `torch`-free files = `113` tests; zero CUDA).
- **`requirements-cellgemma-cpu.txt`** (new): Adds **CPU-only `torch>=2.2.0,<3.0.0`** (`--extra-index-url https://download.pytorch.org/whl/cpu`) enabling **all `42` files / `185` tests** with zero CUDA wheels.
- **`requirements-dev.txt`** (new): Local developer/CI alias (`-r requirements-cellgemma-cpu.txt`).
- **`requirements-cloud.txt`** (unchanged): Colab/Kaggle GPU inference stack.
- **`pyproject.toml`** (updated): Documented `cellgemma_torch` marker; zero tests skipped or disabled.

## 2. Clean-Environment Verification Highlights

- Fresh temporary venv (`requirements-dev.txt`): installed **`torch-2.16.0+cpu`** (`cuda_avail=False`), zero conflicts, `0` exceptions on `app.py` and all `14` Explorer tabs, **`185 tests collected in 11.34s`**, `184/185` passed on the first run (`1` comment assertion in `tests/phase30/test_phase30_submission_docs.py:82` caught `# torch>=2.0.0`, immediately restored in `requirements.txt`).
- Post-fix verification: `tests/phase30/` **`3 passed in 0.49s`**, full main-env suite **`185 passed, 1 warning in 184.88s (0:03:04)`**.
- Phase 29 frozen invariants (`296/285/11/0/2/224/70`, `0.355/0.355/0.120`, `w=0.0`) completely preserved; zero GitHub Releases published.

## 3. Deliverables in `reports/phase43/`

1. `phase43_executive_summary.md`
2. `phase43_dependency_audit.md`
3. `phase43_dependency_configuration.md`
4. `phase43_clean_environment_verification.md`
5. `phase43_test_coverage_report.md`
6. `phase43_scientific_regression_report.md`
7. `phase43_manifest.json`
