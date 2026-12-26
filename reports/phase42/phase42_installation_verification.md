# Phase 42 — Clean-Environment Installation & Regression Verification

**Clean Venv Tested:** Temporary isolated venv outside the repository (`%TEMP%\antigen_p42_venv`, Python `3.12.10`, CPU-only, deleted after verification: `VENV_REMOVED_EXISTS=False`).  
**Commands Executed:** `python -m venv`, `pip install --upgrade pip`, `pip install -r requirements.txt`, runtime & `AppTest` smoke script, clean-venv `pytest -q`, and main-env `pytest -q`.

---

## 1. Clean-Venv Dependency Installation

- **Result:** **PASS** (`0` conflicts, `8m45s` total including post-install smoke checks).
- **Notable resolved versions (latest compatible PyPI wheels):** `streamlit 1.69.0`, `pandas 3.1.2`, `numpy 2.5.5`, `scipy 1.18.1`, `statsmodels 0.15.0`, `scikit-learn 1.10.0`, `scanpy 1.12.6`, `anndata 0.13.5`, `pydeseq2 0.7.0`, `matplotlib 3.11.2`, `pyarrow 26.0.1`, `pytest 9.2.0`.

## 2. Clean-Venv Functional Smoke Checks (Verbatim Output)

```text
CLEAN_VENV_OK: p29_inv= True p35_complete= True p37= AWAITING_REAL_EXPERIMENTAL_DATA p38= AWAITING_REAL_BULK_RNASEQ_DATA missing_p29_ready= False missing_p35_ready= False bad_up_valid= False home_exc= 0 p29_exc= 0 tabs= 14
```

| Check | Result |
| --- | :---: |
| Dependency installation (`requirements.txt`, CPU-only) | **PASS** |
| Application startup (`app.py` via `AppTest`) | **PASS** (`0` exceptions) |
| Dashboard navigation (`Phase 29 Drug Prioritization Explorer`) | **PASS** (`0` exceptions, `14` total tabs/sub-tabs) |
| Phase 29 data loading & invariants | **PASS** (`p29_inv=True`) |
| Phase 35 supplemental evidence | **PASS** (`p35_complete=True`) |
| Phase 37 experimental validation | **PASS** (`AWAITING_REAL_EXPERIMENTAL_DATA`) |
| Phase 38 bulk RNA-seq upload safeguard | **PASS** (`AWAITING_REAL_BULK_RNASEQ_DATA`, `.py` rejected: `bad_up_valid=False`) |
| Missing-data handling (empty `tmp_path`) | **PASS** (`missing_p29_ready=False`, `missing_p35_ready=False`, `0` crashes) |

## 3. Clean-Venv `pytest -q` Finding (`torch` Optionality)

Running bare `pytest -q` inside the `requirements.txt`-only venv returned **`14` collection errors** (`ModuleNotFoundError: No module named 'torch'`), all inside legacy `src/cellgemma/` / PyTorch test modules (`test_phase4_cloud_cellgemma.py`, `test_phase5_cellgemma.py`, `test_phase6_execution.py`, `test_phase6_pillars.py`, `test_phase7_execution_and_validation.py`, `test_phase8_visibility_and_inference.py`, `test_phase9_live_validation.py`, `test_phase10_cloud_feasibility.py`, `test_phase12_recovery_validation.py`, `test_phase14_platform.py`, `test_phase15_fixes.py`, `test_phase15_validation.py`, `test_phase25_stage2_poc.py`, `test_phase26_stage1_prep.py`).

- **Why:** `torch` is intentionally commented out as optional in `requirements.txt` to keep the base CPU-only dashboard install lightweight.
- **Documented evaluator workarounds:**
  1. Run the `torch`-free suite directly: `pytest tests/phase29/ tests/phase32/ tests/phase35/ tests/phase36/ tests/phase37/ tests/phase38/ tests/phase39/ tests/phase40/ -v`
  2. Or install CPU-only PyTorch before full `pytest -q`: `pip install torch --index-url https://download.pytorch.org/whl/cpu`

## 4. Full Repository Regression (Main Dev Environment — `torch` Installed)

- **Command:** `pytest -q --tb=short`
- **Result:** **`185 passed, 1 warning in 197.92s (0:03:17)`** (`1` pre-existing benign SciPy `RuntimeWarning` in `tests/test_phase6_validation.py`; `0` failures).
- **Historical manifests (`14/14`):** **`221 / 221` entries verified OK**.
