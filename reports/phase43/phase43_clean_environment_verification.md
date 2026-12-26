# Phase 43 — Clean-Environment Verification Log

**Temporary Venv:** `%TEMP%\antigen_p43_venv` (Python `3.12.10`, CPU-only, deleted after verification: `VENV_REMOVED_EXISTS=False`).  
**Profile Tested:** `pip install -r requirements-dev.txt` (includes `requirements.txt` + `requirements-cellgemma-cpu.txt`).

---

## 1. Installed Key Versions (Zero CUDA Wheels)
- **`torch 2.16.0+cpu`** (`torch.cuda.is_available() == False`)
- `streamlit 1.69.0`, `pandas 3.1.2`, `numpy 2.5.5`, `scipy 1.18.1`, `statsmodels 0.15.0`, `scikit-learn 1.10.0`
- `scanpy 1.12.6`, `anndata 0.13.5`, `pydeseq2 0.7.0`, `matplotlib 3.11.2`, `pyarrow 26.0.1`, `pytest 9.2.0`

## 2. Clean-Venv Smoke & Full Collection Checks (Verbatim Output)

```text
CLEAN_DEV_VENV_OK: torch= 2.16.0+cpu cuda_avail= False p29_inv= True p35_complete= True p37= AWAITING_REAL_EXPERIMENTAL_DATA p38= AWAITING_REAL_BULK_RNASEQ_DATA bad_up_valid= False home_exc= 0 p29_exc= 0 tabs= 14
=== CLEAN VENV COLLECT-ONLY ===
185 tests collected in 11.34s
```

- **Clean-venv full `pytest -q --tb=short` (before comment fix):** **`1 failed, 184 passed, 1 warning in 179.66s (0:02:59)`**.
  - **Sole failure caught:** `tests/phase30/test_phase30_submission_docs.py::test_phase30_required_docs_structure_and_mandatory_findings` line `82` (`assert "# torch>=2.0.0" in req`).
  - **Fix applied:** Restored the exact commented line `# torch>=2.0.0  # Optional: required only for Phase 25 Stage 2 POC / legacy CellGemma tests (CPU ok) or cloud GPU notebooks` in `requirements.txt` (zero changes to `tests/phase30/`).

## 3. Post-Fix Verification (Main Dev Environment)
- `pytest tests/phase30/ -v --tb=short`: **`3 passed in 0.49s`**.
- `pytest -q --tb=short`: **`185 passed, 1 warning in 184.88s (0:03:04)`** (`1` pre-existing benign SciPy `RuntimeWarning` in `tests/test_phase6_validation.py`; `0` failures).
- Note: The clean venv had already been removed after its run before restoring the comment-only line; no package specifications changed between the clean-venv run and the comment restoration.
