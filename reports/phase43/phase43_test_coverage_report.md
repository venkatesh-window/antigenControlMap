# Phase 43 — Repository Test Coverage Breakdown by Profile

| Profile | Files Collected | Tests Collected / Executed | Notes |
| --- | ---: | ---: | --- |
| **`requirements.txt` (core CPU-only, no `torch`)** | `28` `torch`-free files | **`113` tests** | Explicit command: exclude the `14` legacy `torch`-dependent files (zero silent skips); full `app.py` + Phases 0–3, 13, 16–24, 27–40 covered |
| **`requirements-cellgemma-cpu.txt` / `requirements-dev.txt`** | **`42` / `42` files** | **`185` / `185` tests** | Bare `pytest -q` collects and executes **`100%`** of tests with CPU-only `torch` (zero CUDA wheels) |

*(Note: `113 + 72 = 185` tests across `28 + 14 = 42` test files. Zero tests were skipped, disabled, or deleted.)*

## Command Reference for Fresh-Clone Evaluators

- **Explorer + Phase 29–40 regression (no `torch`):**
  ```powershell
  pip install -r requirements.txt
  pytest tests/phase29 tests/phase32 tests/phase35 tests/phase36 tests/phase37 tests/phase38 tests/phase39 tests/phase40 -v
  ```
- **Complete `185`-test suite (CPU-only PyTorch, zero CUDA):**
  ```powershell
  pip install -r requirements-dev.txt
  pytest -q
  ```
