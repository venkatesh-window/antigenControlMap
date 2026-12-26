# Phase 39 — Validation & Regression Verification Report

**Base Commit:** `d90a9f60c3a195485064230319532d9e1024717d` (`main`)

## 1. Test Execution Summary (Verbatim Outputs)

| Suite / Check | Command | Result |
| --- | --- | --- |
| **Targeted regression (`P29 + P32 + P35 + P36 + P37 + P38`)** | `pytest tests/phase29/ tests/phase32/ tests/phase35/ tests/phase36/ tests/phase37/ tests/phase38/ -v --tb=short` | **`29 passed in 52.13s`** (`0` warnings) |
| **Full repository `pytest` suite (excl. pending `P39` manifest)** | `pytest -q --tb=short --ignore=tests/phase39` | **`179 passed, 1 warning in 192.92s (0:03:12)`** |
| **Phase 39 verification suite (post-manifest)** | `pytest tests/phase39/ -v --tb=short` | Executed immediately after writing `phase39_manifest.json` (`3` tests; brings verified total to `182` tests) |

*(The single warning is the pre-existing benign SciPy `RuntimeWarning` in `tests/test_phase6_validation.py::test_phase6_decimal_corruption_abseq_and_divergent_tradeoffs`. Zero failures.)*

## 2. Scientific & Provenance Invariants Verified

- **`GSE214319` (`dexamethasone`, `n=2 vs 2`):** `max_abs_diff_log2fc = 0.0`, `max_abs_diff_padj = 0.0`, `15/15` exact label match vs Phase 27 Stage B; `standard_phase38_min_bio_reps_relaxed = False`; `is_prospective_panobinostat_validation = False`; `source_files_immutable_verified = True`; `3/3` run manifests verified (`45/45` files OK).
- **Phase 29 frozen invariants:** `296` total (`285` queue + `11` watchlist), `HIGH=0`, `MODERATE=2`, `LOW=224`, `INSUFFICIENT_EVIDENCE=70`, `Panobinostat -> CD22 = 0.355`, `Panobinostat -> MS4A1 = 0.355`, `Dexamethasone -> CD33 = 0.120`, `cellgemma_weight = 0.0`.
- **All `11` historical manifests verified:** `193/193` entries OK (`P27: 36/36`, `P27 addendum: 10/10`, `P28: 13/13`, `P29: 19/19`, `P30: 63/63`, `P33: 6/6`, `P34: 9/9`, `P35: 11/11`, `P36: 9/9`, `P37: 9/9`, `P38: 8/8`).
- **Stage 1 archive verified (NOT published):** `29,457` B, `CRC_BAD = None`, `4/4` files listed, `0` weights.
- **Dashboard QA:** `streamlit run app.py` health `200 ok`; headless `AppTest` `0` exceptions across `app.py` + `14` tabs/sub-tabs; live Chrome DevTools screenshots `BLOCKED` (`DevToolsActivePort` ENOENT).
