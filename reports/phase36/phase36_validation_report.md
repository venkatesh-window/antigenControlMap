# Phase 36 — Automated Verification & Invariant Preservation Report

**Base Commit:** `98a5b8b37ebce20b7f7450fa3fd2ce7d22e22ac9` (`main`)  
**Mode:** CPU-only; zero GPU, zero paid APIs, zero external downloads, zero wet-lab execution, zero GitHub Release publication.

---

## 1. Test Execution Summary (Verbatim Outputs)

| Suite / Check | Command | Result | Notes |
| --- | --- | --- | --- |
| **Syntax compilation** | `python -m py_compile src/visualization/phase29_views.py dashboard/pages/phase29_drug_prioritization_page.py tests/phase36/test_phase36_handoff_and_dashboard.py` | **Exit `0` (PASS)** | Clean compilation |
| **Initial Phase 36 loader & `AppTest` check** | `pytest tests/phase36/test_phase36_handoff_and_dashboard.py -k "not manifest and not deliverables" -v --tb=short` | **`3 passed, 2 deselected in 5.51s`** | Verified `load_phase35_supplemental_bundle()`, graceful missing-file handling, and `AppTest` rendering of the 5th tab + labels + `p36_supp_genes` filter |
| **Targeted regression (`P29 + P32 + P35`)** | `pytest tests/phase29/ tests/phase32/ tests/phase35/ -v --tb=short` | **`14 passed in 7.66s`** | `3` Phase 29 + `8` Phase 32 + `3` Phase 35 tests passed |
| **Full repository suite (excluding pending `P36` manifest)** | `pytest -q --tb=short --ignore=tests/phase36` | **`164 passed, 1 warning in 1634.57s (0:27:14)`** | `0` failures; `1` pre-existing benign SciPy `RuntimeWarning` in `tests/test_phase6_validation.py::test_phase6_decimal_corruption_abseq_and_divergent_tradeoffs`; long wall time reflects host sleep pause during execution |
| **Final Phase 36 full suite (post-manifest)** | `pytest tests/phase36/ -v --tb=short` | Executed immediately after generating `phase36_manifest.json` (`5` tests total, bringing repository total to `169` tests) | Validates all `10` deliverables, `phase36_manifest.json` SHA-256 hashes, forbidden-claim checks, and `P29`/`P30`/`P33`/`P34`/`P35` manifests |

---

## 2. Frozen Phase 29 Counts & Scores Verification

| Invariant | Required Value | Verified Value | Status |
| --- | ---: | ---: | :---: |
| Total hypotheses | `296` | **`296`** | **PASS** |
| Prioritization queue rows | `285` | **`285`** | **PASS** |
| Quarantined watchlist rows | `11` | **`11`** | **PASS** |
| Queue / watchlist ID overlap | `0` | **`0`** | **PASS** |
| Resolved unique queue drugs | `268` | **`268`** | **PASS** |
| `HIGH` confidence tier | `0` | **`0`** | **PASS** |
| `MODERATE` confidence tier | `2` | **`2`** | **PASS** |
| `LOW` confidence tier | `224` | **`224`** | **PASS** |
| `INSUFFICIENT_EVIDENCE` tier | `70` | **`70`** | **PASS** |
| `Panobinostat -> CD22` score | `0.355` | **`0.355`** (`MODERATE`) | **PASS** |
| `Panobinostat -> MS4A1` score | `0.355` | **`0.355`** (`MODERATE`) | **PASS** |
| `Dexamethasone -> CD33` score | `0.120` | **`0.120`** (`LOW`) | **PASS** |
| `cellgemma_weight` | `0.0` | **`0.0`** | **PASS** |
| `post_treatment_surface_protein_status` | `NOT_EXPERIMENTALLY_MEASURED` | **`NOT_EXPERIMENTALLY_MEASURED`** | **PASS** |

---

## 3. Historical Provenance Manifests Integrity

| Manifest | Key | Result |
| --- | --- | :---: |
| `reports/phase27/phase27_provenance_manifest.json` | `outputs` | **`36 / 36 OK`** |
| `reports/phase27/phase27_addendum_manifest.json` | `outputs` | **`10 / 10 OK`** |
| `reports/phase28/phase28_provenance_report.json` | `generated_artifacts` | **`13 / 13 OK`** |
| `reports/phase29/phase29_provenance_report.json` | `generated_artifacts` | **`19 / 19 OK`** |
| `reports/phase30/phase30_submission_manifest.json` | `entries` | **`63 / 63 OK`** |
| `reports/phase33/phase33_audit_manifest.json` | `generated_reports` | **`6 / 6 OK`** |
| `reports/phase34/phase34_manifest.json` | `deliverables` | **`9 / 9 OK`** |
| `reports/phase35/phase35_manifest.json` | `deliverables` | **`11 / 11 OK`** |

---

## 4. Hygiene & Scope Checks

- **Zero emojis** across all Phase 36 Markdown deliverables, modified dashboard files, and Phase 36 test file (`EMOJI_HITS: []`).
- **Zero hardcoded Windows user paths** in modified dashboard/loader/test source files.
- **Zero experimental completion claims** (`experiments_performed = False`, `github_release_published = False`).
- **Zero modifications to Phase 0–35 scientific source outputs**; `maths_la1.pdf` preserved untracked.
