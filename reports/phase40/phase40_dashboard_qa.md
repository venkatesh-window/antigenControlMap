# Phase 40 — Dashboard Quality Assurance Report

**Testing Framework:** `streamlit.testing.v1.AppTest` (`streamlit 1.68.0`, CPU-only, offline, zero Chrome remote debugging required)  
**Target Entry Points:** `app.py` and `dashboard/pages/phase29_drug_prioritization_page.py`

> **Methodological Limitation (Mandatory Disclosure):** Automated headless `AppTest` verifies Python execution, state transitions, widget availability, rendered text/warnings, DataFrame structures, and exception-free rendering across all tabs. **Headless `AppTest` is NOT equivalent to live visual browser verification** (pixel layout, CSS wrapping, font rendering, scroll clipping, and hover tooltips cannot be inspected without a browser). No screenshots were fabricated.

---

## 1. Comprehensive 7-Tab & Nested Section QA Matrix

| Tab / Section | Interactive Test Executed | Verified Outcome | Status |
| --- | --- | --- | :---: |
| **`app.py` Home** | Full multipage boot | `0` exceptions; sidebar & navigation loaded | **PASS** |
| **Header + KPI Strip + Scientific Interpretation** | Render KPI strip (`296`, `268`, `0`, `2`, `224`, `70`) & Phase 40 expander | All 8 interpretation bullets present; `HIGH = 0`, `cellgemma_weight = 0.0` | **PASS** |
| **Tab 1: Prioritization Queue** | Filter `"Panobinostat"` (`285 -> 4`); filter `"__nonexistent__"` (empty state); toggle `"Full Audit View (26 cols)"`; clear; verify `p32_dl_csv` & `p32_dl_md` | Queue narrows accurately, friendly empty-state `st.info` appears, both download buttons render | **PASS** |
| **Tab 2: Evidence Inspector** | Switch `"Prioritization Queue"` <-> `"Quarantined Watchlist"`; check 3 separated protein sub-tabs (`Baseline Surface`, `Baseline Total Lysate`, `Post-Treatment Surface`) | `NOT_EXPERIMENTALLY_MEASURED`, `cellgemma_weight = 0.0`, `17 PASS_WITH_QC_FLAGS` visible | **PASS** |
| **Tab 3: Quarantined Watchlist** | Verify `11 / 11` default, `1 / 11` on `"Panobinostat"`, `p32_dl_wl_csv` download button | Quarantine warning banner & `Malt1-Mi2` isolation verified | **PASS** |
| **Tab 4: Figures & Provenance** | Verify all `6` authoritative PNGs exist on disk + source list | `6/6` PNGs verified (`fig1`..`fig6`) | **PASS** |
| **Tab 5: Phase 35 Supplemental** | Verify 4 separated sub-tabs (`GTEx v8`, `HPA`, `DepMap CN`, `GSE302493`); filter `p36_supp_genes = ["CD33"]` | `BASELINE ONLY`, `NOT POST-TREATMENT`, `NOT CLINICALLY VALIDATED`, `MISSING_NOT_REPORTED` present | **PASS** |
| **Tab 6: Phase 37 Experimental Validation + Phase 38 Upload** | Verify `AWAITING_REAL_EXPERIMENTAL_DATA`, schema table, 4-tier placeholder table, upload widgets, stale-state clearing & `"Clear Staged Upload"` button | `0` exceptions; safe rejection verified on `.py` / path-traversal / bad-checksum / fractional-count uploads | **PASS** |
| **Tab 7: Phase 38 Bulk RNA-seq** | Verify `AWAITING_REAL_BULK_RNASEQ_DATA`, `Surface Protein From RNA = NEVER`, `Phase 29 Score Impact = NONE`, unpooled 5-modality scaffold | `0` exceptions; `MISSING_NOT_PROVIDED` explicit | **PASS** |

---

## 2. Hardening Defects Fixed in Phase 40

1. **Stale upload-validation state:** Previously, removing all uploaded files left `st.session_state["p38_upload_validation"]` displaying stale errors or previews. Fixed by clearing state when `uploaded` is empty and adding an explicit **`Clear Staged Upload`** button.
2. **Unhandled staging exception guard:** Wrapped `stage_and_validate_uploads(...)` in a safe `try/except` block displaying `st.error(...)` without crashing the page or touching repository files.
3. **Inline scientific-interpretation guidance:** Added the collapsible **`Scientific Interpretation & Confidence-Tier Guide (Read First)`** expander so external demo viewers immediately see confidence-tier rules, RNA-vs-surface boundaries, and `HIGH = 0` reasoning inside the app itself.
