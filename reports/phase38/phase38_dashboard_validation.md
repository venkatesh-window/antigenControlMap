# Phase 38 — Dashboard Validation Report

**Modified File:** [phase29_drug_prioritization_page.py](file:///c:/Users/gsven/antigenControlMap/dashboard/pages/phase29_drug_prioritization_page.py) (`+175/-1` lines).  
**All 6 Existing Tabs Preserved:** `Prioritization Queue`, `Evidence Inspector`, `Quarantined Watchlist`, `Figures & Provenance`, `Phase 35 Supplemental Safety & Baseline Context`, `Phase 37 Experimental Validation` (now hosting the Phase 38 safe upload expander).  
**New 7th Tab:** **`Phase 38 Bulk RNA-seq`**.

## Verified Capabilities (`streamlit.testing.v1.AppTest`)
- Default real-data loader returns `AWAITING_REAL_BULK_RNASEQ_DATA` (`is_real_experimental_data = False`, `Surface Protein From RNA = NEVER`, `Phase 29 Score Impact = NONE`) and renders the unpooled 5-modality scaffold (`MISSING_NOT_PROVIDED`).
- Fail-closed guard blocks `SYNTHETIC_TEST_FIXTURE` JSON inside `reports/phase38/runtime_real_run/` (`BLOCKED_NON_REAL_DATA`, `payload = None`).
- Interactive session-upload runs display mandatory `SYNTHETIC TEST FIXTURE — NOT EXPERIMENTAL DATA` error banners when synthetic, alongside sample metadata/groups/replicates/batch, PCA/distance/volcano PNG figures, top DE genes, target-antigen summaries (`CD19`, `CD22`, `MS4A1`, `CD33`, `CD276`, `CD79A`, `CD72`), 5-modality comparison, QC warnings, and software versions/input SHA-256 JSON.
- Existing Phase 29 KPI metrics (`296`, `268`, `0`, `2`, `224`, `70`) remain identical.
- Browser note: Verified headlessly via `streamlit.testing.v1.AppTest` (Chrome `DevToolsActivePort` unavailable in this environment).
