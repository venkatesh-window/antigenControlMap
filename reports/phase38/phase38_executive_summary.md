# Phase 38 — Executive Summary: Bulk RNA-seq Integration & End-to-End Validation

**Project:** *CellGemma-Powered Antigen Control Map* (`antigenControlMap`)  
**Base Commit:** `2ed362049cfe711246dc0a86062aaa1c9214dc3e` (`main`)  
**Real Bulk RNA-seq Data Status:** **`AWAITING_REAL_BULK_RNASEQ_DATA`** (`0` real experimental RNA-seq datasets uploaded; `0` new biological validation claims)  
**Synthetic Testing Status:** Verified strictly with isolated `SYNTHETIC_TEST_FIXTURE` counts under `tests/phase38/fixtures/`.

---

## 1. Objective & Deliverables

Phase 38 extends the project with an isolated, CPU-only **PyDESeq2 raw integer-count bulk RNA-seq adapter** (`src/pipeline/phase38/deseq2_adapter.py`), a **safe non-executing interactive experimental upload workflow** (`upload_workflow.py`), a **fail-closed real-data dashboard loader** (`dashboard_loader.py`), and a **7th Explorer tab (`Phase 38 Bulk RNA-seq`)** alongside the upload panel inside `Phase 37 Experimental Validation`.

**Strict separation preserved:**
- Historical Phase 29 scores remain frozen (`296` total = `285` queue + `11` watchlist; `HIGH=0`, `MODERATE=2`, `LOW=224`, `INSUFFICIENT_EVIDENCE=70`; `Panobinostat -> CD22 = 0.355`, `Panobinostat -> MS4A1 = 0.355`, `Dexamethasone -> CD33 = 0.120`; `cellgemma_weight = 0.0`).
- Bulk RNA-seq (`A_BULK_RNASEQ_DESEQ2`), RT-qPCR (`B_RTQPCR`), surface flow (`C_SURFACE_FLOW`), cell health (`D_CELL_HEALTH`), and functional CAR-T (`E_CART_FUNCTIONAL`) remain strictly independent and unpooled (`pooled_with_other_modalities = False`).
- Synthetic test fixtures carry mandatory watermarks (`SYNTHETIC TEST FIXTURE — NOT EXPERIMENTAL DATA`) and are blocked from the real-data dashboard view.

## 2. Reports in `reports/phase38/`

1. `phase38_executive_summary.md`
2. `phase38_deseq2_methodology.md`
3. `phase38_data_dictionary.md`
4. `phase38_upload_validation_report.md`
5. `phase38_dashboard_validation.md`
6. `phase38_reproducibility_report.md`
7. `phase38_scientific_limitations.md`
8. `phase38_validation_report.md`
9. `phase38_manifest.json`
