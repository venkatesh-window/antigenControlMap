# Phase 44 — Application Verification Report (Headless `AppTest`)

**Application Entry Points:** `app.py` and `dashboard/pages/phase29_drug_prioritization_page.py`  
**Verification Method:** Headless `streamlit.testing.v1.AppTest` (`default_timeout=30`) + direct Python helper checks (`filter_prioritization_df`, `format_ranking_export_df`, `build_markdown_export`, `stage_and_validate_uploads`).

> **Honest Browser Verification Disclosure:** Live visual browser verification (Chrome DevTools / rendered screenshots) was **NOT performed in Phase 44**. Prior Phase 39 checks already recorded that live Chrome DevTools automation was unavailable (`DevToolsActivePort` missing). Accordingly, **no visual screenshots are included or claimed**, and automated headless `AppTest` verification is **not** equivalent to manual visual inspection of CSS, chart alignment, responsive overflow, or fonts in a browser.

---

## 1. End-to-End Headless `AppTest` Verification Results

| Workflow Step | Exact Command / Interaction | Observed Result | Status |
| --- | --- | --- | --- |
| **Dashboard startup** | `AppTest.from_file("app.py").run()` + `AppTest.from_file("dashboard/pages/phase29_drug_prioritization_page.py").run()` | `home_exc=0`, `p29_exc=0`, `tabs=14` (`7` top-level + `7` nested) | PASS |
| **Tab structure & navigation** | Enumerate all `at.tabs` labels | All `14` expected tabs rendered cleanly | PASS |
| **Antigen selection** | `p32_antigens` set to `["CD22", "MS4A1"]` | `Prioritization Queue (85 / 285)`, `Quarantined Watchlist (3 / 11)`, `0` exceptions | PASS |
| **Drug search & filtering** | `p32_drug_search` set to `"Panobinostat"` (combined with `CD22`, `MS4A1`) | `Prioritization Queue (2 / 285)`, `Quarantined Watchlist (0 / 11)`, `0` exceptions | PASS |
| **Evidence inspector + watchlist** | `p32_inspector_source` set to `"Quarantined Watchlist"` | `0` exceptions; watchlist remains strictly separated | PASS |
| **Phase 35 supplemental safety** | `p36_supp_genes` set to `["CD33", "GPNMB"]` | `0` exceptions; `Phase 29 Score Impact=NONE` metric preserved | PASS |
| **Summary & status metrics** | Inspect `at.metric` values | `Total Hypotheses=296`, `HIGH=0`, `MODERATE=2`, `Ingestion Status=AWAITING_REAL_EXPERIMENTAL_DATA`, `Bulk RNA-seq Status=AWAITING_REAL_BULK_RNASEQ_DATA`, `Data Provenance=NONE_SUPPLIED`, `Surface Protein From RNA=NEVER`, `Phase 29 Score Impact=NONE` | PASS |
| **Required scientific disclaimers** | Scan rendered markdown, warnings, errors, info, captions, and metrics | `6/6` required tokens present: `BASELINE ONLY`, `NOT POST-TREATMENT`, `NOT CLINICALLY VALIDATED`, `MISSING_NOT_REPORTED`, `AWAITING_REAL_EXPERIMENTAL_DATA`, `AWAITING_REAL_BULK_RNASEQ_DATA` | PASS |
| **Collapsible guide & upload expanders** | Enumerate `at.expander` labels | `Scientific Interpretation & Confidence-Tier Guide (Read First)` and `Interactive Experimental Data Upload & Validation (Phase 38)` | PASS |

### Complete Rendered Tab List (`14` Total = `7` Top-Level + `7` Nested)
1. `Prioritization Queue (285 / 285)`
2. `Evidence Inspector`
   - `Baseline Surface Protein (AbSeq / Surfaceome)`
   - `Baseline Total Lysate (NOT Surface)`
   - `Post-Treatment Surface & Unprocessed`
3. `Quarantined Watchlist (11 / 11)`
4. `Figures & Provenance`
5. `Phase 35 Supplemental Safety & Baseline Context`
   - `GTEx v8 RNA (TPM)`
   - `Human Protein Atlas (nTPM & IHC)`
   - `DepMap 24Q4 Copy Number`
   - `GSE302493 Baseline AbSeq & RNA`
6. `Phase 37 Experimental Validation`
7. `Phase 38 Bulk RNA-seq`

---

## 2. Export & Upload Safeguard Checks

| Check | Input / Call | Observed Output | Status |
| --- | --- | --- | --- |
| **Filtered CSV & Markdown export** | `filter_prioritization_df(..., antigens=["CD22", "MS4A1"], drug_query="Panobinostat")` -> `format_ranking_export_df` + `build_markdown_export` | `csv_rows=2`, `csv_cols=26`, `md_bytes=3259` | PASS |
| **Upload file-type safeguard** | `stage_and_validate_uploads({"evil.py": b"print(1)"}, tmpdir)` | `errors=["Rejected unsupported file extension '.py' for 'evil.py' (CSV/TSV/TXT only; never executes code)."]`, `auto_prov=false` | PASS |

Note: `stage_and_validate_uploads` returns an `errors` list rather than a boolean `valid` key (observed `valid: null` in our wrapper dict print); rejection of `.py` uploads and refusal to auto-select data provenance are both confirmed.

---

## 3. Known Warnings & Visual Verification Caveat

- Streamlit bare-mode `AppTest` emits standard `missing ScriptRunContext!` warnings when running outside `streamlit run`.
- Because no live Chrome browser session was executed in Phase 44, an external evaluator should launch `streamlit run app.py` locally to visually confirm layout, figure readability, and responsive sizing across their own screen resolution.
