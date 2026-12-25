# Phase 36 — Supplemental Dashboard Validation Report

**Modified Files (Read-Only Extension; Zero Phase 29 Scoring Changes):**
- [phase29_views.py](file:///c:/Users/gsven/antigenControlMap/src/visualization/phase29_views.py) (`+87` lines: `PHASE35_SUPPLEMENTAL_GENES`, `PHASE35_SUPPLEMENTAL_LABELS`, `PHASE35_SUPPLEMENTAL_FILES`, `Phase35SupplementalBundle`, `load_phase35_supplemental_bundle()`, `filter_supplemental_by_genes()`)
- [phase29_drug_prioritization_page.py](file:///c:/Users/gsven/antigenControlMap/dashboard/pages/phase29_drug_prioritization_page.py) (`+233/-1` lines: fifth tab **`Phase 35 Supplemental Safety & Baseline Context`** and `_render_phase35_supplemental_tab()`)
- Existing 4 tabs (`Prioritization Queue`, `Evidence Inspector`, `Quarantined Watchlist`, `Figures & Provenance`) and `app.py` navigation remain untouched.

---

## 1. Architecture & Strict Modality Separation

| Sub-Tab | Source File(s) (Repository-Relative) | Modality / Unit | Source / Version Displayed | Labels / Missing Indicators |
| --- | --- | --- | --- | --- |
| **`GTEx v8 RNA (TPM)`** | `reports/phase35/phase35_safety_summary.csv` (GTEx cols only) + `phase35_gtex_v8_tissue_expression.csv` (`162` rows) | Bulk normal-tissue median RNA (`TPM`) | `GTEx Portal API v2`, `gtex_v8 / GENCODE v26 / GRCh38.p12` (`54` tissues: `51` non-lymphoid + `3` lymphoid/blood) | `BASELINE ONLY`, `NOT CLINICALLY VALIDATED`, non-MEASURED count check |
| **`Human Protein Atlas (nTPM & IHC)`** | `reports/phase35/phase35_safety_summary.csv` (HPA cols only) + `phase35_hpa_safety_evidence.csv` (`10` rows) | Sorted tissue/blood RNA (`nTPM`) + IHC reliability & subcellular location | Live HPA JSON API fetched `2026-12-25` (version tag not embedded in per-gene JSON) | `BASELINE ONLY`, `NOT CLINICALLY VALIDATED`, explicit `MISSING_NOT_REPORTED` warning for `GPNMB` (empty dict != zero!) |
| **`DepMap 24Q4 Copy Number`** | `reports/phase35/phase35_depmap_cn_safety_context.csv` (`3` rows) | Baseline somatic cell-line absolute copy number (`CN`) & damaging mutations | `DEPMAP_24Q4_PUBLIC` (`1,607` pan-cancer / `220` lymphoid / `33` B-ALL lines) | `BASELINE ONLY`, `NOT POST-TREATMENT`, `combined_with_normal_tissue_expression = False` |
| **`GSE302493 Baseline AbSeq & RNA`** | `reports/phase34/gse302493_baseline_abseq_rna_concordance.csv` (`14` rows) + `gse302493_baseline_summary.json` | Two **separate** tables: (a) Surface AbSeq (`CLR`, `51`-tag denominator) and (b) WTA mRNA (`log1p CP10k`) + Spearman `rho` | `GSE302493`, `PDLTC-CR`, `n=1` donor across `M72`/`M73` (`42,999` cells) | `BASELINE ONLY`, `NOT POST-TREATMENT`, `NOT CLINICALLY VALIDATED`, `is_post_treatment_restoration_assay = False`, absent `pAbO` genes (`MS4A1, CD276, CD79A, CD72, GPNMB`) |

**Phase 29 isolation guarantee:** `load_phase35_supplemental_bundle()` does **not** touch `Phase29Bundle`, `compute_phase29_summary()`, `prioritization`, `watchlist`, or any ranking/export output. Top-level KPI metrics (`296`, `268`, `0`, `2`, `224`, `70`) remain identical before and after interacting with the `p36_supp_genes` multiselect filter.

---

## 2. Verification Results

| Check | Method | Result |
| --- | --- | --- |
| Syntax compilation | `python -m py_compile` on loader, page, and Phase 36 tests | **PASS** (exit `0`) |
| Supplemental bundle loading & invariants | `test_load_phase35_supplemental_bundle_and_gene_filter` | **PASS** (`3` summary, `162` GTEx, `10` HPA, `3` CN, `14` GSE302493 rows; `combined_with_normal_tissue_expression=False`, `clinical_toxicity_proven=False`) |
| Graceful missing-file handling | `test_phase35_supplemental_missing_files_graceful` (empty `tmp_path`) | **PASS** (`is_any_ready=False`, `6` missing files reported cleanly, `0` exceptions) |
| Interactive rendering & labels | Headless `streamlit.testing.v1.AppTest` (`test_streamlit_apptest_renders_phase35_supplemental_tab_and_labels`) | **PASS** (`0` exceptions; all `5` top-level tabs + `4` supplemental sub-tabs rendered; `BASELINE ONLY`, `NOT POST-TREATMENT`, `NOT CLINICALLY VALIDATED`, `MISSING_NOT_REPORTED`, `gtex_v8 / GENCODE v26 / GRCh38.p12`, `combined_with_normal_tissue_expression = False`, `is_post_treatment_restoration_assay = False`, `NOT_EXPERIMENTALLY_MEASURED`, `MS4A1`, `GPNMB` verified; filtering `p36_supp_genes=["CD33"]` preserved KPIs `296/268/224/70`) |
| Zero hardcoded Windows paths | Regex check `[A-Za-z]:\\Users\\` across modified source & test files | **PASS** (`0` matches) |
| Existing Phase 32 dashboard regression suite | `pytest tests/phase32/` | Verified in `phase36_validation_report.md` |

---

## 3. Browser / Screenshot Limitation Note

Live Chrome DevTools screenshots were not captured in this environment because Chrome remote debugging (`DevToolsActivePort`) was unavailable (consistent with Phases 32, 34, and 35). Interactive UI state, widget callbacks, labels, tables, and exception checks were verified programmatically with `streamlit.testing.v1.AppTest`. A manual visual spot-check in a local browser (`streamlit run app.py`) is recommended prior to external presentations.
