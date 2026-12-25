# Phase 33 — Phase 32 Dashboard Validation Audit

**Files Inspected:** [app.py](file:///c:/Users/gsven/antigenControlMap/app.py), [components.py](file:///c:/Users/gsven/antigenControlMap/dashboard/components.py), [phase29_views.py](file:///c:/Users/gsven/antigenControlMap/src/visualization/phase29_views.py), [phase29_drug_prioritization_page.py](file:///c:/Users/gsven/antigenControlMap/dashboard/pages/phase29_drug_prioritization_page.py), [test_phase32_dashboard.py](file:///c:/Users/gsven/antigenControlMap/tests/phase32/test_phase32_dashboard.py)

---

## 1. Functional & Equivalence Validation Matrix

| Capability | Classification | Independent Verification Evidence |
| --- | :---: | --- |
| Antigen filter (`CD19`, `CD22`, `MS4A1`, `CD33`, `CD276`) | **PASS** | Union of all 5 single-antigen filters equals **`285`** exact rows (`0` dropped, `0` duplicated). Empty selection returns empty DataFrame cleanly. |
| Drug-name & ChEMBL ID search | **PASS** | Substring case-insensitive match verified (`Panobinostat` -> `4` queue + `1` watchlist; `CHEMBL384467` -> `Dexamethasone`); non-match triggers `st.info` empty state. |
| Confidence-tier & evidence-type filters | **PASS** | `MODERATE` -> `2` queue + `0` watchlist; `HIGH` -> `0` rows (empty-state message); `DIRECT` (`19`) + `INDIRECT` (`266`) = `285`. |
| Risk-status filter | **PASS WITH LIMITATIONS** | Queue filters accurately by `collateral_risk_class` (`NOT_IN_PHASE14_RISK_TABLE` = `3`) and `same_dataset_cd19_or_cd22_down`. Limitation: `filter_watchlist_df()` does **not** apply `risk_statuses` or `same_dataset_down_only` (the Watchlist tab retains all matching antigen/drug/tier/evidence rows). |
| Queue / Watchlist separation | **PASS** | Strictly disjoint (`0` shared `hypothesis_id`s); `Malt1-Mi2` excluded from queue; red warning banner displayed on Watchlist tab. |
| Evidence Inspector (RNA / protein / ChEMBL) | **PASS** | Verified for `Panobinostat -> CD22` (`4` RNA rows, `welch_fdr_kopn8 = 0.176`, `9` baseline surface, `3` total lysate, `2` post-tx/unprocessed, `1` ChEMBL, `1` safety, `3` CG rows, `3` P28 QC rows), `Dexamethasone -> CD33` (`6` RNA rows, `MISSING_FROM_LOCAL_SAFETY_PANEL`), and `Malt1-Mi2 -> CD22` (`on_wl = True`, `UNRESOLVED_CHEMBL_ID`, `1` RNA row, `1` unresolved ChEMBL row). Zero fabricated RNA for indirect hypotheses. |
| CellGemma technical evidence display | **PASS WITH LIMITATIONS** | Enforces `cellgemma_weight = 0.0`, `b_all_decoder_matched = False (0/13)`, and Phase 28 QC summary metrics (`17`, `11/17`, `6/17`, `113`). **Minor UI subtlety (`WARNING`):** `CD19`, `CD33`, and `CD276` each have `1` placeholder row in `phase29_cellgemma_technical_emissions.csv` (`emission_direction = NOT_EMITTED_0_OF_17`, `phase28_qc_tier = NOT_EMITTED_IN_ANY_TARGET`), so the Inspector renders that 1-row placeholder table rather than hitting the `else` text `"emitted 0/17 times"`. |
| CSV export equivalence | **PASS WITH LIMITATIONS** | Full export matches authoritative `phase29_candidate_prioritization.csv` row-for-row: **`285`** rows, **`0`** duplicates, exact `priority_rank`, `compound_name`, `target_antigen`, `confidence_tier`, `conservative_score_0_to_0_70`, `cellgemma_weight = 0.0`, `post_treatment_surface_protein_status = NOT_EXPERIMENTALLY_MEASURED`. **Minor omission (`WARNING`):** exported `20` columns omit `hypothesis_id`, `hypothesis_direction_role`, `welch_fdr_kopn8`, `same_dataset_cd19_or_cd22_down`, `per_line_rna_summary`, and `n_independent_rna_up_datasets`. |
| Markdown export equivalence | **PASS** | `287` Markdown table lines (`header + separator + 285` rows); includes UTC timestamp, exact source paths, active filters, invariant summary, and full scientific limitation disclaimers. |
| Missing-file handling | **PASS** | Tested with empty temporary directory: `is_ready = False`, `n_miss_req = 3`, `n_miss_opt = 7`, clean `st.error` gate with zero exceptions or fabricated fallbacks. |
| Live Chrome screenshot verification | **WARNING (not completed)** | `chrome_devtools` could not connect during Phase 32 (`DevToolsActivePort` ENOENT — remote debugging disabled locally). Headless `streamlit.testing.v1.AppTest` verified full `app.py` and interactive Phase 29 page flows with `0` exceptions. |

---

## 2. Scientific Label Check

- Zero occurrences of `"proven antigen restoration"`, `"clinical efficacy confirmed"`, or `"CAR-T efficacy proven"` in Phase 32 UI or Markdown exports.
- Every candidate displays `NOT_EXPERIMENTALLY_MEASURED` and `cellgemma_weight = 0.0`.
- Total whole-cell lysate (`CCLE_PROTEOMICS_2020`) is explicitly labeled `NOT Surface`.
- Existing Pages 0–15 remain untouched in `app.py`; sidebar status accurately reflects Phases 0–30 and Phase 29 Explorer.
