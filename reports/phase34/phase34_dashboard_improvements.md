# Phase 34 — Phase 29 Dashboard Refinements

**Files Modified:**
- [phase29_views.py](file:///c:/Users/gsven/antigenControlMap/src/visualization/phase29_views.py)
- [phase29_drug_prioritization_page.py](file:///c:/Users/gsven/antigenControlMap/dashboard/pages/phase29_drug_prioritization_page.py)

**Unchanged:** `app.py` navigation, `dashboard/components.py`, all existing Phases 0–15 pages, and all Phase 29 scores/tiers (`cellgemma_weight = 0.0`).

---

## 1. Summary of Defects Fixed

| Area | Phase 33 Finding | Phase 34 Resolution |
| --- | --- | --- |
| **A. Ranking table & exports** | `DISPLAY_RANKING_COLUMNS` omitted 6 audit columns. | Added `hypothesis_id`, `hypothesis_direction_role`, `welch_fdr_kopn8`, `same_dataset_cd19_or_cd22_down`, `per_line_rna_summary`, and `n_independent_rna_up_datasets` (now **`26` total columns**, all original `20` preserved verbatim). Added a **Compact Core View (`13` cols) / Full Audit View (`26` cols)** radio toggle for horizontal readability while always exporting all `26` columns in CSV and expanded audit columns in Markdown. |
| **B. Watchlist filtering** | `filter_watchlist_df()` ignored `risk_statuses` and `same_dataset_down_only`. | Added `risk_statuses` and `same_dataset_down_only` parameters to `filter_watchlist_df()`, populated `all_risks` from `concat([prioritization, watchlist])` (exposing `UNACCEPTABLE_COLLATERAL_LOSS`), and verified `0` watchlist entries enter the queue (`Malt1-Mi2` remains quarantined). |
| **C. CellGemma placeholder rows** | Inspector displayed a 1-row `NOT_EMITTED_0_OF_17` placeholder table for `CD19`/`CD33`/`CD276`. | Filtered `emission_direction == "NOT_EMITTED_0_OF_17"` out of `cellgemma_antigen_emissions` / `cellgemma_intermediate_emissions`, returned explicit `cellgemma_emission_status` and `cellgemma_antigen_rank_tok_source` (`#1767`, `#9321`, `#12687`), and rendered a crisp status banner noting `0/17` emissions, outside `top_k=1000`, `cellgemma_weight = 0.0`, and **not** biological evidence or negative experimental results. |
| **D. Evidence Inspector clarity** | Reinforce paired vs Welch FDR & missing-value interpretation. | Updated RNA caption to explicitly note paired BH `adjusted_p_value` vs unpaired `welch_fdr_kopn8` and confirm missing/filtered values are never interpreted as negative experimental results. RNA, baseline surface protein, total lysate protein, and post-treatment surface protein remain strictly separated. |

## 2. Verification

Covered by [test_phase34_refinements.py](file:///c:/Users/gsven/antigenControlMap/tests/phase34/test_phase34_refinements.py) and existing [test_phase32_dashboard.py](file:///c:/Users/gsven/antigenControlMap/tests/phase32/test_phase32_dashboard.py) (incl. `AppTest` smoke rendering).
