# Phase 41 — Final Dashboard Research Communication Audit

Audited `dashboard/pages/phase29_drug_prioritization_page.py` (`7` top-level tabs + `7` nested sub-tabs = `14` total; no redesign or new unrelated modules introduced).

| Required Communication Element | Where Surfaced in Dashboard | Verification Status |
| --- | --- | :---: |
| **Antigen selection** | `CAR-T Target Antigen` multiselect (`CD19`, `CD22`, `MS4A1`, `CD33`, `CD276`) | **PASS** |
| **Drug prioritization** | KPI strip (`296/268/0/2/224/70`), Tab 1 (`Prioritization Queue`, Compact Core & Full Audit 26-col views), CSV/MD exports | **PASS** |
| **Evidence provenance** | Tab 4 (`Figures & Provenance`), verbatim repo-relative source paths, Phase 37/38 SHA-256 & provenance class badges | **PASS** |
| **Confidence tiers** | KPI strip + `Scientific Interpretation & Confidence-Tier Guide (Read First)` expander explaining `HIGH = 0`, `MODERATE = 2`, `LOW = 224`, `INSUFFICIENT_EVIDENCE = 70` | **PASS** |
| **CellGemma QC** | Tab 2 Section 4 (`0/13` B-ALL decoders, `cellgemma_weight = 0.0`, `17 PASS_WITH_QC_FLAGS`, `11/17` truncated, `6/17` early stops, `113` dropped tokens) | **PASS** |
| **RNA vs protein distinctions** | Tab 2 strictly separated RNA table + 3 protein sub-tabs (`Baseline Surface`, `Baseline Total Lysate`, `Post-Treatment Surface`); Tab 7 `Surface Protein From RNA = NEVER` | **PASS** |
| **Safety & collateral risks** | Tab 3 (`Quarantined Watchlist`, `11/11` rows), `CD19/CD22 down flag only` filter, Tab 5 (`GTEx v8`, `HPA`, `DepMap CN`, `GSE302493`, `MISSING_NOT_REPORTED`) | **PASS** |
| **Experimental validation requirements** | Tab 6 (`AWAITING_REAL_EXPERIMENTAL_DATA`, 5 immutable schemas, 4-tier gate table, safe upload workflow requiring explicit provenance + confirmation) | **PASS** |

*Testing caveat (preserved honestly):* Verified via headless `streamlit.testing.v1.AppTest` (`0` exceptions). Live Chrome visual screenshot capture remains pending local remote-debugging enablement.
