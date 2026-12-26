# Phase 41 — Core Candidate & Watchlist Reproduction Report

Reproduced directly from frozen authoritative CSVs under `reports/phase29/` (zero modifications).

## 1. Cohort-Level Counts

| Metric | Expected | Reproduced | Status |
| --- | ---: | ---: | :---: |
| Total hypotheses (`phase29_drug_target_antigen_hypotheses.csv`) | `296` | **`296`** (`296` unique IDs) | **PASS** |
| Prioritization queue (`phase29_candidate_prioritization.csv`) | `285` | **`285`** | **PASS** |
| Quarantined watchlist (`phase29_adverse_and_unresolved_watchlist.csv`) | `11` | **`11`** | **PASS** |
| Queue / watchlist `hypothesis_id` overlap | `0` | **`0`** | **PASS** |
| `HIGH` / `MODERATE` / `LOW` / `INSUFFICIENT_EVIDENCE` | `0 / 2 / 224 / 70` | **`0 / 2 / 224 / 70`** | **PASS** |
| Max `cellgemma_weight` | `0.0` | **`0.0`** | **PASS** |
| `post_treatment_surface_protein_status` | `NOT_EXPERIMENTALLY_MEASURED` | **`NOT_EXPERIMENTALLY_MEASURED`** | **PASS** |
| `car_t_efficacy_claimed` / `clinical_efficacy_claimed` | `False` / `False` | **`False` / `False`** | **PASS** |

## 2. Exact Scoring-Component Arithmetic for Leading Candidates

Formula: `score = rna_component + chembl_bioactivity_component + cellgemma_component - safety_penalty - collateral_penalty - same_dataset_cd19_cd22_down_penalty - dispersion_small_n_penalty - unresolved_id_penalty`.

| Hypothesis ID | `rna` | `chembl` | `cellgemma` | `safety` | `collateral` | `same_ds_down` | `disp_small_n` | `unres_id` | Final Score | Tier | `welch_fdr_kopn8` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| `DIRECT::PANOBINOSTAT::CD22` | `+0.25` | `+0.12` | `0.0` | `0.0` | `-0.015` | `0.0` | `0.0` | `0.0` | **`0.355`** | `MODERATE` | `0.1760` |
| `DIRECT::PANOBINOSTAT::MS4A1` | `+0.25` | `+0.12` | `0.0` | `0.0` | `-0.015` | `0.0` | `0.0` | `0.0` | **`0.355`** | `MODERATE` | `0.0247` |
| `DIRECT::DEXAMETHASONE::CD33` | `+0.14` | `+0.12` | `0.0` | `0.0` | `0.0` | `-0.08` | `-0.06` | `0.0` | **`0.120`** | `LOW` | `NaN` |

## 3. Quarantined Watchlist Verification (`11/11` Rows Outside Ranking Queue)

- **`Malt1-Mi2` (`5` rows, ranks `1–5`):** `UNACCEPTABLE_COLLATERAL_LOSS` (`CD19`, `CD33`, `CD276`, `CD22`, `MS4A1`), score `0.0`.
- **`Dexamethasone -> CD19` (rank `6`) & `CD22` (rank `11`):** `MIXED_LINE_DISCORDANT_RNA` / `ADVERSE_SIGNAL_RNA_DOWN`, `NOT_IN_PHASE14_RISK_TABLE`, score `0.0`.
- **`Vorinostat -> CD276` (rank `7`), `Decitabine -> CD276` (rank `8`), `5-Azacytidine -> CD276` (rank `9`):** `CHECKPOINT_UP_CAUTION_RNA_ONLY`, score `0.0`.
- **`Panobinostat -> CD33` (rank `10`):** `ADVERSE_SIGNAL_RNA_DOWN`, `NOMINAL_DOWNREGULATION_WATCH`, score `0.0`.
