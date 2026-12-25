# Phase 37 — Executive Summary: Prospective Experimental Data-Ingestion & Analysis Pipeline

**Project:** *CellGemma-Powered Antigen Control Map* (`antigenControlMap`)  
**Base Commit:** `18504a12632654a1f3164cf27187bdd6ac7e443a` (`main`)  
**Real Wet-Lab Data Status:** **`AWAITING_REAL_EXPERIMENTAL_DATA`** (`0` real wet-lab packages ingested; `0` experimental validation claims)  
**Synthetic Testing Status:** Verified solely with isolated **`SYNTHETIC_TEST_FIXTURE`** packages under `tests/phase37/fixtures/`.

---

## 1. Objective & Scope

Phase 37 implements an isolated, CPU-only, immutable-input software pipeline under `src/pipeline/phase37/` ready to receive future wet-lab return packages testing the two frozen Phase 29 `MODERATE` hypotheses:

1. `Panobinostat -> CD22` (`0.355`, `MODERATE`, `KOPN-8` only in `GSE78234`, paired BH `0.0300`, Welch BH `0.1760`)
2. `Panobinostat -> MS4A1` (`0.355`, `MODERATE`, `KOPN-8` only in `GSE78234`, paired BH `0.0073`, Welch BH `0.0247`)

**Strict non-fabrication boundary:** Phase 37 does **not** execute wet-lab experiments, does **not** produce biological discoveries before genuine wet-lab data arrive, does **not** modify Phase 29 scores (`296` total = `285` queue + `11` watchlist; `HIGH=0`, `MODERATE=2`, `LOW=224`, `INSUFFICIENT_EVIDENCE=70`; `cellgemma_weight=0.0`), and blocks synthetic test fixtures from appearing in the real-data dashboard tab.

---

## 2. Architecture (`src/pipeline/phase37/`)

| Module | Responsibility |
| --- | --- |
| `schemas.py` | Single source of truth for the 5 Phase 36/37 CSV schemas, numeric/bool/int types, units, PKs, cell-line/condition canonicalizers, and pre-registered thresholds |
| `ingestion.py` | Immutable read-only CSV loading, SHA-256 verification (`sha256sums.txt` / dict), column/type/range checks, PK duplicate detection, FK cross-checks against `sample_tracking_log.csv`, missing-group checks, and `condition_role`/`is_ko_neg_target` backfilling |
| `qc.py` | Independent Tier C -> A -> B -> D QC engines with complete `excluded_audit` table (viability `< 70%` propagated across tiers; undetermined `Cq` preserved; tech-rep `SD > 0.3` flagged; missing `MESF` calibration != `0`; `< 10,000` live flow events & failed controls excluded) |
| `statistics.py` | Pre-registered per-line statistics: paired `t`-test when genuinely paired (`n >= 3`) + Welch `t` + exact Wilcoxon sensitivity checks, Hedges' `g_z`, 95% CIs, BH-FDR (`fdr_bh`), Holm-Bonferroni (`holm`) co-primary correction, and `statsmodels` `mixedlm` for Tier D CAR-T with convergence logging |
| `outcomes.py` | Four-tier endpoint evaluation (`Tier A` RNA, `Tier B` surface protein, `Tier C` cell health, `Tier D` CAR-T) + collateral-loss check + 4-label outcome taxonomy (`SUCCESS`, `PARTIAL_SUCCESS`, `FAILURE`, `INSUFFICIENT_DATA`) |
| `reporting.py` | Emits JSON, CSV tables, QC summary, exclusion audit, Markdown reports, 4 Agg Matplotlib PNG figures (with mandatory `SYNTHETIC TEST FIXTURE` watermark when non-real), and SHA-256 run manifest |
| `runner.py` | `run_phase37_pipeline()` CLI/API entrypoint (with safety guard refusing synthetic writes into non-test `experimental/` dirs) + `load_phase37_dashboard_state()` fail-closed dashboard loader |

---

## 3. Deliverables in `reports/phase37/`

1. `phase37_executive_summary.md` — this summary
2. `phase37_data_dictionary.md` — complete schema dictionary for all 5 input CSVs
3. `phase37_ingestion_validation_report.md` — validation rules and rejection tests
4. `phase37_qc_report.md` — independent Tier A–D QC gates and exclusion audit design
5. `phase37_statistical_analysis_report.md` — pre-registered test selection and multiplicity rules
6. `phase37_outcome_classification_report.md` — 4-tier evaluation and 4-label taxonomy rules
7. `phase37_dashboard_validation.md` — verification of the new `Phase 37 Experimental Validation` tab
8. `phase37_reproducibility_report.md` — immutability, synthetic isolation, and limitations
9. `phase37_validation_report.md` — exact test outputs and Phase 29 regression checks
10. `phase37_manifest.json` — SHA-256 and byte-size inventory of Phase 37 deliverables
