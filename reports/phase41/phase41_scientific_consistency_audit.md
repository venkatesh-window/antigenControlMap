# Phase 41 — Cross-Phase Scientific Consistency Audit (Phases 27–40)

## 1. Phase-by-Phase Consistency Matrix

| Phase | Core Output / Claim | Consistency Check | Discrepancy Found? | Scientific Impact |
| --- | --- | --- | --- | --- |
| **Phase 27** | `GSE214319` (`n=2`), `E-MTAB-13204`, `70` PubChem-enriched / `263` total Stage D molecules, Kaggle Stage 1 (`17/17`) | Manifests `36/36` & `10/10` OK; exact `0.0` match vs Phase 39 exploratory rerun | None (historical `README` counts clarified in Phase 34) | None |
| **Phase 28** | `17/17` `PASS_WITH_QC_FLAGS`, `11/17` truncated, `6/17` zero-DOWN early stops, `113` dropped signed tokens | Matches `phase28_qc_summary.json` verbatim; `13/13` manifest OK | None | None |
| **Phase 29** | `296` = `285` queue + `11` watchlist; `HIGH=0`, `MODERATE=2`, `LOW=224`, `INSUFFICIENT_EVIDENCE=70`; `cellgemma_weight=0.0` | Exact arithmetic & uniqueness verified; `19/19` manifest OK; `car_t_efficacy_claimed=False`, `clinical_efficacy_claimed=False` | None | None |
| **Phase 35** | `GTEx v8` (`TPM`), `HPA` (`nTPM`, `GPNMB` `MISSING_NOT_REPORTED`), `DepMap 24Q4 CN` (`CD33`, `CD38`, `GPNMB`) | `clinical_toxicity_proven=[False]`, `combined_with_normal_tissue_expression=[False]`, `phase29_score_impact=['NONE_SEPARATE_PHASE35_TABLE']` | Intentional gap closure: `CD33`/`CD38` remain flagged `MISSING_FROM_LOCAL_SAFETY_PANEL` inside frozen Phase 29 while supplemented read-only in Tab 5 | Disclosed clearly; preserves frozen Phase 29 |
| **Phase 36** | Prospective wet-lab handoff (`KOPN-8`, `NALM6`, `REH`, `SEM`) | `NOT_YET_PERFORMED` across all protocol docs; RNA/surface/CAR-T endpoints strictly separated; `9/9` manifest OK | None | None |
| **Phase 37** | Prospective CSV ingestion, QC, paired/Welch/Wilcoxon/`mixedlm`, 4-label outcomes | `real_experimental_data_ingested = False`, `AWAITING_REAL_EXPERIMENTAL_DATA`, `9/9` manifest OK | None | None |
| **Phase 38** | Raw integer-count PyDESeq2 adapter & safe 8-step upload workflow | `real_bulk_rnaseq_data_ingested = False`, `AWAITING_REAL_BULK_RNASEQ_DATA`, `8/8` manifest OK | None | None |
| **Phase 39** | Read-only `GSE214319` (`dexamethasone`, `n=2`) exploratory validation | `is_prospective_panobinostat_validation = False`, `standard_phase38_min_bio_reps_relaxed = False`, `max_abs_diff_log2fc = 0.0`, `15/15` manifest OK | Minor visual note: volcano plot omits HGNC symbol overlays on Entrez-indexed matrices (mapped in CSV) | Non-blocking; documented |
| **Phase 40** | Hardened 7-tab dashboard, 10-step demo guide, scientific interpretation | `real_experimental_validation_claimed = False`, `qa_mode = HEADLESS_STREAMLIT_APPTEST_ONLY_NOT_VISUAL_BROWSER`, `6/6` manifest OK | Headless `AppTest` != visual browser QA; `README.md` intentionally locked at Phase 30 commit | Non-blocking; documented |

## 2. Automated Overclaim & Stale-Terminology Scan
- **Forbidden-claim scan (`9` phase report directories, `7` patterns):** `1` regex match — strictly a *prohibitive disclaimer* in `reports/phase39/phase39_research_demo_guide.md` (`"Never claim RNA-seq upregulation proves surface-protein restoration or CAR-T killing."`). **`0` actual overclaims.**
- **Stale-prose scan (`P35–P40` Markdown reports):** **`0` occurrences** of `GSE272398 n=3`, `33/54`, or `EBF1 #857`.
- **Evidence duplication check:** `296` unique `hypothesis_id` entries; `0` overlap between queue (`285`) and watchlist (`11`); Phase 38 comparison explicitly sets `pooled_with_other_modalities = False` so bulk RNA-seq and RT-qPCR are never double-counted.

## 3. Documented Known Non-Blocking Discrepancies (Preserved Intentionally)
1. **`README.md` historical scope (`Phases 0–30`):** Left unchanged because `README.md` is SHA-256-locked inside `reports/phase30/phase30_submission_manifest.json` (`63/63 OK`). Phases 32–41 additions are documented in `reports/phase40/phase40_reproducibility_audit.md` and `reports/phase41/`.
2. **Baseline-positive cell-line terminology:** `KOPN-8`, `NALM6`, `REH`, and `SEM` are baseline `CD19`-positive; true *restoration* (vs *upregulation*) requires engineered antigen-low clones or authenticated relapsed patient blasts.
3. **`Phase 29` `CD33` / `CD38` safety flag:** Frozen Phase 29 keeps `MISSING_FROM_LOCAL_SAFETY_PANEL` reflecting its Phase 14 input snapshot; Phase 35 fills that gap read-only without mutating historical Phase 29 rankings.
