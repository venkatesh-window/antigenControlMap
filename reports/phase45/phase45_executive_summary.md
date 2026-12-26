# Phase 45 — Executive Summary: Independent Scientific Challenge & Reproducibility Audit

**Project:** *CellGemma-Powered Antigen Control Map* (`antigenControlMap`)  
**Branch:** `main`  
**Base Commit:** `baffa257f6f74e2d38f0663c7d495f76ce4dc240` (`baffa25`)  
**Audit Stance:** Adversarial, evidence-first challenge designed to expose scientific weaknesses, hidden correlations, and scoring limitations—not to strengthen the project's appearance.  
**Modification Policy:** Zero edits to Phase 29 scores, source code, historical datasets, or prior reports. Zero new models. Zero GitHub Release published.

---

## 1. Headline Verdict

- **Software & provenance reproducibility:** **`PASS`** — Independent replay of `src/pipeline/phase29/scoring.py` matches all `296` rows (`285` queue + `11` watchlist) identically; `17/17` hash-bearing manifests (`P27`–`P44`) verify **`285/285 OK`** (`0` bad, `0` missing); regression suite **`185 passed, 1 warning in 187.50s (0:03:07)`**.
- **Biological evidence strength:** **`WEAK` (hypothesis-generating only)** — Only **`2`** quantitative drug-perturbation publications exist (`GSE78234`, `GSE214319`), **`1`** responsive B-ALL cell line (`KOPN-8`) drives both `MODERATE` candidates, and **`0`** primary patient drug cohorts, **`0`** post-treatment surface-protein assays, and **`0`** CAR-T co-culture assays exist.
- **`CellGemma` predictive contribution:** **`0%`** (`cellgemma_weight = 0.0` across `296/296` rows; `0/13` B-ALL decoders; `CD22` `#3311`, `CD33` `#9321`, `MS4A1` `#9807` outside `top_k=1000`).
- **Independent Go / No-Go:**
  - **`Panobinostat -> MS4A1` (`#2`, `MODERATE`, `0.355`):** **Qualified `GO`** for a low-cost *in vitro* `G1`–`G4` screen starting in `KOPN-8` (`+2.796` RMA `log2`, `99.8%` `|delta|` percentile, `4/4` probesets pass genome-wide paired `q <= 0.0173` and Welch `q <= 0.0240`).
  - **`Panobinostat -> CD22` (`#1`, `MODERATE`, `0.355`):** **Contested / secondary co-measured target only** — fails panel Welch BH (`0.1760`) and genome-wide Welch on `3/4` probesets, sits at `91.3%` `|delta|` percentile inside a `17.8%`-DE pan-HDAC storm, and is ranked `#1` ahead of `MS4A1` only by alphabetical tie-breaking.
  - **`Dexamethasone -> CD33` (`#3`, `LOW`, `0.120`):** **`NO-GO`** for restoration prioritization — `n=2 vs 2` low-count RNA-seq (`REH-GCR veh = 16.2` reads), fails VST paired BH in all `3` lines, emerges inside a **`61.9%`-DE apoptosis/lineage-collapse storm** (`BCL2L11`, `PAX5`/`EBF1`/`IKZF1` down), directly accompanies `CD19` (`-2.425`) and `CD22` (`-2.494`) collapse, and carries unpenalized normal myeloid `CD33` expression (Phase 35).

---

## 2. Key New Weaknesses Uncovered in Phase 45

1. **Genome-wide DE background storms:** `GSE78234` `KOPN-8` shifts **`17.8%`** (`9,717/54,675`) of probesets (`paired q < 0.05`); `GSE214319` `REH-GCR` shifts **`61.9%`** (`13,648/22,035`, `34.4%` with `|LFC| >= 1`) and `NALM6` shifts **`38.7%`** (`7,517/19,401`) — threatening compositional normalization and specificity of modest/low-count hits (`CD22`, `CD33`, `NALM6 MS4A1`).
2. **Non-canonical `KOPN-8` shift:** In `GSE78234`, `PAX5` (`-0.344`), `MYC` (`-0.265`), and `MKI67` (`-0.406`) decrease while `CD19` (`+0.033`) and `EBF1` (`-0.027`) remain flat — arguing against a canonical `PAX5`-driven B-lineage restoration mechanism (and `CDKN1A`/`PMAIP1`/`DDIT3` do not surge in `KOPN-8`, though viability assays remain missing).
3. **Fail-open missing-data penalty (`scoring.py:107`):** `CD33` (`MISSING_FROM_LOCAL_SAFETY_PANEL`) receives `safety_penalty = 0.0`, and `Dexamethasone` (`NOT_IN_PHASE14_RISK_TABLE`) receives `collateral_penalty = 0.0`.
4. **Primary-target ChEMBL inflation (`scoring.py:100-105`):** Max `+0.12` (`33.8%` of `0.355`) rewards primary-target potency (`HDAC3`/`GR`) identically across all `5` antigen rows even when `mechanisms_of_action = NOT_LISTED_IN_CHEMBL` (`208/272` = `76.5%` of ChEMBL rows, including `Panobinostat`).
5. **Hardcoded indirect routing (`hypotheses.py:194`):** `182/266` (`68.4%`) indirect rows default to `CD19` (`165` target non-Core-5 genes such as `STAT1 = 69`, `HLA-DRB1 = 49`, `MYB = 26`, `IKZF1 = 12`), and `2` ChEMBL IDs (`CHEMBL3752910`, `CHEMBL5653589`) duplicate across `3` extra indirect rows.
6. **Zeroed-row display mismatch (`12/296`) & `LOW` inversion (`1` case):** `7` `INSUFFICIENT_DATA` queue rows + `5` watchlist rows force `score = 0.0` while retaining non-zero `chembl_bioactivity_component`; Rank `#4` (`DEXAMETHASONE::MS4A1`, `0.120`, `baseMean = 21.1` reads, `veh = 3.26`) precedes Ranks `#5–#8` (`0.140`) due to `role_ord` sorting.

---

## 3. Verification Summary

| Check | Verified Result |
| --- | --- |
| Independent Phase 29 replay (`296` rows) | Exact match on IDs, order, tiers, and scores (`atol = 1e-9`) |
| `validate_phase29_scientific_invariants()` | `{'all_invariants_passed': True, 'errors': []}` |
| Historical SHA-256 manifests (`P27`–`P44`) | `17/17` manifests, **`285/285 OK`** (`0` bad, `0` missing) |
| Full pytest regression suite | **`185 passed, 1 warning in 187.50s (0:03:07)`** *(benign pre-existing SciPy `RuntimeWarning` in `tests/test_phase6_validation.py::test_phase6_decimal_corruption_abseq_and_divergent_tradeoffs`)* |
| `reports/phase45/` deliverables | `7` markdown reports + `phase45_manifest.json` |

---

## 4. Package Contents (`reports/phase45/`)

1. `phase45_executive_summary.md` — Headline challenge outcome and verified checks.
2. `phase45_candidate_challenge.md` — Per-candidate deep critique (`CD22`, `MS4A1`, `CD33` + `Dexamethasone -> MS4A1` note).
3. `phase45_scoring_methodology_audit.md` — Code-level audit of `scoring.py` & `hypotheses.py` (`8` concrete flaws + exact replay).
4. `phase45_dataset_independence_audit.md` — De-duplicated study, cell-line, publication, and ChEMBL independence audit.
5. `phase45_alternative_explanations.md` — Stress, apoptosis, lineage-collapse, remodeling, and normalization confounders.
6. `phase45_experimental_evidence_gaps.md` — Six mandatory Phase 36–38 experimental domains vs current evidence.
7. `phase45_independent_verdict.md` — Final Go/No-Go verdict and future v2 recalibration recommendations.
8. `phase45_manifest.json` — SHA-256 hashes, byte sizes, replay checks, and verification metrics.
