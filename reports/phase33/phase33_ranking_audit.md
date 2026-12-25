# Phase 33 — Phase 29 Ranking & Scoring Logic Audit

**Source Code Audited:** [scoring.py](file:///c:/Users/gsven/antigenControlMap/src/pipeline/phase29/scoring.py)  
**Tables Audited:** `phase29_drug_target_antigen_hypotheses.csv` (`296`), `phase29_candidate_prioritization.csv` (`285`), `phase29_adverse_and_unresolved_watchlist.csv` (`11`)  
**Rule Enforced:** Read-only replay; zero scores, tiers, or rankings modified.

---

## 1. Exact Independent Replay Results

| Check | Classification | Result |
| --- | :---: | --- |
| Total hypotheses / queue / watchlist | **PASS** | `296` total = `285` queue + `11` watchlist (`0` duplicate `hypothesis_id`s; `0` queue/watchlist overlap). |
| Tier counts (combined) | **PASS** | `HIGH = 0`, `MODERATE = 2`, `LOW = 224` (`215` queue + `9` watchlist), `INSUFFICIENT_EVIDENCE = 70` (`68` queue + `2` watchlist). |
| Replay ID order (`queue` & `watchlist`) | **PASS** | Exact match (`True` / `True`) vs authoritative CSVs. |
| Replay scores (`conservative_score_0_to_0_70`) | **PASS** | Exact match (`True` / `True`); all scores in `[0.0, 0.70]`. |
| Replay tiers (`confidence_tier`) | **PASS** | Exact match (`True` / `True`). |
| Queue rank contiguity | **PASS** | `1..285` exact contiguous integers. |
| `cellgemma_weight` & `cellgemma_component` | **PASS** | `0.0` across `296 / 296` rows. |
| Efficacy claim flags | **PASS** | `car_t_efficacy_claimed = False`, `clinical_efficacy_claimed = False` across `296 / 296` rows. |
| Fail-closed invariant checker (`validate_phase29_scientific_invariants()`) | **PASS** | `{'all_invariants_passed': True, 'errors': []}`. |

---

## 2. Candidate-by-Candidate Deep Audit

| Hypothesis | Tier / Score | Arithmetic Breakdown (`scoring.py`) | Classification | Audit Finding |
| --- | :---: | --- | :---: | --- |
| **`Panobinostat -> CD22`** (`rank #1`) | `MODERATE` / **`0.355`** | `0.25 (rna, n>=3) + 0.12 (pChEMBL>=8.0) - 0.015 (0.15*0.10 coll) = 0.355` | **WARNING** | Meets `scoring.py:72` rule via `KOPN-8` paired BH `0.0300`, **but fails unpaired Welch BH (`0.1760`)**, has `0` replication in `REH`/`SEM`, and `0` ChEMBL MoA rows. Alphabetical tie-break puts this statistically *weaker* hit at `#1` ahead of `MS4A1` (`#2`). |
| **`Panobinostat -> MS4A1`** (`rank #2`) | `MODERATE` / **`0.355`** | `0.25 + 0.12 - 0.015 = 0.355` | **PASS WITH LIMITATIONS** | Stronger RNA signal (`KOPN-8 +2.7958`, paired **`0.0073`**, Welch **`0.0247`**); still single-line `KOPN-8` only, `0` ChEMBL MoA rows, `SEM CD33` RNA down (`-0.6273`, paired `0.0127`), and post-treatment surface protein unmeasured. |
| **`Dexamethasone -> CD33`** (`rank #3`) | `LOW` / **`0.12`** | `0.14 (n=2 RNA_UP) + 0.12 (pChEMBL 10.0) - 0.06 (small-n disp) - 0.08 (same-DS CD19/CD22 down) = 0.12` | **PASS** | Properly downgraded from `MODERATE` to `LOW`: two sublines inside one `n=2 vs 2` dataset (`GSE214319`), orthogonal VST `NALM6 padj = 0.0916`, same-dataset `CD19`/`CD22` downregulation penalty applied, `NOT_IN_PHASE14_RISK_TABLE`, `MISSING_FROM_LOCAL_SAFETY_PANEL`. |
| **`Dexamethasone -> MS4A1`** (`rank #4`) | `LOW` / **`0.12`** | `0.14 + 0.12 - 0.06 - 0.08 = 0.12` | **WARNING** | Note low `NALM6` `baseMean = 21.14` (`+3.6482`, `n=2 vs 2`), non-sig/insufficient in `REH-GCR`/`REH-WT`, and ranks ahead of `#5–#8` (`0.14`) due to `role_ord` sorting (`RESTORATION_HYPOTHESIS_RNA_ONLY` before `EXPLORATORY_MECHANISTIC_ONLY`). |
| **`Malt1-Mi2` (`5` rows, watchlist)** | `LOW`/`INSUFF` / **`0.0`** | Forced `0.0` (`unresolved_id_penalty = 0.12`, `not resolved`, `coll_score = 1.0`) | **PASS** | Correctly excluded from prioritization queue; fuzzy match `CHEMBL4568735` (`NVS-MALT1`) rejected (`UNRESOLVED_CHEMBL_ID`, `fuzzy_match_rejected = True`). |
| **Other Watchlist (`6` rows)** | `LOW` / **`0.0`** | Forced `0.0` (`role in WATCHLIST_ROLES`) | **PASS** | `Dexamethasone -> CD19` (`MIXED_LINE_DISCORDANT_RNA`), `Dexamethasone -> CD22` (`ADVERSE_SIGNAL_RNA_DOWN`), `Panobinostat -> CD33` (`ADVERSE_SIGNAL_RNA_DOWN`), `Vorinostat / Decitabine / 5-Azacytidine -> CD276` (`CHECKPOINT_UP_CAUTION_RNA_ONLY`). |

---

## 3. Minor Schema & Sort-Order Observations (`WARNING`)

1. **Intentional same-tier score inversion (`1` occurrence):** `rank #4` (`DIRECT::DEXAMETHASONE::MS4A1`, `LOW`, `0.12`, `is_direction_only_source = False`) precedes `rank #5` (`DIRECT::AZACITIDINE::CD19`, `LOW`, `0.14`, `is_direction_only_source = True`) because `prio.sort()` ranks by `(confidence_tier, role_ord, -score, hypothesis_id)`. Defensible scientifically (quantitative RNA > legacy direction-only), though potentially surprising if users expect monotonic score order within `LOW`.
2. **Zeroed `INSUFFICIENT_DATA` queue rows (`8` rows):** `AZACITIDINE::CD33`, `DECITABINE::CD33`, `DEXAMETHASONE::CD276`, `PANOBINOSTAT::CD19/CD276`, and `VORINOSTAT::CD19/CD22/CD33` correctly output `conservative_score_0_to_0_70 = 0.0` while retaining raw `chembl_bioactivity_component` (`0.09` or `0.12`) in the CSV. That matches `scoring.py:114` (`if role == "INSUFFICIENT_DATA": score = 0.0`), though adding a brief note prevents misreading those columns as additive.
3. **Tie-break on `Panobinostat` `MODERATE` pair:** Breaking score ties using statistical robustness (dual paired+Welch FDR pass before paired-only) would place `MS4A1` above `CD22` without changing scores — left untouched in this read-only audit.
