# Phase 45 — Phase 29 Scoring Methodology & Arithmetic Audit

**Source Code Audited:** `src/pipeline/phase29/scoring.py` (308 lines) and `src/pipeline/phase29/hypotheses.py` (272 lines)  
**Authoritative Tables Replayed:** `phase29_drug_target_antigen_hypotheses.csv` (`296`), `phase29_candidate_prioritization.csv` (`285`), `phase29_adverse_and_unresolved_watchlist.csv` (`11`)  
**Policy:** Read-only replay; zero modifications to Phase 29 code or outputs.

---

## 1. Independent Replay Verification

Re-running `score_and_partition_hypotheses()` and `validate_phase29_scientific_invariants()` from raw hypothesis rows reproduced every authoritative Phase 29 output **identically**:

| Replay Check | Result |
| --- | --- |
| Queue `hypothesis_id` order (`285` rows) | Exact match (`True`) |
| Watchlist `hypothesis_id` order (`11` rows) | Exact match (`True`) |
| Queue & Watchlist scores (`atol = 1e-9`) | Exact match (`True` / `True`) |
| Queue & Watchlist confidence tiers | Exact match (`True` / `True`) |
| `validate_phase29_scientific_invariants()` | `{'all_invariants_passed': True, 'errors': []}` |
| `cellgemma_weight` / `cellgemma_component` | `0.0` across `296 / 296` rows |
| `HIGH` confidence rows | `0 / 296` |

### Exact Component Arithmetic for Leading Candidates

| Hypothesis | `rna` | `+ chembl` | `+ cg` | `- safety` | `- coll` | `- same_ds` | `- small_n` | `- unres` | `= Stored` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `DIRECT::PANOBINOSTAT::CD22` | `0.25` | `0.12` | `0.00` | `0.00` | `0.015` | `0.00` | `0.00` | `0.00` | **`0.355`** |
| `DIRECT::PANOBINOSTAT::MS4A1` | `0.25` | `0.12` | `0.00` | `0.00` | `0.015` | `0.00` | `0.00` | `0.00` | **`0.355`** |
| `DIRECT::DEXAMETHASONE::CD33` | `0.14` | `0.12` | `0.00` | `0.00` | `0.000` | `0.08` | `0.06` | `0.00` | **`0.120`** |
| `DIRECT::DEXAMETHASONE::MS4A1` | `0.14` | `0.12` | `0.00` | `0.00` | `0.000` | `0.08` | `0.06` | `0.00` | **`0.120`** |
| `DIRECT::AZACITIDINE::CD19` | `0.05` | `0.09` | `0.00` | `0.00` | `0.000` | `0.00` | `0.00` | `0.00` | **`0.140`** |
| `DIRECT::DECITABINE::CD19` | `0.05` | `0.09` | `0.00` | `0.00` | `0.0225` | `0.00` | `0.00` | `0.00` | **`0.1175`** |

---

## 2. Structural Methodology Flaws Identified (`8` Concrete Findings)

### Flaw 1 (HIGH) — Fail-Open Missing-Data Asymmetry in `safety_penalty` (`scoring.py:107`)
```python
safety_pen = 0.08 if "UBIQUITOUS" in str(hyp["antigen_safety_tier"]) else 0.0
```
- When an antigen is **`MISSING_FROM_LOCAL_SAFETY_PANEL`** (as `CD33` was in Phase 29), it receives **`safety_pen = 0.0`** — indistinguishable from a verified safe antigen!
- Under Phase 35 data, `CD33` shows broad normal myeloid/blood/lung expression (`34/51` GTEx non-lymphoid `>= 1 TPM`, `Whole_Blood = 20.319 TPM`, `Lung = 12.390 TPM`, `myeloid DC = 213.7 nTPM`, `classical monocyte = 166.7 nTPM`).
- Likewise, `collateral_risk_score` defaults to **`0.0`** when a drug is **`NOT_IN_PHASE14_RISK_TABLE`** (`hypotheses.py:72`), so `Dexamethasone` avoids the `-0.015` collateral watch penalty that `Panobinostat` receives (though `same_ds_coll_pen = 0.08` *does* catch `Dexamethasone`'s `CD19`/`CD22` loss).
- **Impact:** Missing safety or collateral evidence systematically fails *open* instead of applying an uncertainty penalty.

### Flaw 2 (HIGH) — Primary-Target ChEMBL Potency Inflates Scores Without Antigen-Link Specificity (`scoring.py:100-105`)
- `bio_pts = 0.12` (`33.8%` of the `0.355` total score for `Panobinostat`, and `100%` of the final net score magnitude for `Dexamethasone`!) is awarded for `best_human_pchembl >= 8.0` on **any primary drug target** — e.g., `HDAC3` (`Ki = 0.1 nM`) or `Glucocorticoid receptor` (`EC50 = 0.1 nM`).
- **Two distortions:**
  1. It does **not** require a curated ChEMBL `mechanisms_of_action` record (`208 / 272` = **`76.5%`** of ChEMBL rows lack MoA, including **`Panobinostat` = `NOT_LISTED_IN_CHEMBL`**).
  2. For cohort drugs, that identical `0.12` is **copied across all 5 antigen hypotheses** (`CD19`, `CD22`, `MS4A1`, `CD33`, `CD276`), conflating "potent chemical probe" with "mechanistically validated antigen modulator."
- **Counterfactual check (illustrative only; scores NOT altered):** Removing the non-antigen-specific primary-target bonus drops `Panobinostat -> CD22` / `MS4A1` to `0.235` (`0.25 - 0.015`) and `Dexamethasone -> CD33` to **`0.000`** (`0.14 - 0.08 - 0.06 = 0.000`)!

### Flaw 3 (HIGH) — Paired-Only Fragility Is Flagged, Never Penalized or Used in Tie-Breaking (`scoring.py:72-80, 155-162`)
- `Panobinostat -> CD22` (`KOPN-8` paired BH `0.0300`, **Welch BH `0.1760`**, `3/4` probesets fail gw Welch) receives the exact same `rna_pts = 0.25`, `MODERATE` tier, and `score = 0.355` as `Panobinostat -> MS4A1` (paired `0.0073`, Welch `0.0247`, `4/4` probesets pass gw Welch).
- Tie-breaking falls through to **alphabetical `hypothesis_id`**: `"DIRECT::PANOBINOSTAT::CD22" < "DIRECT::PANOBINOSTAT::MS4A1"` — erroneously placing the **statistically weaker** candidate at Rank `#1`!

### Flaw 4 (MEDIUM) — Asymmetric `same_dataset_cd19_or_cd22_down` Collateral Scope (`hypotheses.py:106`)
- `other_down` only checks `target_gene.isin(["CD19", "CD22"])`, ignoring `CD33` and `MS4A1`.
- Therefore, `Dexamethasone -> CD33` gets **`-0.08`** for `CD19`/`CD22` loss in `GSE214319`, whereas `Panobinostat -> CD22` and `MS4A1` receive **`0.00`** from `same_ds_coll_pen` despite `Panobinostat -> CD33` `RNA_DOWN` in `SEM` (`-0.6273`, paired `q = 0.0127`) — incurring only Phase 14's `-0.015` watch penalty. (Note: `SEM CD33` fails gw Welch `0.1141`, and `CD19`/`CD22` are higher-priority B-ALL antigens than `CD33`, so partial asymmetry is biologically defensible, but the binary `0.08` vs `0.00` cliff is uncalibrated.)

### Flaw 5 (MEDIUM) — Arbitrary Hardcoded `"CD19"` Routing Inflates Indirect Hypotheses (`hypotheses.py:194`)
```python
target_ags = (tg,) if tg in CORE_5_ANTIGENS else ("CD19",)
```
- **`182 / 266` (`68.4%`)** indirect hypotheses point to `CD19`, even though only **`17`** actually target `CD19` (`165` target non-Core-5 genes such as `STAT1 = 69`, `HLA-DRB1 = 49`, `MYB = 26`, `IKZF1 = 12`, `SRSF3 = 3`, `NUDT21`, `ZC3H11A`).
- Remaining indirect targets: `CD22 = 58`, `MS4A1 = 18`, `CD33 = 6`, `CD276 = 2`.
- None of those `165` defaulted `CD19` links has proven B-ALL causal direction toward `CD19` — creating an illusion of `182` `CD19`-targeted drugs when only `17` bind `CD19` directly.

### Flaw 6 (LOW–MEDIUM) — Displayed Raw Component vs Zeroed Final Score (`12 / 296` Rows)
- `scoring.py:114` overrides `score = 0.0` for `INSUFFICIENT_DATA`, `WATCHLIST_ROLES`, and unresolved IDs, **without** zeroing `chembl_bioactivity_component` (`0.09` or `0.12`) in the CSV (`7` `INSUFFICIENT_DATA` queue rows + `5` watchlist rows). Anyone summing component columns externally sees a mismatch on `12 / 296` rows (`raw != stored`).

### Flaw 7 (LOW) — Non-Monotonic Score Order Within `LOW` Tier (`1` Inversion)
- `prio.sort()` keys on `(tier_ord, role_ord, -score, hypothesis_id)`.
- Because `RESTORATION_HYPOTHESIS_RNA_ONLY` (`role_ord = 0`) precedes `EXPLORATORY_MECHANISTIC_ONLY` (`role_ord = 1`), Rank `#4` (`DEXAMETHASONE::MS4A1`, `0.120`, `baseMean = 21.1` reads!) outranks Ranks `#5`–`#8` (`AZACITIDINE::CD19/CD22/MS4A1`, `VORINOSTAT::MS4A1`, **`0.140`**). This prioritizes `n=2` low-count quantitative RNA-seq over legacy `n=0` direction-only rows, which is arguable, but produces a non-monotonic rank-vs-score curve.

### Flaw 8 (LOW) — Arbitrary Heuristic Weights & Zero Sensitivity Analysis
- Constants (`0.25`, `0.14`, `0.05`, `0.12`, `0.09`, `0.08`, `0.06`, `0.15 * coll_score`, ceiling `0.70`) are **hand-set ordinal weights**, not calibrated probabilities derived from gold-standard positive/negative controls (none exist in B-ALL yet!).
- **Effect size is completely ignored** inside `rna_pts`: a `+0.74` shift (`CD22`) and a `+2.80` shift (`MS4A1`) both receive the exact same `+0.25`.
- **Single-line vs multi-line replication is ungraded** once `n_up_n3 >= 1`: `1/3` B-ALL lines positive (`KOPN-8` only; `REH` and `SEM` null) earns the full `0.25` RNA maximum.

---

## 3. Role of CellGemma in Scoring
- `cellgemma_weight = 0.0` across all `296 / 296` rows (`0/13` B-ALL decoders; `CD22` `#3311`, `CD33` `#9321`, `MS4A1` `#9807` outside `top_k=1000`; `11/17` outputs truncated).
- Consequently, **the Phase 29 prioritization is currently a heuristic RNA + primary-target-ChEMBL scorer, NOT a CellGemma-driven ranking.** Keeping `cellgemma_weight = 0.0` is scientifically *correct* given decoder mismatch, but the framework title should never imply CellGemma currently contributes predictive power.
