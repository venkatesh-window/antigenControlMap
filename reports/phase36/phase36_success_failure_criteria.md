# Phase 36 — Prospective Success & Failure Criteria (Go / No-Go Framework)

**Status:** **`PROPOSED — NOT PERFORMED`** (`execution_status = NOT_YET_PERFORMED`)  
**Zero Observed Results:** All thresholds below are pre-specified prospective criteria anchored to Phase 20 planning rules; zero experimental results exist.

---

## 1. Strict Separation of the Three Endpoints

| Endpoint | Measurement Tier | **NOT Equivalent To** |
| --- | --- | --- |
| **1. RNA Restoration / Upregulation** | `Tier A` (RT-qPCR / bulk RNA-seq integer counts) | Does **NOT** prove surface-protein restoration or CAR-T sensitization |
| **2. Surface-Antigen Restoration / Gain** | `Tier B` (live-singlet calibrated flow cytometry: `MESF`, `gMFI`, `%+`, `FSC-A`-normalized density) | Does **NOT** prove functional CAR-T killing or clinical benefit |
| **3. Functional CAR-T Sensitization** | `Tier D` (post-washout E:T co-culture: CAR-T vs `UTD` and `KO-NEG` specificity control) | Does **NOT** prove *in vivo* efficacy or clinical patient benefit |

---

## 2. Gate-by-Gate Prospective Acceptance Thresholds

| Gate | Requirement | Prospective Pass Threshold (`GO`) | Prospective Fail / Stop Outcome |
| --- | --- | --- | --- |
| **G1. Target Engagement** | Confirm Panobinostat HDAC inhibition | Statistically supported increase in `H3K27ac` / acetyl-H3 vs matched `VEH-DMSO` (`p < 0.05` or `>= 2x` densitometry increase in positive batch) | `INVALID_TARGET_ENGAGEMENT` (verify drug lot, stock concentration, handling; repeat) |
| **G2. Viability, Toxicity & Cell-Size Control** | Eliminate cytotoxic autofluorescence and swelling artifacts | **Live fraction `>= 70%`** relative to matched `VEH-DMSO` (Annexin V-/7-AAD- or FVD- AND ATP viability concordance note); **effect remains significant/directional after `FSC-A` cell-size normalization** | `INCONCLUSIVE_TOXICITY_CONFOUNDED` (titrate lower dose or shorten exposure; do NOT report antigen gain at `< 70%` viability) |
| **G3A. RNA Endpoint (`Tier A` ONLY)** | Biologically meaningful RNA change | **BH-FDR `q < 0.05`** AND **`|log2FC| >= +0.585` (`>= 1.5x`)** vs matched `VEH-DMSO` using `>= 2` stable reference genes (RT-qPCR) or `DESeq2` integer counts (note `GSE78234` anchor deltas: `KOPN-8 CD22 = +0.7361`, `MS4A1 = +2.7958`) | `RNA_NULL_OR_SUBTHRESHOLD` |
| **G3B. Surface-Protein Endpoint (`Tier B` — PRIMARY)** | True CAR-accessible cell-surface increase | **BH-FDR `q < 0.05`** (and check paired vs Welch consistency!) AND **`>= 1.5x` background-subtracted `MESF` (`log2FC >= +0.585`)** **OR** **`>= +20` percentage-point increase in `% positive`** (specifically applicable when starting from baseline antigen-low `MS4A1`) relative to matched `VEH-DMSO`; positive `AB-POS` and low `KO-NEG` verified in same run | If G3A passes but G3B fails -> **`RNA_ONLY_EFFECT_NOT_SURFACE_RESTORED`**; else -> `NO_SURFACE_RESTORATION` |
| **G4. Secondary-Antigen Collateral Escape Check** | Avoid creating new escape or checkpoint risk | **No `>= 25%` surface loss (`q < 0.05`)** on expressed secondary B-cell antigens (`CD19`, `CD22`, `MS4A1`, and `CD79A`/`CD72` when assayed); explicitly monitor `CD33` drop sentinel (especially `SEM`) and **no `>= 2.0x` (`q < 0.05`) surface surge of `CD276`** | `ANTIGEN_TRADEOFF_OR_ESCAPE_RISK` (report trade-off prominently; cannot classify as clean restoration) |
| **G5. Reproducibility Across Experiments & Models** | Beyond single-run / single-line artifact | **Within-line:** reproducible in `>= 2` independent experiment batches (`n >= 3` min; `n >= 4` paired recommended) with consistent sign & 95% CI excluding `0`. **Cross-line generality:** directionally replicated passing G2–G3B in **`>= 2` independent B-ALL models** (`KOPN-8`, `NALM6`, `REH`, `SEM`, or Stage 3 primary blasts) | Passes 1 line only -> **`SUBTYPE_SPECIFIC_SURFACE_GAIN_IN_VITRO`** (do NOT generalize across B-ALL!) |
| **G6. Functional CAR-T Recognition (`Tier D` — Conditional Stage 3)** | Post-washout surface gain increases antigen-specific killing | Statistically significant **positive `(pretreatment × CAR-T vs UTD)` interaction (`q < 0.05`)** in mixed-effects model across **`>= 1` E:T ratio** (with concordant trend across series) AND across **`>= 2` healthy T-cell donors**; **post-washout surface antigen persists** immediately before co-culture; **excess lysis abolished in `KO-NEG` target**; concordant `IFN-gamma`/`IL-2` increase recorded | `SURFACE_GAIN_NO_FUNCTIONAL_PROOF` (do NOT claim CAR-T sensitization!) |

---

## 3. Exact Classification Taxonomy for Final Experimental Outcomes

- **`FUNCTIONALLY_VALIDATED_CART_SENSITIZATION_IN_VITRO`** — G1, G2, G3B, G4, G5, AND G6 ALL pass (still *in vitro* only; **not** clinical proof).
- **`CONFIRMED_SURFACE_PROTEIN_RESTORATION_IN_VITRO`** — G1, G2, G3B, G4, AND G5 pass (G6 not yet performed or failed; note "restoration" applies strictly to antigen-low/relapsed models, whereas "surface gain" applies to baseline-positive cell lines).
- **`SUBTYPE_SPECIFIC_SURFACE_GAIN_IN_VITRO`** — G1–G4 pass in 1 B-ALL model only (e.g., `KOPN-8` only, consistent with `GSE78234`).
- **`RNA_ONLY_EFFECT_NOT_SURFACE_RESTORED`** — G3A (RNA) passes, G3B (surface flow) fails (prevents repeating the `MENDELEY_X6KKJP7XYV` RNA-surface decoupling pitfall!).
- **`ANTIGEN_TRADEOFF_OR_ESCAPE_RISK`** — Primary target rises but G4 detects collateral loss (e.g., `CD33` in `SEM` or `CD19`/`CD22` loss) or `CD276` checkpoint surge.
- **`INCONCLUSIVE_TOXICITY_CONFOUNDED`** — Viability `< 70%` or `FSC-A` swelling artifact prevents clean interpretation.
- **`NULL_OR_NO_RESTORATION`** — G1–G2 pass with adequate power (`n >= 4`), yet neither G3A nor G3B passes.
- **`INVALID_TARGET_ENGAGEMENT`** — G1 (`H3K27ac` PD) fails; assay invalid and must be repeated before biological interpretation.

---

## 4. Decision Rules Moving Forward

- **If `Panobinostat -> MS4A1` or `CD22` reaches `RNA_ONLY_EFFECT_NOT_SURFACE_RESTORED`:** Deprioritize Panobinostat monotherapy for that antigen; investigate trafficking/post-translational blocks (optional total-lysate bridge).
- **If `SUBTYPE_SPECIFIC_SURFACE_GAIN_IN_VITRO` (`KOPN-8` only):** Evaluate MLL-r (`t(11;19)`) biomarker restriction and confirm in authenticated primary MLL-r relapse samples before broader claims.
- **If `G4` flags severe `CD33` or `CD19` collateral loss:** Quantify the exact trade-off surface profile and exclude Panobinostat from dual-targeting combinations relying on the lost antigen.
- **If `G1–G6` pass *in vitro*:** Next milestone requires independent replication, antigen-low/relapsed primary patient blasts (ethics/IRB-approved), and appropriate *in vivo* safety/PK-PD planning before any translational claim.
