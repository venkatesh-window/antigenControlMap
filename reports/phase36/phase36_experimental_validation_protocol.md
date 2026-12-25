# Phase 36 — Prospective Experimental Validation Protocol

**Status:** **`PROPOSED — NOT PERFORMED`** (`execution_status = NOT_YET_PERFORMED`)  
**Primary Computational Hypotheses:** `Panobinostat -> CD22` (`0.355`, `MODERATE`) and `Panobinostat -> MS4A1` (`0.355`, `MODERATE`)  
**Upstream Reference:** [phase20_experimental_validation_blueprint.md](../phase20/phase20_experimental_validation_blueprint.md) (preserved unchanged)  
**Critical Disclaimer:** No experiments described below have been executed. All doses, timepoints, and thresholds are prospective planning parameters anchored to public literature (`GSE78234`: `5 nM Panobinostat`, `24 h`) and must be refined empirically during Stage 1 viability/dose-finding studies.

---

## 1. Biological Models (Human B-ALL Cell Lines)

All four cell lines are kept **strictly separate** in culture, randomization, QC, and statistical inference (never pooled into a single omnibus `p`-value).

| Cell Line | DepMap ID | Cytogenetic Subtype | DepMap RNA `log2(TPM+1)` (`CD19 / CD22 / MS4A1 / CD33 / CD276`) | Absolute CN (`CD19 / CD22 / MS4A1 / IKZF1`) | `PXD016800` Baseline Surface LFQ (`CD19 / CD22 / MS4A1 / CD33 / CD276`) | `CD19` Chronos | Validation Role |
| --- | --- | --- | --- | --- | --- | ---: | --- |
| **`KOPN-8`** | `ACH-001106` | `t(11;19)` MLL-r | `7.854 / 8.293 / 0.840 / 4.539 / 0.239` | `2.0 / 2.0 / 2.0 / 2.0` | `31.11 / 28.51 / ND(0/3) / 26.22 / ND(0/3)` | Absent in DepMap CRISPR `24Q4` | Primary discovery anchor (`GSE78234` + `GSE272398` overlap; sole line with significant `CD22` & `MS4A1` RNA UP) |
| **`NALM6`** | `ACH-000938` | `IGH-DUX4` | `6.671 / 5.487 / 0.124 / 2.960 / 0.287` | `2.0 / 2.0 / 2.0 / 3.0` | Absent in `PXD016800` (`CCLE` lysate `CD22=2.323`, `CD276=-2.591`) | **`-0.988`** (fitness essential) | Cross-subtype replication line; **do NOT use for stable `CD19-/-` KO control** |
| **`REH`** | `ACH-000960` | `ETV6-RUNX1` | `4.072 / 7.417 / 0.084 / 1.614 / 0.322` | `3.0 / 2.0 / 2.0 / 1.5` | `29.73 / 30.04 / ND(0/3) / 23.76 / ND(0/3)` | **`-0.134`** | Cross-subtype replication (lowest `CD19` baseline) + **preferred line for isogenic `CD19-/-` specificity control** |
| **`SEM`** | `ACH-000782` | `t(4;11)` MLL-r | `7.781 / 7.311 / 0.903 / 4.070 / 0.411` | `2.0 / 2.0 / 2.0 / 1.0` | `32.49 / 29.74 / ND(0/3) / 23.49 / ND(0/3)` | **`-0.141`** | Second MLL-r line + **`CD33` collateral-loss sentinel** (`GSE78234` `SEM CD33 -0.6273`, paired BH `padj = 0.0127`) |

**Key Biological Limitation:** All four lines are **baseline `CD19`-positive**. Demonstrating true *restoration from antigen-negative relapse* requires downstream Stage 3 testing in engineered antigen-low clones or authenticated relapsed primary patient blasts under IRB/ethics approval.

**Pre-Study Cell-Line Authentication (Stage 0):**
1. STR profiling confirming exact identity against DSMZ/ATCC references prior to freezing master/working banks.
2. Mycoplasma testing (PCR or luminescence) at thaw and every 4 weeks; discard positive cultures immediately.
3. Passage-window lock: restrict experiments to low-passage working stocks (e.g., passages `+3` to `+15` post-thaw) and record exact passage number on every sample ID.

---

## 2. Experimental Groups & Controls

| Group ID | Condition | Perturbation Class | Target Lines | Role |
| --- | --- | --- | --- | --- |
| `UNT` | Complete growth media only (no DMSO, no drug) | Untreated control | `KOPN-8`, `NALM6`, `REH`, `SEM` | Baseline reference and solvent-effect check (`DMSO` vs `UNT`) |
| `VEH-DMSO` | Matched `DMSO <= 0.1% v/v` (exact % of highest Panobinostat arm) | Vehicle control | `KOPN-8`, `NALM6`, `REH`, `SEM` | Paired negative control for all Panobinostat contrasts |
| `PANO-D1..D6` | `Panobinostat` dose-response (`0.5, 1, 2.5, 5, 10, 25 nM` in Stage 1; top 1–2 sub-cytotoxic doses + `5 nM` anchor in Stage 2) | Small-molecule pan-HDAC inhibitor (`CHEMBL483254`) | `KOPN-8`, `NALM6`, `REH`, `SEM` | Primary test arms (**note:** `5 nM / 24 h` anchors `GSE78234`, NOT an established optimal clinical/in vitro dose) |
| `PD-CTRL` | Acetyl-H3 / `H3K27ac` target-engagement readout on matched Panobinostat vs `VEH-DMSO` lysates | Pharmacodynamic control | `KOPN-8`, `NALM6`, `REH`, `SEM` | Confirms HDAC inhibition occurred (prevents false-negative drug degradation/dosing errors) |
| `CYTO-POS` | Positive cytotoxicity/apoptosis control (e.g., staurosporine titration) | Assay control | Calibration aliquot per batch | Single-stain and quadrant compensation for Annexin V / 7-AAD (or FVD) |
| `AB-POS` | Healthy donor B-cells (`CD19/CD22/CD20`), myeloid line e.g. `THP-1` or `U937` (`CD33`), `CD276+` line | Antibody reactivity control | Parallel calibration tube | Mandatory because baseline `MS4A1` and `CD276` surface LFQ are `ND (0/3)` in `PXD016800` |
| `KO-NEG` | Isogenic `CD19-/-`, `CD22-/-`, or `MS4A1-/-` control (`REH` or `SEM` preferred; avoid `NALM6` for `CD19-/-`) | Genetic specificity control (`NOT` a drug) | `REH` / `SEM` | Defines true epitope-null background floor in flow cytometry and CAR-T co-culture |
| `OPT-MALT1` *(optional)* | `MALT1-MI2` sub-cytotoxic benchmark (from `GSE221273`) | Negative-direction collateral-loss benchmark | Optional subset | Confirms panel detects multi-antigen loss (`CD22/MS4A1/CD79A/CD72`); **NOT** a restoration candidate |

*(Separate genetic mechanism tracks from Phase 20 — `ZNF217` KO, `PAX5` GOF, `EBF1` GOF, `NUDT21` inducible KD — remain explicitly classified as genetic perturbations, NOT drug arms, and are outside the primary Panobinostat protocol scope.)*

---

## 3. Staged Experimental Workflow

### Stage 0 — Cell Banking, Authentication & Panel Calibration (`1–2 weeks` est.)
- Thaw, expand, STR-verify, and mycoplasma-clear `KOPN-8`, `NALM6`, `REH`, `SEM`.
- Titrate all flow-cytometry antibodies on `AB-POS` controls (`5–6` serial dilutions) to determine saturating concentrations with optimal Stain Index.
- Validate `>= 2` RT-qPCR reference genes for expression stability across `UNT`, `VEH-DMSO`, and `Panobinostat` (`5 nM` pilot) using geNorm/NormFinder before locking normalization.

### Stage 1 — Preliminary Viability & Dose/Time-Finding Pilot (`n = 3` independent biological replicates per line)
- **Design:** `6` Panobinostat concentrations (`0.5, 1, 2.5, 5, 10, 25 nM`) + `VEH-DMSO` + `UNT` across `4` exposure durations (`6, 12, 24, 48 h`).
- **Readouts:** ATP viability (CellTiter-Glo), live/apoptotic fractions (Annexin V / 7-AAD or fixable viability dye), live cell counts & proliferation doubling time, `FSC-A` cell-size ratio, `H3K27ac` PD check at key doses, and screening flow cytometry (`CD22`, `MS4A1`, `CD19`, `CD33`).
- **Selection Rule:** Fit `4PL` viability curves to estimate `IC50` and `IC30` (`70%` live-cell boundary). Advance **1–2 sub-cytotoxic concentrations retaining `>= 70%` viable fraction relative to matched `VEH-DMSO`** (plus the `5 nM` `GSE78234` anchor if `>= 70%` viable, or explicitly document if `5 nM` is cytotoxic in a given line) and **optimal kinetic timepoint** (plus `24 h` anchor and `48 h` washout persistence arm) into Stage 2.

### Stage 2 — Powered Primary Validation (`n >= 3` minimum Phase 36 requirement; **`n >= 4` paired biological replicates strongly recommended**)
- **Sample-size alignment:** Minimum Phase 36 requirement is `n >= 3` independent biological replicates per condition. Phase 20 planning power estimates (using `GSE78234` `SD(delta)` anchors) show **`n >= 4` paired replicates** are required to power hypothetical `0.50 log2` shifts in `KOPN-8 CD22` (`alpha = 0.05`, `power = 0.80`; `n >= 6` at `alpha = 0.01`, or for smaller `d_z = 1.0–1.5`). Re-estimate Stage 2 `n` using Stage 1 empirical `SD(diff)` on `log2(MESF)` before locking final runs.
- **Paired Harvest Split (same biological flask, separated assays):**
  - **Tier A — RNA:** `CD22`, `MS4A1`, `CD19`, `CD33` (plus optional `CD79A`, `CD72`, `CD276`) and `>= 2` verified stable reference genes via RT-qPCR (`n >= 4`) and optional bulk poly(A)+ RNA-seq **retaining raw integer counts** (`DESeq2`, never VST-only!).
  - **Tier B — Surface Protein (PRIMARY ENDPOINT):** Multi-color live-singlet flow cytometry with single-stain compensation, FMO, matched isotype, `Quantibrite PE`/`MESF` calibration beads, reporting `% positive`, background-subtracted `gMFI`, `MESF` molecules/cell, and `FSC-A`-normalized density index.
  - **Tier C — Cell Health:** Viability (ATP luminescence), apoptosis/necrosis (Annexin V / 7-AAD or FVD), live cell count / proliferation vs `VEH-DMSO`, and `FSC-A`/`SSC-A` size tracking.
  - **Pharmacodynamic Check:** `H3K27ac` / acetyl-H3 Western blot or intracellular flow (optional whole-cell total-protein lysate bridge clearly separated from surface flow!).
- **Washout Persistence Check:** At selected timepoint, wash cells `2x` in drug-free complete media, re-plate in fresh media, and re-measure surface `CD22`, `MS4A1`, `CD19`, `CD33` and viability at `+24 h` and `+48 h` post-washout to test whether any surface increase persists long enough for CAR-T engagement.

### Stage 3 — Conditional Functional CAR-T Cytotoxicity Validation (`n >= 3` independent target passages x `>= 2` healthy human T-cell donors)
- **Strict Gate:** Initiate Stage 3 **only if** Stage 2 passes target engagement, viability (`>= 70%`), and primary live-gated surface-protein gain criteria (see [phase36_success_failure_criteria.md](phase36_success_failure_criteria.md)).
- **Protocol Outline:** Wash out Panobinostat completely (`>= 2` PBS/media washes; verify drug-free supernatant does not impair T-cell viability!). Re-verify surface antigen density immediately before adding effector cells. Co-culture target B-ALL lines (`VEH-DMSO` vs `Panobinostat`-pretreated, plus antigen-null `KO-NEG` specificity control) with:
  - **Antigen-specific CAR-T** matching the validated surface target (`CD22` CAR-T, `CD20/MS4A1` CAR-T, or `CD19` CAR-T if `CD19` moves), AND
  - **Matched untransduced T-cells (`UTD`)** from the same healthy donor (mandatory to separate true antigen-specific lysis from residual drug sensitization or allogeneic killing),
  - Across an **E:T ratio series**: `0.25:1`, `0.5:1`, `1:1`, `2:1` (optional `4:1` max depending on baseline killing curve) at `18 h` and `24 h` (optional `48 h` cytokine/persistence check).
- **Readouts:** Target-specific lysis (luciferase or live flow count with counting beads), supernatant `IFN-gamma` / `IL-2` (ELISA or multiplex bead assay), T-cell activation (`CD69`/`CD25`/`CD107a` if panel allows), and post-co-culture surviving-target antigen density check.

---

## 4. Randomization, Blinding & Batch / Replicate Tracking

1. **Biological Replicate Definition:** One independent biological replicate (`BR1, BR2, BR3, BR4...`) equals an independently thawed or separately passaged/seeded flask prepared with a freshly diluted drug working stock on a separate experiment day or independent split. **Technical wells (e.g., qPCR triplicates, duplicate flow wells) and individual flow events (`>= 10,000` live singlets/tube) are NEVER counted as independent biological replicates.**
2. **Randomized Plate Layout:** Assign `UNT`, `VEH-DMSO`, and `PANO-D*` wells to randomized interior positions of multi-well plates (fill outer perimeter wells with sterile PBS or water to minimize edge evaporation bias). Generate the randomized layout CSV using a logged seed per batch (`BATCH_01`, `BATCH_02`, ...) before plating.
3. **Blinding:** Code harvest tubes and `.fcs` / qPCR sample IDs with opaque blinded run IDs (`RUNID-B01-001`, ...) prior to flow-cytometry gating, qPCR threshold setting, and statistical analysis. Maintain the unblinding key separately until QC locking is complete.
4. **Batch Metadata Logged Per Run:** Operator initials, date, incubator ID, media lot, FBS lot, Panobinostat stock lot + freeze-thaw cycle count, DMSO lot, antibody master-mix lot, flow cytometer ID + QC bead status, and exact thaw/passage number.
5. **Replicate Pairing:** Process each matched `VEH-DMSO` and `PANO-D*` flask side by side within the same batch (`pairing_id = <cell_line>_<batch>_<BR#>`).

---

## 5. Endpoint Separation Rule (Mandatory in All Reports)

| Endpoint Tier | Assay Type | Allowed Conclusion If Positive | Forbidden Overclaim |
| --- | --- | --- | --- |
| **Tier A: RNA** | RT-qPCR, bulk RNA-seq | `RNA_UPREGULATED_IN_VITRO` | Cannot claim surface-protein restoration or CAR-T efficacy |
| **Tier B: Surface Protein** | Live-gated calibrated flow cytometry (`MESF`, `gMFI`, `%+`) | `SURFACE_ANTIGEN_GAIN_IN_VITRO` (or restoration if baseline antigen-low) | Cannot claim CAR-T killing or clinical benefit |
| **Tier C: Cell Health** | Viability, apoptosis, proliferation, `FSC-A` | Quality gate only (`>= 70%` live) | Cannot replace antigen assays |
| **Tier D: Functional CAR-T** | Post-washout CAR-T vs `UTD` E:T co-culture killing | `FUNCTIONAL_CART_SENSITIZATION_IN_VITRO` | Cannot claim *in vivo* or clinical patient efficacy |
