# Phase 36 — Bench-Ready Wet-Lab Handoff Checklist

**Status:** **`PROPOSED — NOT PERFORMED`** (`execution_status = NOT_YET_PERFORMED`)  
**Scope:** Practical handoff packet for a collaborating wet laboratory testing the two frozen Phase 29 `MODERATE` hypotheses (`Panobinostat -> CD22`, `Panobinostat -> MS4A1`; `0.355` each, computational only).

---

## 1. Pre-Experiment Regulatory, Biosafety & Material Readiness

- [ ] **Biosafety approval:** Confirm institutional biosafety clearance (typically BSL-2 for human B-ALL cell lines `KOPN-8`, `NALM6`, `REH`, `SEM`, lentiviral vectors for `KO-NEG` or CAR-T, and primary human PBMCs).
- [ ] **Ethics / IRB:** Not required for established commercial cell lines per local policy; **mandatory** if extending to healthy donor PBMCs (Stage 3 CAR-T) or primary relapsed patient blasts.
- [ ] **Cell-line sourcing & verification:** Obtain `KOPN-8`, `NALM6`, `REH`, `SEM` from authenticated repositories (DSMZ/ATCC); complete STR profiling and mycoplasma clearance before freezing working banks.
- [ ] **Compound handling:** Verify `Panobinostat` (LBH589, `CHEMBL483254`) certificate of analysis, purity (`>= 98%`), solvent (`DMSO`, aliquot single-use stocks at `-80 C`, track freeze-thaw count), and cytotoxic chemical safety SOP.
- [ ] **Antibody & bead verification:** Verify anti-human `CD19` (`FMC63` + optional non-competing pan-`CD19`), `CD22`, `CD20/MS4A1`, `CD33` (`WM53` or validated clone), optional `CD276`/`CD79A`/`CD72`, matched isotypes, `FVD`/`7-AAD`, Annexin V, compensation beads, and `Quantibrite PE` / `MESF` calibration beads.
- [ ] **RT-qPCR reagent readiness:** Design/verify exon-spanning primers for `CD22`, `MS4A1`, `CD19`, `CD33` (+ `>= 4` candidate reference genes for stability testing), RNA extraction kit, DNase I step, cDNA kit, qPCR master mix.
- [ ] **PD & cell-health kits:** `H3K27ac` / acetyl-H3 antibody + total-protein stain (Western or intracellular flow), CellTiter-Glo ATP kit, automated cell counter.

---

## 2. Step-by-Step Execution Checklist

### Phase A — Stage 0 Setup
- [ ] Confirm STR identity + mycoplasma-negative status on all 4 lines.
- [ ] Lock passage window and record baseline `FSC-A`/`SSC-A` and doubling times.
- [ ] Titrate every flow antibody on `AB-POS` controls (`Healthy B-cells`, `THP-1/U937`, `CD276+` line).
- [ ] Verify `>= 2` drug-stable RT-qPCR housekeeping genes across `UNT`, `VEH-DMSO`, and `5 nM Panobinostat` pilot.
- [ ] Generate/validate `KO-NEG` control (`REH` or `SEM` preferred; avoid `NALM6` for `CD19-/-`).

### Phase B — Stage 1 Dose/Time Optimization (`n = 3` bio reps)
- [ ] Plate randomized interior wells (`PBS` perimeter) across `0.5, 1, 2.5, 5, 10, 25 nM Panobinostat`, `VEH-DMSO` (`<= 0.1% v/v`), and `UNT`.
- [ ] Harvest at `6, 12, 24, 48 h`; measure CellTiter-Glo, Annexin V/7-AAD, live count, `FSC-A`, and screening surface flow (`CD22`, `MS4A1`, `CD19`, `CD33`).
- [ ] Fit `4PL` viability curves (`IC50`, `IC30`); lock 1–2 sub-cytotoxic doses (`>= 70%` live vs `VEH-DMSO`) and optimal timepoint (+ `24 h` anchor).
- [ ] Record whether `5 nM / 24 h` (`GSE78234` anchor) passes `>= 70%` viability per cell line.

### Phase C — Stage 2 Powered Primary Validation (`n >= 3` min; `n >= 4` paired recommended)
- [ ] Pre-assign opaque `blind_run_id` keys and store unblinding map separately.
- [ ] Split each paired flask simultaneously for Tier A (RNA), Tier B (calibrated surface flow), Tier C (cell health), and `H3K27ac` PD control.
- [ ] Run `Quantibrite PE` / `MESF` calibration beads at identical voltages on **every** flow acquisition day.
- [ ] Execute washout persistence arm (`2x` drug-free wash; re-assay at `+24 h` and `+48 h`).
- [ ] Archive raw unedited `.fcs`, raw qPCR export `.csv`/`.eds`, uncropped Western blot images, ATP raw luminescence files, and compute SHA-256 checksums **before** unblinding.

### Phase D — Stage 3 Conditional CAR-T Co-Culture
- [ ] Proceed **only if** Stage 2 passes `G1`, `G2`, and `G3B` (`>= 1.5x MESF` or `>= +20` pp `%+` at `q < 0.05` and `>= 70%` live).
- [ ] Obtain `>= 2` healthy human T-cell donors; verify matched `% CAR+` vs `UTD` cell counts.
- [ ] Confirm drug-free washout supernatant does not impair T-cell viability.
- [ ] Re-verify surface target density on washed targets right before plating E:T series (`0.25:1, 0.5:1, 1:1, 2:1`).
- [ ] Include `KO-NEG` specificity controls and `0:1` spontaneous lysis wells.

---

## 3. Data-Return Package Requirements (For Phase 37 Computational Ingestion)

Return a single checksummed folder (no manual Excel pasting or rounded summary-only slides):
1. `sample_tracking_log.csv` (matching Template A in [phase36_assay_design_and_controls.md](phase36_assay_design_and_controls.md))
2. `rna_rtqpcr_results.csv` (and raw integer count matrix + `FASTQ` accessions if RNA-seq run)
3. `surface_flow_results.csv` + raw `.fcs` files + gating workspace export (`.wsp`/PDF) + bead calibration curve
4. `cell_health_results.csv` + raw luminescence exports
5. `pd_western_or_flow_qc.csv` + uncropped blot images (with ladder and exposure metadata)
6. `cart_cytotoxicity_results.csv` *(only if Stage 3 triggered)*
7. `sha256sums.txt` covering all raw and processed return files
8. `deviations_and_exclusions.md` documenting every protocol deviation, failed well, or flagged replicate **prior to statistical analysis**

---

## 4. Expected Dry-Lab Collaboration Loop

Once raw data return, the computational team will:
1. Verify `sha256sums.txt`, replicate independence (`pairing_id`), and `>= 70%` viability gating.
2. Execute the pre-registered analysis scripts ([phase36_statistical_analysis_plan.md](phase36_statistical_analysis_plan.md)) separately by modality and cell line.
3. Apply the pre-specified taxonomy ([phase36_success_failure_criteria.md](phase36_success_failure_criteria.md)) without altering thresholds post hoc.
4. Preserve all negative, discordant, and collateral-loss findings alongside positive hits, updating a **new** post-validation phase (leaving frozen Phase 29 scores archived unaltered!).
