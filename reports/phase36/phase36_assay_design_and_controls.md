# Phase 36 — Assay Design, Controls, Sample Tracking & Reporting Templates

**Status:** **`PROPOSED — NOT PERFORMED`** (`execution_status = NOT_YET_PERFORMED`)  
**Rule:** RNA (`Tier A`), optional total whole-cell lysate protein (bridging mechanism only), live-gated surface protein (`Tier B`), cell health (`Tier C`), and functional CAR-T cytotoxicity (`Tier D`) are kept strictly separate.

---

## 1. Tier A — RNA Quantification (RT-qPCR and/or Bulk RNA-seq)

### Target Panel
- **Core targets:** `CD22`, `MS4A1` (`CD20`), `CD19`, `CD33`
- **Recommended secondary/safety checks:** `CD79A`, `CD72`, `CD276` (`B7-H3`)
- **Reference genes (RT-qPCR):** Screen `>= 4` candidate genes (e.g., `TBP`, `HPRT1`, `GUSB`, `RPLP0`, `PPIA`, `GAPDH`, `ACTB`) across `UNT`, `VEH-DMSO`, and `Panobinostat` pilot samples; select **`>= 2` genes with lowest geNorm/NormFinder stability M-value** unaffected by HDAC inhibition. **Do NOT normalize to a single unverified housekeeping gene.**

### Assay QC & Controls
- **Primer design:** Exon-spanning where feasible; avoid pseudogenes; verify efficiency `90–110%` via 5-point cDNA standard curve (`R^2 >= 0.99`), single melt-curve peak, and single amplicon band.
- **Required controls:** No-RT (`-RT`) control (genomic DNA check), no-template control (`NTC`), matched `VEH-DMSO` and `UNT` controls on the same plate.
- **Technical replicates:** Triplicate wells per biological replicate; collapse to arithmetic mean `Cq` only if `SD <= 0.3` cycles (flag and inspect outliers > `0.3`). Keep undetermined cycles explicit as `ND`/`NaN` (never impute `0`).
- **Bulk RNA-seq option (Stage 2 mechanistic confirmation):** Poly(A)+ paired-end sequencing aligned to `GRCh38` / `GENCODE`; **retain raw gene-level integer counts** for `DESeq2` (`~ replicate + condition`). Preserve full unfiltered count matrix, `FASTQ` checksums, and software versions. Do **not** archive VST-only tables.

---

## 2. Tier B — Surface Protein Quantification (Primary Endpoint: Flow Cytometry)

### Recommended Antibody Clone Verification Strategy
*(Verify exact catalog numbers, lot certificates, fluorophore conjugates, and instrument laser/filter compatibility with your flow core before ordering — avoid spectral spillover into high-autofluorescence channels.)*

| Target | Epitope / Clone Requirement | Rationale & Warning | Positive Reactivity Control |
| --- | --- | --- | --- |
| **`CD19`** | **`FMC63`** (CAR-relevant extracellular epitope) + optional non-competing pan-`CD19` clone (e.g., `SJ25C1` or `HIB19`) | Confirms **CAR-accessible** epitope; compare against `GSE302493` note (`SJ25C1` used in baseline AbSeq; clones can differ in steric/splicing sensitivity!) | Healthy donor B-cells |
| **`CD22`** | Extracellular domain mAb **non-competing** with planned CD22 CAR scFv (confirm epitope if extending to Stage 3 `CD22` CAR-T) | Avoids blocking/competition artifacts during post-co-culture staining | Healthy donor B-cells |
| **`CD20` (`MS4A1`)** | Validated extracellular `CD20` mAb (e.g., `2H7` or rituximab-like epitope, matching Stage 3 CAR target if extended) | **Mandatory `AB-POS` check:** baseline `MS4A1` surface is `ND (0/3)` in `KOPN-8/REH/SEM` (`PXD016800`) | Healthy donor B-cells |
| **`CD33`** | Validated extracellular `CD33` mAb (e.g., `WM53` — matches `GSE302493` AbSeq epitope — or `P67.6`) | Tracks collateral `CD33` loss sentinel seen in `SEM` (`GSE78234` `-0.6273`) | Myeloid control (`THP-1` or `U937`) |
| **`CD276` (`B7-H3`)** *(optional)* | Validated anti-`CD276` extracellular mAb | Monitors immune-checkpoint induction risk | Confirmed `CD276+` reference cell line |

### Mandatory Fluorescence Controls & Sequential Gating Hierarchy
1. **Controls per batch/run:**
   - Unstained cells (separately for `VEH-DMSO` and `Panobinostat`-treated cells — HDACi shifts autofluorescence!)
   - Single-stain compensation beads (or cells for viability dye)
   - **Fluorescence-minus-one (`FMO`)** controls for each target antigen channel (especially critical for dim `MS4A1` and `CD276`)
   - **Matched isotype controls** (same host species, isotype, fluorophore, protein concentration) matched to both `VEH-DMSO` and `Panobinostat` arms
   - **Fixable viability dye (`FVD`) or `7-AAD` / `DAPI`** (live-cell gating)
   - **Calibration beads:** `Quantibrite PE` (if primary antigen target is in `PE` channel) or equivalent `MESF` bead set run at identical cytometer voltages on the **same day**
   - **`AB-POS`** and **`KO-NEG`** (`REH`/`SEM` isogenic null control)
2. **Sequential Gating Strategy (record exact % retained at every gate):**
   - `FSC-A` vs `SSC-A` (exclude debris) ->
   - `FSC-H` vs `FSC-A` (singlets; exclude doublets) ->
   - `Viability Dye-negative` (**live singlets; `>= 10,000` live events minimum per tube, target `25,000–50,000`**) ->
   - Target antigen gate (set using `FMO` 99th percentile on matched condition) ->
   - Export: `% positive`, raw `gMFI`, isotype/FMO-subtracted `Delta gMFI`, **`MESF` molecules/cell**, and **`FSC-A`-normalized density index** (`MESF / median FSC-A^2`).
3. **Optional Mechanistic Bridge (NOT Surface Endpoint):** Total whole-cell lysate Western blot (`CD22`, `MS4A1`, `CD19`, `H3K27ac`, normalized to total-protein lane stain) distinguishes transcriptional/translation block from intracellular retention or glycosylation shifts. Clearly label lysate results **`TOTAL PROTEIN — NOT CELL SURFACE`**.

---

## 3. Tier C — Cell Health Assays (Run at Every Harvest)

| Assay | Readout | Purpose & Key Control |
| --- | --- | --- |
| **CellTiter-Glo (ATP luminescence)** | Relative metabolic viability (`% of matched VEH-DMSO`) | Dose-response curve fitting (`IC50`, `IC30`); subtract media-only blank per plate; pair with membrane-integrity dye because HDACi shifts metabolism |
| **Annexin V / 7-AAD (or FVD)** | `% live (AnnV-/7AAD-)`, `% early apoptotic (AnnV+/7AAD-)`, `% late apoptotic/necrotic` | Enforces `>= 70%` live-cell gate; calibrated with `CYTO-POS` staurosporine control |
| **Live Cell Count & Proliferation** | Viable `cells/mL`, doubling rate, `% growth inhibition` | Separates cytostatic arrest from cytotoxic lysis; tracks cell swelling (`median FSC-A` ratio) |

---

## 4. Tier D — Functional CAR-T Cytotoxicity Assay (Conditional Stage 3 Only)

- **Washout Verification:** Centrifuge `2x`, wash in drug-free complete media (`>= 10x` volume), confirm conditioned washout supernatant does not reduce `UTD` / CAR-T viability over `24 h`.
- **Pre-Co-Culture Surface Check:** Run Tier B flow cytometry (`CD22`, `MS4A1`, `CD19`, `CD33`) on target cells **immediately prior to co-culture** to confirm post-washout antigen persistence.
- **Matrix Design:**

| Target Condition | Effector | E:T Ratios | Timepoints | Readouts |
| --- | --- | --- | --- | --- |
| `VEH-DMSO` B-ALL | Antigen-specific CAR-T | `0.25:1, 0.5:1, 1:1, 2:1` | `18 h`, `24 h` (opt. `48 h`) | `% specific lysis`, `IFN-gamma`, `IL-2` |
| `Panobinostat`-washed B-ALL | Antigen-specific CAR-T | `0.25:1, 0.5:1, 1:1, 2:1` | `18 h`, `24 h` (opt. `48 h`) | `% specific lysis`, `IFN-gamma`, `IL-2` |
| `VEH-DMSO` B-ALL | Donor-matched **`UTD`** | `0.25:1, 0.5:1, 1:1, 2:1` | `18 h`, `24 h` | Background non-CAR lysis control |
| `Panobinostat`-washed B-ALL | Donor-matched **`UTD`** | `0.25:1, 0.5:1, 1:1, 2:1` | `18 h`, `24 h` | Controls for residual drug sensitization / alloreactivity |
| Target-only (`0:1`) | None | `0:1` | `18 h`, `24 h` | Spontaneous target death denominator |
| `KO-NEG` (`CD22-/-` or `MS4A1-/-` or `CD19-/-`) | CAR-T and `UTD` | `1:1, 2:1` | `18 h`, `24 h` | Antigen-specificity proof (should abolish CAR-T excess lysis) |

- **Donor Requirement:** `>= 2` independent healthy human T-cell donors (modeled as blocking/random effect); donor-specific transduction efficiency (`% CAR+`) matched by diluting effector input with matched `UTD` so total T-cell numbers remain constant.

---

## 5. Sample-Tracking & Reporting Templates (Blank — Copy for Lab Use)

### Template A: Sample-ID Schema & Tracking Log
Format: `<CELL>_<BATCH>_<BR>_<COND>_<DOSE>_<TIME>_<ASSAY>`  
Example (illustrative format only, NOT real data): `KOPN8_B01_BR1_PANO_5nM_24h_FLOW`

| `blind_run_id` | `sample_id` | `pairing_id` | `cell_line` | `passage` | `batch_id` | `bio_rep_id` | `condition` | `dose_nM` | `time_h` | `washout_h` | `drug_lot` | `dmso_pct` | `plate_well` | `operator` | `date_utc` | `qc_pass_flag` | `notes` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `<TBD>` | `<TBD>` | `<TBD>` | `<TBD>` | `<TBD>` | `<TBD>` | `<TBD>` | `<TBD>` | `<TBD>` | `<TBD>` | `<TBD>` | `<TBD>` | `<TBD>` | `<TBD>` | `<TBD>` | `<TBD>` | `<TBD>` | `<TBD>` |

### Template B: Blinded Quantitative Return CSV Header (One File Per Modality — Never Combine!)
- **Tier A (`rna_rtqpcr_results.csv`):**  
  `blind_run_id,sample_id,pairing_id,cell_line,bio_rep_id,condition,dose_nM,time_h,gene_symbol,tech_rep_cq_1,tech_rep_cq_2,tech_rep_cq_3,mean_cq,sd_cq,ref_geomean_cq,delta_cq,undetermined_flag,qc_notes`
- **Tier B (`surface_flow_results.csv`):**  
  `blind_run_id,sample_id,pairing_id,cell_line,bio_rep_id,condition,dose_nM,time_h,washout_h,target_antigen,antibody_clone,fluorophore,live_singlet_events,pct_positive_fmo,gmfi_raw,gmfi_isotype_or_fmo,mesf_bgsub,median_fsc_a,fsc_normalized_density_index,fcs_filename,fcs_sha256,qc_notes`
- **Tier C (`cell_health_results.csv`):**  
  `blind_run_id,sample_id,pairing_id,cell_line,bio_rep_id,condition,dose_nM,time_h,ctg_pct_vehicle,annv_neg_7aad_neg_pct,early_apop_pct,late_apop_pct,live_cells_per_ml,proliferation_ratio_vs_veh,viability_gate_ge_70_pass,qc_notes`
- **Tier D (`cart_cytotoxicity_results.csv`):**  
  `blind_run_id,sample_id,pairing_id,cell_line,target_antigen,bio_rep_id,donor_id,effector_type,car_transduction_pct,et_ratio,coculture_h,pre_coculture_mesf,pct_specific_lysis,ifng_pg_ml,il2_pg_ml,qc_notes`
