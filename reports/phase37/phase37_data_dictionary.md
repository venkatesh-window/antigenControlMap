# Phase 37 — Input Data Dictionary (Phase 36 Handoff Schemas)

Source of truth: [schemas.py](file:///c:/Users/gsven/antigenControlMap/src/pipeline/phase37/schemas.py) (aligned verbatim with Phase 36 Template A & B schemas). All input files are opened strictly **read-only**.

---

## 1. `sample_tracking_log.csv` (Required)
- **Primary Key:** `sample_id`
- **Mandatory Columns (`18`):** `blind_run_id`, `sample_id`, `pairing_id`, `cell_line`, `passage` (`int`, `0–200`), `batch_id`, `bio_rep_id`, `condition`, `dose_nM` (`>= 0`), `time_h` (`0–720 h`), `washout_h` (`0–720 h`), `drug_lot`, `dmso_pct` (`0–5.0% v/v`; warns `> 0.1%`), `plate_well`, `operator`, `date_utc`, `qc_pass_flag` (`bool`), `notes`.
- **Optional Columns:** `data_origin`, `is_ko_neg_target` (`bool`).
- **Role:** Master foreign-key registry (`cell_line`, `bio_rep_id`, `pairing_id`, `condition_role`) for all downstream assay tables.

## 2. `rna_rtqpcr_results.csv` (Required — Tier A)
- **Primary Key:** `(sample_id, gene_symbol)`
- **Mandatory Columns (`18`):** `blind_run_id`, `sample_id`, `pairing_id`, `cell_line`, `bio_rep_id`, `condition`, `dose_nM`, `time_h`, `gene_symbol`, `tech_rep_cq_1..3` (`0–60 Cq`, `NaN`/`undetermined` preserved), `mean_cq` (`Cq`), `sd_cq` (`0–30 Cq`), `ref_geomean_cq` (`Cq`), `delta_cq` (`dCq`), `undetermined_flag` (`bool`), `qc_notes`.
- **Optional Columns:** `reference_genes` (semicolon/comma list; checks `>= 2` unique refs when supplied), `primer_efficiency_pct`, `is_reference_gene`.
- **Biological-replicate rule:** Technical replicates (`tech_rep_cq_1..3`) are collapsed per `(cell_line, bio_rep_id, pairing_id, condition_role, dose_nM, time_h, gene_symbol)` before statistical testing.

## 3. `surface_flow_results.csv` (Required — Tier B Primary Endpoint)
- **Primary Key:** `(sample_id, target_antigen, antibody_clone)`
- **Mandatory Columns (`22`):** `blind_run_id`, `sample_id`, `pairing_id`, `cell_line`, `bio_rep_id`, `condition`, `dose_nM`, `time_h`, `washout_h`, `target_antigen`, `antibody_clone`, `fluorophore`, `live_singlet_events` (`int >= 0`), `pct_positive_fmo` (`0–100%`), `gmfi_raw` (`>= 0 MFI`), `gmfi_isotype_or_fmo` (`MFI`), `mesf_bgsub` (`MESF`; `NaN` = `MISSING_CALIBRATION_NOT_ZERO`), `median_fsc_a` (`> 0`), `fsc_normalized_density_index`, `fcs_filename`, `fcs_sha256` (`64-hex`), `qc_notes`.
- **Optional Control Metadata Columns:** `viability_dye_gated`, `singlet_gated`, `fmo_control_present`, `isotype_control_present`, `ab_pos_control_pass`, `ko_neg_control_pass`, `compensation_applied`, `mesf_calibration_performed` (omitted columns warn as `NOT_REPORTED` — never silently assumed `True`).

## 4. `cell_health_results.csv` (Required — Tier C Quality Gate)
- **Primary Key:** `sample_id`
- **Mandatory Columns (`16`):** `blind_run_id`, `sample_id`, `pairing_id`, `cell_line`, `bio_rep_id`, `condition`, `dose_nM`, `time_h`, `ctg_pct_vehicle` (`0–300%`), `annv_neg_7aad_neg_pct` (`0–100%`), `early_apop_pct` (`0–100%`), `late_apop_pct` (`0–100%`), `live_cells_per_ml` (`>= 0`), `proliferation_ratio_vs_veh` (`>= 0`), `viability_gate_ge_70_pass` (`bool`), `qc_notes`.

## 5. `cart_cytotoxicity_results.csv` (Optional — Tier D Functional Endpoint)
- **Primary Key:** `(sample_id, target_antigen, donor_id, effector_type, et_ratio, coculture_h)`
- **Mandatory Columns (`16`):** `blind_run_id`, `sample_id`, `pairing_id`, `cell_line`, `target_antigen`, `bio_rep_id`, `donor_id`, `effector_type` (`CART`, `UTD`, `NONE`), `car_transduction_pct` (`0–100%`), `et_ratio` (`X:Y` or numeric `>= 0`), `coculture_h` (`0–240 h`), `pre_coculture_mesf` (`MESF`), `pct_specific_lysis` (`-50` to `100%`), `ifng_pg_ml` (`>= 0`), `il2_pg_ml` (`>= 0`), `qc_notes`.
- **Optional Columns:** `is_ko_neg_target`, `washout_supernatant_safe`. (`condition_role` and `is_ko_neg_target` are automatically backfilled from `sample_tracking_log.csv` via `sample_id` when omitted.)

## 6. Provenance Class Requirement
Every invocation MUST explicitly specify `data_provenance_class` in `{"REAL_EXPERIMENTAL_DATA", "SYNTHETIC_TEST_FIXTURE"}`. Ambiguous unmarked data are rejected with `IngestionError`.
