# Phase 5 CellGemma Inference Report

- **Generated UTC:** 2026-12-13T16:21:15Z
- **Model:** `google/cellgemma-e4b`
- **Platform:** `local_cpu_or_workstation` | **CUDA GPU:** `False` (None) | **RAM:** `15.64 GB`
- **Weights Downloaded:** `False` | **Inference Executed:** `False`
- **Perturbations Executed / Planned:** `0 / 13` (`6` genetic KDs, `7` SMILES drugs)
- **Selected Out-of-Context Decoders:** genetic=`jurkat` (T-ALL CRISPRi), drug=`tahoe` (solid tumors); `b_all_decoder_exists=False`
- **Rationale / Status:** Hardware gate blocked GPU inference: CUDA GPU unavailable; transformers not installed

## Planned vs. Executed Perturbations & Verified Inputs

| Perturbation ID | Type | Target | Decoder (Out-of-Context) | Verified SMILES Present | Execution Status |
| --- | --- | --- | --- | --- | --- |
| `CRISPR_KD_ZNF143_jurkat` | crispr_kd | `ZNF143` | `jurkat` | N/A (KG genetic) | `skipped_hardware` |
| `CRISPR_KD_NUDT21_jurkat` | crispr_kd | `NUDT21` | `jurkat` | N/A (KG genetic) | `skipped_hardware` |
| `CRISPR_KD_PAX5_jurkat` | crispr_kd | `PAX5` | `jurkat` | N/A (KG genetic) | `skipped_hardware` |
| `CRISPR_KD_SRSF3_jurkat` | crispr_kd | `SRSF3` | `jurkat` | N/A (KG genetic) | `skipped_hardware` |
| `CRISPR_KD_SPPL3_jurkat` | crispr_kd | `SPPL3` | `jurkat` | N/A (KG genetic) | `skipped_hardware` |
| `CRISPR_KD_EBF1_jurkat` | crispr_kd | `EBF1` | `jurkat` | N/A (KG genetic) | `skipped_hardware` |
| `DRUG_Panobinostat_tahoe` | small_molecule | `Panobinostat` | `tahoe` | True | `skipped_hardware` |
| `DRUG_Decitabine_tahoe` | small_molecule | `Decitabine` | `tahoe` | True | `skipped_hardware` |
| `DRUG_5_Azacytidine_tahoe` | small_molecule | `5-Azacytidine` | `tahoe` | True | `skipped_hardware` |
| `DRUG_Tucidinostat_tahoe` | small_molecule | `Tucidinostat` | `tahoe` | True | `skipped_hardware` |
| `DRUG_Belinostat_tahoe` | small_molecule | `Belinostat` | `tahoe` | True | `skipped_hardware` |
| `DRUG_Tirabrutinib_tahoe` | small_molecule | `Tirabrutinib` | `tahoe` | True | `skipped_hardware` |
| `DRUG_Fostamatinib_tahoe` | small_molecule | `Fostamatinib` | `tahoe` | True | `skipped_hardware` |
