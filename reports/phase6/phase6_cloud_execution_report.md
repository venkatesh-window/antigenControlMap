# Phase 6 Cloud Execution & CellGemma Readiness Report

- **Generated UTC:** 2026-12-13T16:59:50Z
- **Model & Pinned Revision:** `google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76` (`Gemma4ForCausalLM`, `gemma4_text`, `transformers >= 5.18.0` required)
- **Platform:** `local_cpu_or_workstation` | **CUDA GPU:** `False` (None) | **RAM:** `15.64 GB` | **Free Disk:** `189.56 GB`
- **Weights Downloaded:** `False` | **Inference Executed:** `False`
- **Executed / Planned Perturbations:** `0 / 13` (`6` genetic KDs, `7` SMILES compounds)
- **Out-of-Context Decoders:** genetic=`jurkat` (T-ALL CRISPRi), drug=`tahoe` (solid tumors); `b_all_decoder_exists=False`
- **Input Scale Alignment:** `log2_to_10k_log1p_aligned` on `GSE191007 BCP-ALL sgROSA control median (n=12)`
- **Execution / Gate Note:** Hardware gate blocked GPU inference: CUDA GPU unavailable; transformers not installed

## Perturbation-Level Execution Table

| Perturbation ID | Type | Target | Decoder (Out-of-Context) | SMILES Valid | Execution Status |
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
