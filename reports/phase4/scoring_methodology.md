# Six-Pillar Integrated Scoring Methodology

- **Generated UTC:** 2026-12-13T14:24:59Z
- **Normalization:** Clipped linear [0.0, 1.0] per pillar (`config/scoring_config.yaml`).
- **Missing Evidence Rule:** Missing assays score `0.0` (never converted to positive evidence).
- **Surface Restoration Cap:** Because paired perturbation-to-surface-CD19 protein validation is absent in current public datasets, composite priority indices are strictly capped at `0.70` (`missing_surface_protein_cap`).
- **CellGemma Out-of-Context Discount:** CellGemma carries weight `0.0` unless executed, and `50%` discount if run in an out-of-context non-B-ALL decoder.
- **Non-Clinical Disclaimer:** This composite index prioritizes biological hypotheses for wet-lab validation; it is NOT a probability of clinical efficacy or biological causality.

## Primary Pillar Weights

| Pillar | Weight |
| --- | ---: |
| `pillar1_mechanism` | 0.15 |
| `pillar2_regulator` | 0.25 |
| `pillar3_protein_validation` | 0.15 |
| `pillar4_safety_selectivity` | 0.20 |
| `pillar5_secondary_escape` | 0.10 |
| `pillar6_validation` | 0.15 |
