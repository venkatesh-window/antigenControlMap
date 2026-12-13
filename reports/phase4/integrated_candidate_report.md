# Integrated Six-Pillar Candidate Prioritization Report

- **Generated UTC:** 2026-12-13T14:24:59Z
- **CellGemma Inference Included:** False
- **Important Caveat:** All candidates have `surface_restoration_cap_applied=True` because public paired surface-CD19 perturbation measurements are not yet available.

## 1. Integrated Candidate Ranking

| Rank | Gene | Priority 5 | Index (0-1) | P1 | P2 | P3 | P4 Safety | P5 | P6 | Min-Max Rank (Sensitivity) | Risk / Limitation |
| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| 1 | `PAX5` | True | 0.684 | 0.85 | 0.45 | 0.53 | 1.00 | 0.58 | 0.70 | 1-1 | Lineage-restricted profile (preclinical RNA/IHC only; NOT clinical safety proof) |
| 2 | `EBF1` | False | 0.540 | 0.85 | 0.34 | 0.50 | 0.45 | 0.58 | 0.70 | 2-3 | HPA_HEALTHY_DATA_NOT_EXPORTED (requires HPA lookup) |
| 3 | `ZNF143` | True | 0.534 | 0.85 | 0.54 | 0.51 | 0.25 | 0.48 | 0.65 | 2-6 | PAN_ESSENTIAL (Chronos=-0.55); EXPRESSED_IN_T_NK_CELLS (max=28.1 nTPM; CAR-T fratricide/fitness caution); BROAD_TRANSCRIPTIONAL_DISRUPTION (8625 FDR<0.05 genes upon KO) |
| 4 | `PRDX1` | False | 0.506 | 0.85 | 0.23 | 0.50 | 0.45 | 0.35 | 0.80 | 3-4 | HPA_HEALTHY_DATA_NOT_EXPORTED (requires HPA lookup) |
| 5 | `CD81` | False | 0.483 | 0.62 | 0.40 | 0.55 | 0.45 | 0.35 | 0.55 | 5-7 | HPA_HEALTHY_DATA_NOT_EXPORTED (requires HPA lookup) |
| 6 | `EZR` | False | 0.464 | 0.62 | 0.20 | 0.50 | 0.45 | 0.35 | 0.80 | 4-7 | HPA_HEALTHY_DATA_NOT_EXPORTED (requires HPA lookup) |
| 7 | `BTK` | False | 0.457 | 0.85 | 0.19 | 0.50 | 0.45 | 0.50 | 0.45 | 5-8 | HPA_HEALTHY_DATA_NOT_EXPORTED (requires HPA lookup) |
| 8 | `KCNMB3` | False | 0.453 | 0.85 | 0.20 | 0.25 | 0.45 | 0.35 | 0.75 | 6-10 | HPA_HEALTHY_DATA_NOT_EXPORTED (requires HPA lookup) |
| 9 | `TCF3` | False | 0.445 | 0.85 | 0.14 | 0.45 | 0.45 | 0.58 | 0.45 | 8-9 | HPA_HEALTHY_DATA_NOT_EXPORTED (requires HPA lookup) |
| 10 | `SYK` | False | 0.414 | 0.85 | 0.17 | 0.50 | 0.45 | 0.50 | 0.20 | 9-13 | HPA_HEALTHY_DATA_NOT_EXPORTED (requires HPA lookup) |
| 11 | `CD79B` | False | 0.409 | 0.62 | 0.20 | 0.50 | 0.45 | 0.35 | 0.45 | 11-15 | HPA_HEALTHY_DATA_NOT_EXPORTED (requires HPA lookup) |
| 12 | `SPPL3` | True | 0.402 | 0.45 | 0.15 | 0.55 | 0.50 | 0.55 | 0.40 | 10-16 | UBIQUITOUS_NORMAL_EXPRESSION (46 non-lymphoid tissues >=10 nTPM) |
| 13 | `SPI1` | False | 0.401 | 0.85 | 0.20 | 0.45 | 0.45 | 0.35 | 0.20 | 10-16 | HPA_HEALTHY_DATA_NOT_EXPORTED (requires HPA lookup) |
| 14 | `RHOA` | False | 0.394 | 0.62 | 0.07 | 0.50 | 0.45 | 0.50 | 0.45 | 12-15 | HPA_HEALTHY_DATA_NOT_EXPORTED (requires HPA lookup) |
| 15 | `IKZF1` | False | 0.392 | 0.85 | 0.05 | 0.50 | 0.45 | 0.58 | 0.20 | 12-15 | HPA_HEALTHY_DATA_NOT_EXPORTED (requires HPA lookup) |

## 2. Weight Sensitivity Analysis

| Weighting Preset | Spearman rho vs Primary | Top Candidate | Top-3 Overlap | Max Rank Shift | Stability Note |
| --- | ---: | --- | ---: | ---: | --- |
| `primary` | 1.000 | `PAX5` | 3/3 | 0 | Stable top ranking |
| `equal_weights` | 0.951 | `PAX5` | 3/3 | 5 | Sensitive to pillar weight changes (max shift=5 positions) |
| `experimental_perturbation_heavy` | 0.965 | `PAX5` | 3/3 | 4 | Sensitive to pillar weight changes (max shift=4 positions) |
| `safety_and_selectivity_conservative` | 0.964 | `PAX5` | 2/3 | 3 | Sensitive to pillar weight changes (max shift=3 positions) |
| `surface_protein_strict` | 0.982 | `PAX5` | 3/3 | 3 | Sensitive to pillar weight changes (max shift=3 positions) |
