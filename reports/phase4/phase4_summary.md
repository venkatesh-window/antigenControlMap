# Phase 4 Executive Research Summary

- **Generated UTC:** 2026-12-13T14:25:01Z
- **Platform:** `local_cpu_or_workstation` | **GPU Available:** `False` (None) | **RAM:** `15.64 GB`
- **CellGemma (`google/cellgemma-e4b`) Inference Executed:** `False` (Weights Downloaded Locally: `False`)
- **Rationale:** execute_model=False; CellGemma Stage 1 inference deferred cleanly per cloud-execution policy.

## Leading Integrated Hypotheses (Experimental & Preclinical Evidence Only, Surface-Cap Applied)

| Rank | Candidate | Index (<=0.70 Cap) | P1 | P2 | P3 | P4 Safe | P5 Esc | P6 Val | Risk / Context Note |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 1 | `PAX5` | 0.684 | 0.85 | 0.45 | 0.53 | 1.00 | 0.58 | 0.70 | Lineage-restricted profile (preclinical RNA/IHC only; NOT clinical safety proof) |
| 2 | `EBF1` | 0.540 | 0.85 | 0.34 | 0.50 | 0.45 | 0.58 | 0.70 | HPA_HEALTHY_DATA_NOT_EXPORTED (requires HPA lookup) |
| 3 | `ZNF143` | 0.534 | 0.85 | 0.54 | 0.51 | 0.25 | 0.48 | 0.65 | PAN_ESSENTIAL (Chronos=-0.55); EXPRESSED_IN_T_NK_CELLS (max=28.1 nTPM; CAR-T fratricide/fitness caution); BROAD_TRANSCRIPTIONAL_DISRUPTION (8625 FDR<0.05 genes upon KO) |
| 4 | `PRDX1` | 0.506 | 0.85 | 0.23 | 0.50 | 0.45 | 0.35 | 0.80 | HPA_HEALTHY_DATA_NOT_EXPORTED (requires HPA lookup) |
| 5 | `CD81` | 0.483 | 0.62 | 0.40 | 0.55 | 0.45 | 0.35 | 0.55 | HPA_HEALTHY_DATA_NOT_EXPORTED (requires HPA lookup) |

## Generated Figures

- `pillar1_mechanism_layers.png`
- `integrated_six_pillar_heatmap.png`
- `pillar4_safety_vs_efficacy_scatter.png`
- `pillar3_rna_total_surface_audit.png`
- `drug_discovery_dgidb_coverage.png`
