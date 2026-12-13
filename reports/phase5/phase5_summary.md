# Phase 5 Executive Summary

- **Generated UTC:** 2026-12-13T16:21:20Z
- **Platform:** `local_cpu_or_workstation` | **CUDA GPU:** `False` (None) | **RAM:** `15.64 GB`
- **CellGemma Inference Executed:** `False` (`0/13`, Weights Downloaded: `False`)
- **DepMap Absolute Copy Number (227.75 MB):** Covered `19/20` panel genes cleanly across lymphoid (`220`) and B-ALL cell lines.
- **HPA Expanded Safety:** Covered **all `20/20` genes** across normal tissues, immune cells (B vs T/NK), and IHC protein records.
- **Independent B-ALL GEO Validation:** Processed `GSE225754` (`IKZF1` shRNA B-ALL), `GSE78234` (`Panobinostat` B-ALL), `GSE34880` (`Vorinostat` childhood ALL), and `GSE304223` (`Albendazole` NALM6).

## Top Updated Integrated Candidates (Phase 5 vs. Phase 4, <= 0.70 Surface Cap)

| P5 Rank | P4 Rank | Gene | P4 Index | P5 Index | Delta | Note |
| ---: | ---: | --- | ---: | ---: | ---: | --- |
| 1 | 1 | `PAX5` | 0.684 | 0.693 | +0.009 | Retained Phase 4 HPA/Chronos safety |
| 2 | 2 | `EBF1` | 0.540 | 0.625 | +0.085 | Replaced missing 0.45 with real 20-gene HPA (6 non-lymph tissues >=10 nTPM, T/NK=0.1 nTPM) |
| 3 | 7 | `BTK` | 0.457 | 0.579 | +0.122 | Replaced missing 0.45 with real 20-gene HPA (2 non-lymph tissues >=10 nTPM, T/NK=0.3 nTPM) |
| 4 | 3 | `ZNF143` | 0.534 | 0.549 | +0.015 | Retained Phase 4 HPA/Chronos safety |
| 5 | 4 | `PRDX1` | 0.506 | 0.506 | +0.000 | Retained Phase 4 HPA/Chronos safety |
