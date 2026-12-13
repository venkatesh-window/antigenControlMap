# Pillar 3: RNA-to-Protein Validation Report

- **Generated UTC:** 2026-12-13T14:24:58Z
- **Strict Invariant:** Level A (RNA), Level B (CCLE total-lysate TMT-MS3), and Level C (PXD016800 cell-surface N-glycoprotein enrichment) are strictly separated.
- **Key Finding:** `rna_to_surface_restoration_proven = False` for every regulator/antigen because no perturbation dataset measures post-treatment cell-surface CD19 protein flow/AbSeq.

| Gene | Role | Level A RNA | Level B CCLE Total (n) | RNA vs Total Protein rho | Level C PXD016800 Surface (n/27) | Score (0-1) | HPA Subcellular Location |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| `CD22` | CAR-T surface target/co-receptor | Yes | 170 | 0.710 | 27 | 0.957 | Not in HPA 11-gene JSON panel |
| `CD19` | CAR-T surface target/co-receptor | Yes | 54 | 0.284 | 27 | 0.893 | Not in HPA 11-gene JSON panel |
| `CD72` | CAR-T surface target/co-receptor | Yes | 54 | 0.355 | 26 | 0.892 | Nucleoplasm; Mitochondria |
| `CD79A` | CAR-T surface target/co-receptor | Yes | 126 | 0.460 | 15 | 0.786 | Not in HPA 11-gene JSON panel |
| `CD276` | CAR-T surface target/co-receptor | Yes | 375 | 0.699 | 6 | 0.622 | Vesicles |
| `MS4A1` | CAR-T surface target/co-receptor | Yes | 81 | 0.298 | 9 | 0.595 | Plasma membrane |
| `CD81` | CAR-T surface target/co-receptor | Yes | 366 | NA | 9 | 0.550 | Not in HPA 11-gene JSON panel |
| `SPPL3` | Intracellular regulator/signaling | Yes | 54 | 0.304 | 3 | 0.546 | Vesicles; Plasma membrane |
| `PAX5` | Intracellular regulator/signaling | Yes | 117 | 0.543 | 0 | 0.531 | Nucleoplasm |
| `SRSF3` | Intracellular regulator/signaling | Yes | 375 | 0.101 | 26 | 0.515 | Nucleoplasm |
| `ZNF143` | Intracellular regulator/signaling | Yes | 375 | 0.078 | 4 | 0.512 | Nucleoplasm; Nuclear bodies; Golgi apparatus; Vesicles |
| `NUDT21` | Intracellular regulator/signaling | Yes | 375 | 0.066 | 17 | 0.510 | Nuclear bodies; Centriolar satellite |
| `EBF1` | Intracellular regulator/signaling | Yes | 72 | NA | 26 | 0.500 | Not in HPA 11-gene JSON panel |
| `CD58` | Intracellular regulator/signaling | Yes | 375 | NA | 27 | 0.500 | Not in HPA 11-gene JSON panel |
| `PRDX1` | Intracellular regulator/signaling | Yes | 375 | NA | 27 | 0.500 | Not in HPA 11-gene JSON panel |
| `BTK` | Intracellular regulator/signaling | Yes | 322 | NA | 27 | 0.500 | Not in HPA 11-gene JSON panel |
| `SYK` | Intracellular regulator/signaling | Yes | 375 | NA | 21 | 0.500 | Not in HPA 11-gene JSON panel |
| `CD79B` | Intracellular regulator/signaling | Yes | 152 | NA | 12 | 0.500 | Not in HPA 11-gene JSON panel |
| `EZR` | Intracellular regulator/signaling | Yes | 375 | NA | 24 | 0.500 | Not in HPA 11-gene JSON panel |
| `RUNX1` | Intracellular regulator/signaling | Yes | 375 | NA | 27 | 0.500 | Not in HPA 11-gene JSON panel |
| `CUL1` | Intracellular regulator/signaling | Yes | 375 | NA | 16 | 0.500 | Not in HPA 11-gene JSON panel |
| `IKZF1` | Intracellular regulator/signaling | Yes | 268 | NA | 27 | 0.500 | Not in HPA 11-gene JSON panel |
| `RHOA` | Intracellular regulator/signaling | Yes | 375 | NA | 27 | 0.500 | Not in HPA 11-gene JSON panel |
| `EZH2` | Intracellular regulator/signaling | Yes | 375 | NA | 2 | 0.500 | Not in HPA 11-gene JSON panel |
| `SPI1` | Intracellular regulator/signaling | Yes | 108 | NA | 0 | 0.450 | Not in HPA 11-gene JSON panel |
| `TCF3` | Intracellular regulator/signaling | Yes | 367 | NA | 0 | 0.450 | Not in HPA 11-gene JSON panel |
| `KCNMB3` | Intracellular regulator/signaling | Yes | 0 | NA | 0 | 0.250 | Not in HPA 11-gene JSON panel |
