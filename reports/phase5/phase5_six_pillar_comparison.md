# Phase 5 Six-Pillar Comparison Report (Phase 4 vs. Phase 5)

- **Generated UTC:** 2026-12-13T16:21:19Z
- **CellGemma Inference Executed:** `False` (out-of-context weights never inflated into B-ALL scores).
- **Versioned Preservation:** All original Phase 4 scores (`reports/phase4/`) remain untouched and are shown alongside Phase 5 updates.

## Pillar-by-Pillar Delta Summary

| Pillar | Inherited from Phase 2-4 | New Phase 5 Evidence | Key Limitation Remaining | Confidence / Impact |
| --- | --- | --- | --- | --- |
| **Pillar 1 (Mechanisms)** | 7-layer scores + somatic mutations (`OmicsCNGene` skipped) | DepMap `OmicsAbsoluteCNGene.csv` (227.75 MB) for 19/20 genes + CN-vs-RNA correlation + `GSE225754` `shIKZF1` B-ALL | `BTK` omitted from autosome Absolute CN; CNV correlation is non-causal | Moderate-High; differentiates diploid vs deleted B-ALL models |
| **Pillar 2 (Regulators)** | `GSE191007` KOs (`ZNF143`/`NUDT21`), `GSE130819`, DepMap Chronos | `GSE225754` `IKZF1` KD across NALM6/REH/SUP-B15 + Phase 5 CellGemma compatibility/plan audit | Direct B-ALL overexpression/KO lacking for `PAX5`/`SPPL3`; CellGemma not run on local CPU | High for `ZNF143`/`IKZF1` RNA effect; viability caveat for `SRSF3`/`NUDT21` |
| **Pillar 3 (Protein)** | Stratified `DepMap` RNA -> `CCLE` total proteome -> `PXD016800` surfaceome | Re-verified 20-gene HPA subcellular annotations; confirmed zero new cohorts include paired drug surfaceome | **No paired perturbation surface CD19 protein flow/MS in any GEO dataset** | Surface cap (`<=0.70`) retained across all candidates |
| **Pillar 4 (Safety)** | 11-gene HPA export (`EBF1/BTK/SYK/EZH2/RHOA/IKZF1/TCF3` defaulted to `0.45`) | **Full 20-gene HPA RNA/Immune/IHC extraction**; flagged ubiquitous `RHOA`/`CUL1`/`SRSF3`/`NUDT21` (`46` tissues >=10 nTPM), `EZH2`/`SYK` IHC, `IKZF1` (`T/NK 46.9 nTPM`), & `EBF1` (`6` non-lymph tissues, `T/NK 0.1 nTPM`, missing IHC TSV) | Preclinical tissue/immune selectivity screen ONLY; not clinical safety | **Major refinement**: `BTK` & `EBF1` reranked transparently |
| **Pillar 5 (Secondary Escape)** | Co-expression & `GSE191007` `CD22/MS4A1/CD79A/CD72` shifts | Tested `CD19, CD22, MS4A1, CD79A, CD72, CD276` across `GSE78234`, `GSE34880`, `GSE225754`, `GSE304223` + DepMap CN | RNA shifts in HDACi/KD cohorts cannot prove surface epitope preservation | Confirms discordant/lineage-coupled multi-antigen behavior |
| **Pillar 6 (Validation)** | `GSE153670`, `GSE153697` (N=1), `GSE255306` (n=1), `GSE309375`, `DepMap` | Added 4 independent human B-ALL GEO cohorts (`GSE225754`, `GSE78234`, `GSE34880`, `GSE304223`) excluding AML/T-ALL comparators | No B-ALL CellGemma decoder exists; `GSE229617` (722 MB) excluded under size limit | Zero CellGemma leakage; real independent B-ALL perturbation check |

## Top Candidate Ranking Comparison (Phase 4 -> Phase 5, Capped <= 0.70)

| P5 Rank | P4 Rank | Shift | Gene | P4 Index | P5 Index | Delta | P4 Safety (20-gene) | Evidence Update |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | --- |
| 1 | 1 | 0 | `PAX5` | 0.684 | 0.693 | +0.009 | 1.00 | Retained Phase 4 HPA/Chronos safety |
| 2 | 2 | 0 | `EBF1` | 0.540 | 0.625 | +0.085 | 0.80 | Replaced missing 0.45 with real 20-gene HPA (6 non-lymph tissues >=10 nTPM, T/NK=0.1 nTPM) |
| 3 | 7 | +4 | `BTK` | 0.457 | 0.579 | +0.122 | 1.00 | Replaced missing 0.45 with real 20-gene HPA (2 non-lymph tissues >=10 nTPM, T/NK=0.3 nTPM) |
| 4 | 3 | -1 | `ZNF143` | 0.534 | 0.549 | +0.015 | 0.25 | Retained Phase 4 HPA/Chronos safety |
| 5 | 4 | -1 | `PRDX1` | 0.506 | 0.506 | +0.000 | 0.45 | Retained Phase 4 HPA/Chronos safety |
| 6 | 15 | +9 | `IKZF1` | 0.392 | 0.500 | +0.107 | 0.60 | Replaced missing 0.45 with real 20-gene HPA (4 non-lymph tissues >=10 nTPM, T/NK=46.9 nTPM) |
| 7 | 5 | -2 | `CD81` | 0.483 | 0.472 | -0.011 | 0.35 | Replaced missing 0.45 with real 20-gene HPA (46 non-lymph tissues >=10 nTPM, T/NK=34.1 nTPM) |
| 8 | 6 | -2 | `EZR` | 0.464 | 0.464 | +0.000 | 0.45 | Retained Phase 4 HPA/Chronos safety |
| 9 | 9 | 0 | `TCF3` | 0.445 | 0.460 | +0.015 | 0.45 | Replaced missing 0.45 with real 20-gene HPA (44 non-lymph tissues >=10 nTPM, T/NK=4.3 nTPM) |
| 10 | 10 | 0 | `SYK` | 0.414 | 0.459 | +0.045 | 0.60 | Replaced missing 0.45 with real 20-gene HPA (16 non-lymph tissues >=10 nTPM, T/NK=30.2 nTPM) |
| 11 | 18 | +7 | `EZH2` | 0.350 | 0.455 | +0.105 | 0.90 | Replaced missing 0.45 with real 20-gene HPA (2 non-lymph tissues >=10 nTPM, T/NK=6.6 nTPM) |
| 12 | 8 | -4 | `KCNMB3` | 0.453 | 0.453 | +0.000 | 0.45 | Retained Phase 4 HPA/Chronos safety |
| 13 | 12 | -1 | `SPPL3` | 0.402 | 0.411 | +0.009 | 0.50 | Retained Phase 4 HPA/Chronos safety |
| 14 | 11 | -3 | `CD79B` | 0.409 | 0.409 | +0.000 | 0.45 | Retained Phase 4 HPA/Chronos safety |
| 15 | 13 | -2 | `SPI1` | 0.401 | 0.401 | +0.000 | 0.45 | Retained Phase 4 HPA/Chronos safety |
