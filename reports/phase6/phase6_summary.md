# Phase 6 Final Research Package Summary

- **Generated UTC:** 2026-12-13T17:00:29Z
- **Execution Environment:** `local_cpu_or_workstation` | **GPU:** `None` (`cuda=False`)
- **CellGemma Inference Executed:** `False` (`0/13`, Weights Downloaded: `False`)
- **New Independent B-ALL Cohorts Audited:** `GSE212591` (Aza/Dec, n=54), `GSE176418` (CAR-T scRNA, n=728 cells), `GSE302493` (BCP-ALL PDX paired scRNA+AbSeq `CD19:SJ25C1`/`CD22`/`CD81`), `GSE221273` (MALT1 MI-2 across 12 lines, n=24); `GSE169152` rejected (`98.8%` corrupted locale decimals).
- **Wet-Lab Status:** **Not executed** (future collaborating protocol only).

## Consolidated Six-Pillar Top 5 Candidates (Capped <= 0.70)

| P6 Rank | P5 Rank | P4 Rank | Gene | P4 | P5 | P6 Index | Sensitivity Rank Range | Key Evidence / Constraint |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- |
| 1 | 1 | 1 | `PAX5` | 0.684 | 0.693 | 0.693 | 1-1 | Retained Phase 5 CN/HPA/GEO evidence |
| 2 | 2 | 2 | `EBF1` | 0.540 | 0.625 | 0.625 | 2-2 | Retained Phase 5 CN/HPA/GEO evidence |
| 3 | 3 | 7 | `BTK` | 0.457 | 0.579 | 0.579 | 3-4 | Retained Phase 5 CN/HPA/GEO evidence |
| 4 | 4 | 3 | `ZNF143` | 0.534 | 0.549 | 0.549 | 3-7 | Retained Phase 5 CN/HPA/GEO evidence |
| 5 | 5 | 4 | `PRDX1` | 0.506 | 0.506 | 0.506 | 5-6 | Retained Phase 5 CN/HPA/GEO evidence |

## Strict 7-Tier Focus Drug Evidence Audit

| Compound | Target | SMILES Valid | P6 Tier | P6 Score | B-ALL Tested Cohort & Finding |
| --- | --- | --- | --- | ---: | --- |
| `TIRABRUTINIB` | `BTK` | True | Mechanistic hypothesis | 0.418 | BTK hypothesis unverified experimentally: GSE169152 Ibrutinib B-ALL matrix excluded due to 98.8% corrupted decimals; no surface assay. |
| `Tirabrutinib (hydrochloride)` | `BTK` | True | Mechanistic hypothesis | 0.358 | BTK hypothesis unverified experimentally: GSE169152 Ibrutinib B-ALL matrix excluded due to 98.8% corrupted decimals; no surface assay. |
| `Tucidinostat` | `HDAC1` | True | Mechanistic hypothesis | 0.333 | No experimental B-ALL CD19 drug perturbation or surface assay available. |
| `Belinostat` | `HDAC6` | True | Mechanistic hypothesis | 0.333 | No experimental B-ALL CD19 drug perturbation or surface assay available. |
| `5-Azacytidine` | `DNMT1` | True | Mechanistic hypothesis | 0.333 | GSE212591 (6 KMT2A-r ALL lines): CD19 LFC=+0.082 (FDR=0.976) |
| `Decitabine` | `DNMT1` | True | Mechanistic hypothesis | 0.333 | GSE212591 (6 KMT2A-r ALL lines): CD19 LFC=+0.219 (FDR=1.000) |
| `FLUDARABINE` | `IKZF1` | False | Mechanistic hypothesis | 0.324 | No experimental B-ALL CD19 drug perturbation or surface assay available. |
| `IMATINIB` | `IKZF1` | False | Mechanistic hypothesis | 0.324 | No experimental B-ALL CD19 drug perturbation or surface assay available. |
| `Fostamatinib (disodium hexahydrate)` | `SYK` | True | Mechanistic hypothesis | 0.276 | No experimental B-ALL CD19 drug perturbation or surface assay available. |
| `Panobinostat` | `HDAC1` | True | Mechanistic hypothesis | 0.258 | GSE78234 (SEM/KOPN8/REH B-ALL): CD19 LFC=-0.097 (FDR=0.890) |
