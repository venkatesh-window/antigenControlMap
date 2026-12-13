# Pillar 5: Secondary Antigen Escape & Multi-Antigen Co-Regulation Report

- **Generated UTC:** 2026-12-13T14:24:59Z
- **Scope:** Investigates CD22, MS4A1/CD20, CD79A, CD72, and CD276 alongside CD19.
- **Scientific Guardrail:** Restoring CD19 RNA does NOT guarantee surface preservation of secondary CAR-T antigens, and future evolutionary escape cannot be fully predicted computationally.

## 1. Secondary Antigen Panel Overview

| Antigen | DepMap r vs CD19 | GSE153670 r | GSE153697 CD19neg vs pos | GSE255306 Res vs Par | CCLE Total Prot N | PXD016800 Surface N | Escape Summary |
| --- | ---: | ---: | --- | --- | ---: | ---: | --- |
| `CD19` | 1.000 | 1.000 | CD19neg - CD19pos pseudobulk log2FC = -2.146 | Resistant - Parental log2FC = -1.475 | 54 | 27 | Primary CAR-T target reference |
| `CD22` | 0.763 | 0.367 | CD19neg - CD19pos pseudobulk log2FC = -1.606 | Resistant - Parental log2FC = -0.682 | 170 | 27 | Strong positive CD19 lineage co-expression in lymphoid RNA; dual loss risk in PAX5/EBF1-low states |
| `MS4A1` | 0.684 | 0.274 | CD19neg - CD19pos pseudobulk log2FC = -1.848 | Resistant - Parental log2FC = +0.714 | 81 | 9 | Strong positive CD19 lineage co-expression in lymphoid RNA; dual loss risk in PAX5/EBF1-low states |
| `CD79A` | 0.761 | 0.515 | CD19neg - CD19pos pseudobulk log2FC = -1.767 | Resistant - Parental log2FC = -0.796 | 126 | 15 | Strong positive CD19 lineage co-expression in lymphoid RNA; dual loss risk in PAX5/EBF1-low states |
| `CD72` | 0.709 | 0.447 | CD19neg - CD19pos pseudobulk log2FC = -1.489 | Resistant - Parental log2FC = -1.098 | 54 | 26 | Strong positive CD19 lineage co-expression in lymphoid RNA; dual loss risk in PAX5/EBF1-low states |
| `CD276` | -0.262 | -0.191 | CD19neg - CD19pos pseudobulk log2FC = +0.041 | Resistant - Parental log2FC = +0.000 | 375 | 6 | Inverse RNA correlation with CD19; broad non-lymphoid expression caution |

## 2. Candidate Perturbation Multi-Antigen Divergence

| Gene | Score (0-1) | BCP-ALL CD19 LFC | CD22 LFC | MS4A1 LFC | CD79A LFC | CD72 LFC | Divergence Flag | Assessment |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| `NUDT21` | 0.860 | +0.62 | +0.12 | +3.31 | +0.23 | +0.96 | False | BCP-ALL KO (697/NALM6/Reh) raises CD19 (+0.62), MS4A1 (+3.31), CD72 (+0.96) with minor CD22/CD79A line variance (HG3/TMD8 opposite). |
| `CD19` | 0.720 | NA | NA | NA | NA | NA | False | Direct B-cell surface target antigen (CD19/CD22/MS4A1/CD79A correlated r=0.68-0.76 in DepMap lymphoid) |
| `MS4A1` | 0.720 | NA | NA | NA | NA | NA | False | Direct B-cell surface target antigen (CD19/CD22/MS4A1/CD79A correlated r=0.68-0.76 in DepMap lymphoid) |
| `CD79A` | 0.720 | NA | NA | NA | NA | NA | False | Direct B-cell surface target antigen (CD19/CD22/MS4A1/CD79A correlated r=0.68-0.76 in DepMap lymphoid) |
| `CD72` | 0.720 | NA | NA | NA | NA | NA | False | Direct B-cell surface target antigen (CD19/CD22/MS4A1/CD79A correlated r=0.68-0.76 in DepMap lymphoid) |
| `CD22` | 0.720 | NA | NA | NA | NA | NA | False | Direct B-cell surface target antigen (CD19/CD22/MS4A1/CD79A correlated r=0.68-0.76 in DepMap lymphoid) |
| `EBF1` | 0.580 | NA | NA | NA | NA | NA | True | B-lineage master TF strongly co-expressed with CD19/CD22/MS4A1/CD79A/CD72; lineage shift risks multi-antigen loss |
| `IKZF1` | 0.580 | NA | NA | NA | NA | NA | True | B-lineage master TF strongly co-expressed with CD19/CD22/MS4A1/CD79A/CD72; lineage shift risks multi-antigen loss |
| `TCF3` | 0.580 | NA | NA | NA | NA | NA | True | B-lineage master TF strongly co-expressed with CD19/CD22/MS4A1/CD79A/CD72; lineage shift risks multi-antigen loss |
| `PAX5` | 0.580 | NA | NA | NA | NA | NA | True | B-lineage master TF strongly co-expressed with CD19/CD22/MS4A1/CD79A/CD72; lineage shift risks multi-antigen loss |
| `SPPL3` | 0.550 | NA | NA | NA | NA | NA | False | Post-translational glycosphingolipid/membrane protease; RNA-blind for direct secondary surface preservation |
| `RHOA` | 0.500 | NA | NA | NA | NA | NA | False | Pharmacologically tractable B-cell signaling / epigenetic factor; dual CD19/CD22 surface impact untested in Phase 2 KO |
| `SYK` | 0.500 | NA | NA | NA | NA | NA | False | Pharmacologically tractable B-cell signaling / epigenetic factor; dual CD19/CD22 surface impact untested in Phase 2 KO |
| `BTK` | 0.500 | NA | NA | NA | NA | NA | False | Pharmacologically tractable B-cell signaling / epigenetic factor; dual CD19/CD22 surface impact untested in Phase 2 KO |
| `EZH2` | 0.500 | NA | NA | NA | NA | NA | False | Pharmacologically tractable B-cell signaling / epigenetic factor; dual CD19/CD22 surface impact untested in Phase 2 KO |
| `ZNF143` | 0.480 | -1.48 | +1.89 | +0.00 | +1.58 | +0.17 | True | Antigen divergence on KO in BCP-ALL: CD19 falls (-1.48), MS4A1 mean LFC is +0.00 (-0.71 697 / -0.48 NALM6 / +1.20 Reh), while CD22 (+1.89) & CD79A (+1.58) rise. |
