# Pillar 6: Independent Validation, Reproducibility, and Anti-Leakage Report

- **Generated UTC:** 2026-12-13T14:24:59Z
- **Leakage Rule:** Same-donor longitudinal timepoints (`GSE153697` T1/T2) and `n=1` comparisons (`GSE255306`) are never treated as independent statistically powered cohorts; `DepMap` RNA and `CCLE` proteomics cell-line overlap is explicitly disclosed.

## 1. Validation Cohort Independence & Sample-Size Audit

| Cohort | Availability | N | Independent Biological Unit | Leakage & Power Assessment |
| --- | --- | ---: | --- | --- |
| `GSE153670` | completed (qc_passed=True) | 27 | 27 pre-CART19 B-ALL patients (19 CR, 8 NR) | Low leakage risk (bulk RNA-seq; not among CellGemma single-cell decoders) |
| `GSE153697` | completed (qc_passed=True) | 4 | 1 unique patient across T1/T2 (4 FACS/hash pseudobulk groups - do NOT treat cells or T1/T2 as independent patients) | Underpowered (N=1 donor; exploratory relapse validation only) |
| `GSE255306` | completed (qc_passed=True) | 2 | 2 REH conditions (n=1 resistant vs n=1 parental - descriptive only) | Underpowered (n=1 vs 1; no variance estimate possible) |
| `GSE309375` | completed (qc_passed=True) | 7 | 7 B-ALL scRNA pseudobulk donor/condition profiles | Independent patient scRNA cohort; donor-level pseudobulk prevents cell-inflation |
| `GSE191007` | completed (qc_passed=True) | 41 | 41 bulk RNA-seq replicates across 5 B-cell lines (697, NALM6, Reh, HG3, TMD8) | Line-stratified BCP-ALL vs lymphoma replicates; distinct from DepMap baseline |
| `GSE130819` | completed (qc_passed=True) | 19112 | 19,112 genes across short-term d1 & long-term d36 Nalm6 CART19 CRISPR screens | CRISPR fitness/surface selection screen; independent of transcriptional cohorts |
| `GSE190841` | completed (qc_passed=True) | 0 | APA DaPars2 ratio perturbation matrix (linked to GSE190844, sgNUDT21) | Mechanistic APA validation supporting Pillar 1/2 (not general CD19 DE expression matrix) |
| `DEPMAP_24Q4_PUBLIC` | completed (qc_passed=True) | 1673 | 186 lymphoid / 136 B-cell cancer cell lines (1,673 total DepMap bulk RNA + Chronos) | Cell line overlap risk with CCLE_PROTEOMICS_2020 (must NOT treat same cell lines as independent without flagging) |
| `CCLE_PROTEOMICS_2020` | completed (qc_passed=True) | 375 | 375 CCLE cell lines (total whole-cell TMT-MS3 protein; partial overlap with DepMap cell lines) | Overlaps DepMap cell line panel (same cell lines, orthogonal proteomics assay) |
| `PXD016800` | completed (qc_passed=True) | 27 | 27 B-cell leukemia/lymphoma cell-surface N-glycoproteome MS samples | Independent surfaceome proteomic cohort (NALM6/REH/etc. B-cell models) |
| `HPA_ANTIGEN_PANEL` | completed (qc_passed=True) | 50 | 50 normal tissues (consensus RNA, 561 rows) + immune cells (209 rows) + IHC (1,009 rows) | Independent normal human reference (selectivity benchmark) |

## 2. Transcriptome-Wide Cross-Dataset Pairwise Concordance (from Phase 3)

| Discovery | Validation | Common Genes | Spearman rho | Directional Agreement | Top-100 FDR Replicated | Leakage Risk |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| `GSE153670_PreCART19_BM` | `GSE191007_BCell_Lines` | 15678 | 0.220 | 0.580 | 0.081 | None (GSE153670/GSE191007/DepMap bulk RNA were not in CellGemma scRNA decoders) |
| `GSE153670_PreCART19_BM` | `DEPMAP_Lymphoid_Lines` | 16123 | 0.340 | 0.610 | 0.303 | None (GSE153670/GSE191007/DepMap bulk RNA were not in CellGemma scRNA decoders) |
| `GSE191007_BCell_Lines` | `DEPMAP_Lymphoid_Lines` | 16408 | 0.256 | 0.587 | 0.232 | None (GSE153670/GSE191007/DepMap bulk RNA were not in CellGemma scRNA decoders) |
| `GSE153697_CD19neg_vs_pos` | `GSE255306_REH_Resistant_vs_Parental` | 7164 | 0.089 | 0.477 | NA | None (independent B-ALL relapse & REH resistance cohorts) |

## 3. Candidate Validation Summary

| Gene | Validation Score (0-1) | Replication | GSE153670 r (FDR) | DepMap r (FDR) | RNA-Protein rho | Directional Consistency | Uncertainty / Limitations |
| --- | ---: | --- | --- | --- | ---: | --- | --- |
| `EZR` | 0.800 | REPLICATED | +0.706 (0.030) | +0.408 (1.78e-07) | NA | Concordant sign across GSE153670 (patient) & DepMap (lymphoid lines) | Concordant across discovery cohorts; prospective perturbation surface validation still needed |
| `PRDX1` | 0.800 | REPLICATED | +0.692 (0.031) | +0.533 (4.42e-13) | NA | Concordant sign across GSE153670 (patient) & DepMap (lymphoid lines) | Concordant across discovery cohorts; prospective perturbation surface validation still needed |
| `KCNMB3` | 0.750 | REPLICATED | +0.748 (0.025) | +0.415 (1.00e-07) | NA | Concordant sign across GSE153670 (patient) & DepMap (lymphoid lines) | Not detected in PXD016800 B-cell surfaceome (expected for nuclear factors) |
| `PAX5` | 0.700 | UNREPLICATED | +0.562 (0.091) | +0.814 (2.27e-41) | +0.543 | Concordant sign across GSE153670 (patient) & DepMap (lymphoid lines) | GSE153670 N=27 FDR=0.091 (>0.05; underpowered patient cohort); Not detected in PXD016800 B-cell surfaceome (expected for nuclear factors) |
| `EBF1` | 0.700 | UNREPLICATED | +0.577 (0.080) | +0.753 (3.84e-32) | NA | Concordant sign across GSE153670 (patient) & DepMap (lymphoid lines) | GSE153670 N=27 FDR=0.080 (>0.05; underpowered patient cohort) |
| `ZNF143` | 0.650 | REPLICATED | +0.210 (0.562) | +0.234 (5.56e-03) | +0.078 | Concordant sign across GSE153670 (patient) & DepMap (lymphoid lines) | GSE153670 N=27 FDR=0.562 (>0.05; underpowered patient cohort); DepMap pan-essential gene (viability confounding risk) |
| `CD81` | 0.550 | UNREPLICATED | +0.386 (0.252) | +0.595 (6.68e-17) | NA | Concordant sign across GSE153670 (patient) & DepMap (lymphoid lines) | GSE153670 N=27 FDR=0.252 (>0.05; underpowered patient cohort) |
| `NUDT21` | 0.500 | REPLICATED | +0.444 (0.185) | +0.170 (5.17e-02) | +0.066 | Concordant sign across GSE153670 (patient) & DepMap (lymphoid lines) | GSE153670 N=27 FDR=0.185 (>0.05; underpowered patient cohort); HG3/TMD8 KO direction conflicts with 697/NALM6/Reh BCP-ALL KO; DepMap pan-essential gene (viability confounding risk) |
| `BTK` | 0.450 | UNREPLICATED | +0.337 (0.329) | +0.748 (1.46e-31) | NA | Concordant sign across GSE153670 (patient) & DepMap (lymphoid lines) | GSE153670 N=27 FDR=0.329 (>0.05; underpowered patient cohort) |
| `RHOA` | 0.450 | UNREPLICATED | +0.452 (0.178) | +0.293 (3.60e-04) | NA | Concordant sign across GSE153670 (patient) & DepMap (lymphoid lines) | GSE153670 N=27 FDR=0.178 (>0.05; underpowered patient cohort) |
| `TCF3` | 0.450 | UNREPLICATED | +0.448 (0.182) | +0.554 (3.16e-14) | NA | Concordant sign across GSE153670 (patient) & DepMap (lymphoid lines) | GSE153670 N=27 FDR=0.182 (>0.05; underpowered patient cohort); Not detected in PXD016800 B-cell surfaceome (expected for nuclear factors) |
| `CD79B` | 0.450 | UNREPLICATED | +0.392 (0.244) | +0.784 (2.68e-36) | NA | Concordant sign across GSE153670 (patient) & DepMap (lymphoid lines) | GSE153670 N=27 FDR=0.244 (>0.05; underpowered patient cohort) |
| `SRSF3` | 0.450 | UNREPLICATED | +0.476 (0.153) | +0.282 (6.39e-04) | +0.101 | Concordant sign across GSE153670 (patient) & DepMap (lymphoid lines) | GSE153670 N=27 FDR=0.153 (>0.05; underpowered patient cohort); DepMap pan-essential gene (viability confounding risk) |
| `SPPL3` | 0.400 | UNREPLICATED | +0.559 (0.092) | -0.095 (3.10e-01) | +0.304 | Discordant sign between GSE153670 & DepMap | GSE153670 N=27 FDR=0.092 (>0.05; underpowered patient cohort) |
| `CUL1` | 0.300 | UNREPLICATED | +0.577 (0.080) | -0.068 (4.87e-01) | NA | Discordant sign between GSE153670 & DepMap | GSE153670 N=27 FDR=0.080 (>0.05; underpowered patient cohort); DepMap pan-essential gene (viability confounding risk) |
| `SPI1` | 0.200 | UNREPLICATED | -0.013 (0.978) | +0.813 (2.86e-41) | NA | Discordant sign between GSE153670 & DepMap | GSE153670 N=27 FDR=0.978 (>0.05; underpowered patient cohort); Not detected in PXD016800 B-cell surfaceome (expected for nuclear factors) |
| `SYK` | 0.200 | UNREPLICATED | -0.131 (0.736) | +0.665 (1.46e-22) | NA | Discordant sign between GSE153670 & DepMap | GSE153670 N=27 FDR=0.736 (>0.05; underpowered patient cohort) |
| `IKZF1` | 0.200 | UNREPLICATED | -0.115 (0.771) | +0.188 (2.92e-02) | NA | Discordant sign between GSE153670 & DepMap | GSE153670 N=27 FDR=0.771 (>0.05; underpowered patient cohort) |
