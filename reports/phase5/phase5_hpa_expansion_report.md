# Phase 5 Expanded Human Protein Atlas (20-Gene) Safety & Selectivity Report

- **Generated UTC:** 2026-12-13T16:21:02Z
- **Coverage:** Expanded from 11 genes in Phase 4 to **all 20 target/regulator/pathway genes** (`rna_tissue_consensus.tsv.zip`, `rna_immune_cell.tsv.zip`, `normal_ihc_data.tsv.zip`, + official HPA Ensembl JSONs).
- **Scientific Guardrails:** Missing IHC records are NEVER interpreted as absent protein, low RNA never implies absent surface protein, and computational selectivity indicators are NOT clinical toxicology or safety proof.

## 20-Gene Healthy Tissue & Immune Summary

| Gene | Non-Lymph >=10 nTPM | Top Non-Lymph Tissue | B-cell Max nTPM | T/NK Max nTPM | IHC Non-Lymph High/Med | Safety Warning |
| --- | ---: | --- | ---: | ---: | --- | --- |
| `PAX5` | 0 | small intestine (6.1 nTPM) | 39.3 | 0.2 | 0 | Restricted non-lymphoid normal tissue profile (computational indicator only) |
| `EBF1` | 6 | adipose tissue (35.4 nTPM) | 12.1 | 0.1 | MISSING_TSV | MISSING_IHC_DATA (never infer absent protein) |
| `ZNF143` | 10 | thymus (17.6 nTPM) | 23.1 | 28.1 | 30 | EXPRESSED_IN_T_NK_CELLS (28.1 nTPM); BROAD_IHC_PROTEIN_STAINING (30 non-lymphoid High/Med entries) |
| `NUDT21` | 46 | testis (66.0 nTPM) | 21.7 | 27.7 | 32 | UBIQUITOUS_NORMAL_TISSUE_RNA (46 non-lymphoid tissues >=10 nTPM); EXPRESSED_IN_T_NK_CELLS (27.7 nTPM); BROAD_IHC_PROTEIN_STAINING (32 non-lymphoid High/Med entries) |
| `SRSF3` | 46 | thymus (152.9 nTPM) | 129.5 | 191.0 | 93 | UBIQUITOUS_NORMAL_TISSUE_RNA (46 non-lymphoid tissues >=10 nTPM); EXPRESSED_IN_T_NK_CELLS (191.0 nTPM); BROAD_IHC_PROTEIN_STAINING (93 non-lymphoid High/Med entries) |
| `SPPL3` | 46 | skin (53.3 nTPM) | 1.6 | 1.8 | 9 | UBIQUITOUS_NORMAL_TISSUE_RNA (46 non-lymphoid tissues >=10 nTPM) |
| `CD81` | 46 | seminal vesicle (1494.1 nTPM) | 149.3 | 34.1 | 12 | UBIQUITOUS_NORMAL_TISSUE_RNA (46 non-lymphoid tissues >=10 nTPM); EXPRESSED_IN_T_NK_CELLS (34.1 nTPM) |
| `CD19` | 1 | small intestine (31.2 nTPM) | 172.5 | 0.4 | 2 | Restricted non-lymphoid normal tissue profile (computational indicator only) |
| `CD22` | 11 | ovary (124.5 nTPM) | 120.7 | 0.2 | 2 | Restricted non-lymphoid normal tissue profile (computational indicator only) |
| `CD79A` | 10 | small intestine (157.7 nTPM) | 1462.8 | 26.4 | 2 | EXPRESSED_IN_T_NK_CELLS (26.4 nTPM) |
| `CD72` | 1 | choroid plexus (10.6 nTPM) | 413.2 | 9.4 | 0 | Restricted non-lymphoid normal tissue profile (computational indicator only) |
| `MS4A1` | 4 | small intestine (125.7 nTPM) | 630.0 | 6.5 | 3 | Restricted non-lymphoid normal tissue profile (computational indicator only) |
| `CD276` | 23 | adipose tissue (26.8 nTPM) | 0.1 | 0.1 | 45 | BROAD_IHC_PROTEIN_STAINING (45 non-lymphoid High/Med entries) |
| `BTK` | 2 | lung (15.9 nTPM) | 68.6 | 0.3 | 4 | Restricted non-lymphoid normal tissue profile (computational indicator only) |
| `SYK` | 16 | parathyroid gland (82.3 nTPM) | 74.7 | 30.2 | 35 | EXPRESSED_IN_T_NK_CELLS (30.2 nTPM); BROAD_IHC_PROTEIN_STAINING (35 non-lymphoid High/Med entries) |
| `EZH2` | 2 | thymus (34.1 nTPM) | 0.9 | 6.6 | 32 | BROAD_IHC_PROTEIN_STAINING (32 non-lymphoid High/Med entries) |
| `RHOA` | 46 | blood vessel (657.6 nTPM) | 411.5 | 470.1 | 21 | UBIQUITOUS_NORMAL_TISSUE_RNA (46 non-lymphoid tissues >=10 nTPM); EXPRESSED_IN_T_NK_CELLS (470.1 nTPM); BROAD_IHC_PROTEIN_STAINING (21 non-lymphoid High/Med entries) |
| `CUL1` | 46 | testis (88.9 nTPM) | 18.4 | 28.0 | 28 | UBIQUITOUS_NORMAL_TISSUE_RNA (46 non-lymphoid tissues >=10 nTPM); EXPRESSED_IN_T_NK_CELLS (28.0 nTPM); BROAD_IHC_PROTEIN_STAINING (28 non-lymphoid High/Med entries) |
| `TCF3` | 44 | thymus (62.0 nTPM) | 10.6 | 4.3 | 7 | UBIQUITOUS_NORMAL_TISSUE_RNA (44 non-lymphoid tissues >=10 nTPM) |
| `IKZF1` | 4 | thymus (99.0 nTPM) | 45.4 | 46.9 | 2 | EXPRESSED_IN_T_NK_CELLS (46.9 nTPM) |
