# Phase 3: Cross-Dataset Validation Report

- **Generated UTC:** 2026-12-13T12:10:38Z
- **Method:** Pairwise Spearman rank consistency and directional agreement of genome-wide CD19 correlates across independent bulk/cell-line cohorts, without merging incompatible matrices.

## Pairwise Replication Metrics

| discovery_dataset | validation_dataset | common_genes | rank_consistency_spearman_rho | rank_consistency_p_value | directional_agreement_all_genes | top100_pos_overlap_count | top100_fdr_replicated_rate | cellgemma_training_overlap_risk |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GSE153670_PreCART19_BM | GSE191007_BCell_Lines | 15678 | 0.2203 | 1.12e-171 | 0.5801 | 0 | 0.08081 | None (GSE153670/GSE191007/DepMap bulk RNA were not in CellGemma scRNA decoders) |
| GSE153670_PreCART19_BM | DEPMAP_Lymphoid_Lines | 16123 | 0.3395 | 0 | 0.6101 | 0 | 0.303 | None (GSE153670/GSE191007/DepMap bulk RNA were not in CellGemma scRNA decoders) |
| GSE191007_BCell_Lines | DEPMAP_Lymphoid_Lines | 16408 | 0.2559 | 1.315e-243 | 0.5873 | 0 | 0.2323 | None (GSE153670/GSE191007/DepMap bulk RNA were not in CellGemma scRNA decoders) |
| GSE153697_CD19neg_vs_pos | GSE255306_REH_Resistant_vs_Parental | 7164 | 0.08897 | 4.563e-14 | 0.4765 | 0 |  | None (independent B-ALL relapse & REH resistance cohorts) |

## RNA-to-Total-Protein Concordance (DepMap RNA vs. CCLE TMT-MS3)

| gene_symbol | n_matched_cell_lines | spearman_r | p_value | ci95_low | ci95_high | protein_scope | note |
| --- | --- | --- | --- | --- | --- | --- | --- |
| CD19 | 53 | 0.284 | 0.03928 | 0.01488 | 0.5148 | TOTAL_CELL_LYSATE_TMT_MS3 (not surface) | Matched via stripped cell-line name between DepMap 24Q4 RNA and CCLE 2020 total proteome. |
| CD22 | 167 | 0.7099 | 6.618e-27 | 0.6254 | 0.7779 | TOTAL_CELL_LYSATE_TMT_MS3 (not surface) | Matched via stripped cell-line name between DepMap 24Q4 RNA and CCLE 2020 total proteome. |
| MS4A1 | 80 | 0.2981 | 0.007238 | 0.08387 | 0.486 | TOTAL_CELL_LYSATE_TMT_MS3 (not surface) | Matched via stripped cell-line name between DepMap 24Q4 RNA and CCLE 2020 total proteome. |
| CD79A | 123 | 0.4598 | 8.813e-08 | 0.3078 | 0.5889 | TOTAL_CELL_LYSATE_TMT_MS3 (not surface) | Matched via stripped cell-line name between DepMap 24Q4 RNA and CCLE 2020 total proteome. |
| CD72 | 52 | 0.3552 | 0.009764 | 0.09114 | 0.5726 | TOTAL_CELL_LYSATE_TMT_MS3 (not surface) | Matched via stripped cell-line name between DepMap 24Q4 RNA and CCLE 2020 total proteome. |
| CD276 | 370 | 0.699 | 1.537e-55 | 0.6428 | 0.7477 | TOTAL_CELL_LYSATE_TMT_MS3 (not surface) | Matched via stripped cell-line name between DepMap 24Q4 RNA and CCLE 2020 total proteome. |
| NUDT21 | 370 | 0.06564 | 0.2078 | -0.03656 | 0.1665 | TOTAL_CELL_LYSATE_TMT_MS3 (not surface) | Matched via stripped cell-line name between DepMap 24Q4 RNA and CCLE 2020 total proteome. |
| ZNF143 | 370 | 0.07841 | 0.1322 | -0.02373 | 0.1789 | TOTAL_CELL_LYSATE_TMT_MS3 (not surface) | Matched via stripped cell-line name between DepMap 24Q4 RNA and CCLE 2020 total proteome. |
| PAX5 | 114 | 0.5431 | 4.283e-10 | 0.3991 | 0.661 | TOTAL_CELL_LYSATE_TMT_MS3 (not surface) | Matched via stripped cell-line name between DepMap 24Q4 RNA and CCLE 2020 total proteome. |
| SRSF3 | 370 | 0.101 | 0.0523 | -0.0009943 | 0.2009 | TOTAL_CELL_LYSATE_TMT_MS3 (not surface) | Matched via stripped cell-line name between DepMap 24Q4 RNA and CCLE 2020 total proteome. |
| SPPL3 | 54 | 0.3037 | 0.02559 | 0.03909 | 0.5285 | TOTAL_CELL_LYSATE_TMT_MS3 (not surface) | Matched via stripped cell-line name between DepMap 24Q4 RNA and CCLE 2020 total proteome. |

## Training Data Leakage Audit
- `GSE153670`, `GSE191007`, `GSE255306`, `GSE153697`, `GSE130819`, `DEPMAP_24Q4_PUBLIC`, `CCLE_PROTEOMICS_2020`, and `PXD016800` are independent of CellGemma's 10 fine-tuning perturbation decoders.
