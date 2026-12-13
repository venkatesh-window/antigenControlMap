# Phase 3: Genetic Perturbation Analysis Report

- **Generated UTC:** 2026-12-13T12:10:38Z
- **Scope:** Experimental CRISPR knockouts (`GSE191007` NUDT21/ZNF143), MACE-seq APA (`GSE190841`), genome-wide Brunello CART19 selection in Nalm6 (`GSE130819`), and DepMap 24Q4 Chronos essentiality.

## GSE191007: CD19 RNA Response Following NUDT21 and ZNF143 CRISPR Knockout

| dataset_accession | cell_context | perturbation | perturbation_target | target_antigen | measurement_scope | direction | n_group_a | n_group_b | mean_group_a | mean_group_b | log2_fc_a_vs_b | hedges_g | ci95_low | ci95_high | welch_p_value | mannwhitney_p_value | statistical_note | adj_p_value |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GSE191007 | ALL_CELL_LINES | sgNUDT21_vs_sgROSA | NUDT21 | CD19 | Bulk RNA-seq log2(CPM+1) (not surface protein) | increases_RNA | 17 | 18 | 6.38 | 6.14 | 0.2396 | 0.1266 | -1.038 | 1.518 | 0.7051 | 0.3469 | Replicate-aware Welch t-test and Mann-Whitney U. | 0.8012 |
| GSE191007 | ALL_CELL_LINES | sgZNF143_vs_sgROSA | ZNF143 | CD19 | Bulk RNA-seq log2(CPM+1) (not surface protein) | decreases_RNA | 6 | 18 | 5.321 | 6.14 | -0.8189 | -0.4693 | -2.44 | 0.8021 | 0.287 | 0.2241 | Replicate-aware Welch t-test and Mann-Whitney U. | 0.422 |
| GSE191007 | 697 | sgNUDT21_vs_sgROSA | NUDT21 | CD19 | Bulk RNA-seq log2(CPM+1) (not surface protein) | increases_RNA | 3 | 4 | 7.387 | 6.539 | 0.8475 | 1.687 | -0.01458 | 1.71 | 0.05215 | 0.05714 | Replicate-aware Welch t-test and Mann-Whitney U. | 0.1994 |
| GSE191007 | 697 | sgZNF143_vs_sgROSA | ZNF143 | CD19 | Bulk RNA-seq log2(CPM+1) (not surface protein) | decreases_RNA | 2 | 4 | 3.566 | 6.539 | -2.973 | -5.013 | -3.815 | -2.13 | 0.001069 | 0.1333 | Replicate-aware Welch t-test and Mann-Whitney U. | 0.02671 |
| GSE191007 | HG3 | sgNUDT21_vs_sgROSA | NUDT21 | CD19 | Bulk RNA-seq log2(CPM+1) (not surface protein) | decreases_RNA | 2 | 2 | 6.488 | 7.038 | -0.5503 | -1.525 | -1.6 | 0.4992 | 0.1369 | 0.3333 | Replicate-aware Welch t-test and Mann-Whitney U. | 0.2852 |
| GSE191007 | NALM6 | sgNUDT21_vs_sgROSA | NUDT21 | CD19 | Bulk RNA-seq log2(CPM+1) (not surface protein) | increases_RNA | 4 | 4 | 7.97 | 7.596 | 0.3734 | 0.7729 | -0.4083 | 1.155 | 0.2683 | 0.2 | Replicate-aware Welch t-test and Mann-Whitney U. | 0.4093 |
| GSE191007 | NALM6 | sgZNF143_vs_sgROSA | ZNF143 | CD19 | Bulk RNA-seq log2(CPM+1) (not surface protein) | decreases_RNA | 2 | 4 | 5.569 | 7.596 | -2.027 | -3.586 | -2.85 | -1.204 | 0.004114 | 0.1333 | Replicate-aware Welch t-test and Mann-Whitney U. | 0.04114 |
| GSE191007 | Reh | sgNUDT21_vs_sgROSA | NUDT21 | CD19 | Bulk RNA-seq log2(CPM+1) (not surface protein) | increases_RNA | 4 | 4 | 6.923 | 6.278 | 0.6452 | 0.6223 | -1.124 | 2.414 | 0.3687 | 0.3429 | Replicate-aware Welch t-test and Mann-Whitney U. | 0.5121 |
| GSE191007 | Reh | sgZNF143_vs_sgROSA | ZNF143 | CD19 | Bulk RNA-seq log2(CPM+1) (not surface protein) | increases_RNA | 2 | 4 | 6.828 | 6.278 | 0.5502 | 0.4302 | -1.287 | 2.387 | 0.4226 | 0.5333 | Replicate-aware Welch t-test and Mann-Whitney U. | 0.5711 |
| GSE191007 | TMD8 | sgNUDT21_vs_sgROSA | NUDT21 | CD19 | Bulk RNA-seq log2(CPM+1) (not surface protein) | decreases_RNA | 2 | 2 | 5.114 | 5.33 | -0.216 | -0.5453 | -1.422 | 0.9895 | 0.4586 | 0.6667 | Replicate-aware Welch t-test and Mann-Whitney U. | 0.588 |

## GSE190841: 3'-UTR Polyadenylation Events (NUDT21 KO vs Control)

- Note: `CD19` itself has 0 multi-PAS APA events in `GSE190841_pau_results.tsv.gz`; secondary antigens (`CD22`, `MS4A1`, `CD79A`, `CD276`) and regulators (`SPPL3`, `SRSF3`, `ZNF143`, `NUDT21`) are measured via PAU and MACE-seq TPM.

| APA_ID | Transcript | Gene | Gene_Name | Chr | LastExon.Start | LastExon.End | Strand | UTR3.Start | UTR3.End | Length | Num_Events | 697NUD_quant.PAU | 697ROS_quant.PAU | N6NUD_quant.PAU | N6ROS_quant.PAU | RehNUD_quant.PAU | RehROS_quant.PAU | TMDNUD_quant.PAU | TMDROS_quant.PAU | 697NUD_quant.TPM | 697ROS_quant.TPM | N6NUD_quant.TPM | N6ROS_quant.TPM | RehNUD_quant.TPM | RehROS_quant.TPM | TMDNUD_quant.TPM | TMDROS_quant.TPM | gene_symbol | delta_pau_697_NUD_minus_ROS | log2fc_tpm_697_NUD_vs_ROS | delta_pau_NALM6_NUD_minus_ROS | log2fc_tpm_NALM6_NUD_vs_ROS | delta_pau_REH_NUD_minus_ROS | log2fc_tpm_REH_NUD_vs_ROS | delta_pau_TMD8_NUD_minus_ROS | log2fc_tpm_TMD8_NUD_vs_ROS |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ENSG00000012124_1_S | ENST00000085219 | ENSG00000012124 | CD22 | chr19 | 35346565 | 35347361 | + | 35346697 | 35347361 | 664 | 1 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 123.9 | 90.23 | 81.4 | 33.69 | 119.9 | 84.56 | 59.68 | 59.41 | CD22 | 0 | 0.4528 | 0 | 1.248 | 0 | 0.4985 | 0 | 0.00644 |
| ENSG00000105369_1_S | ENST00000221972 | ENSG00000105369 | CD79A | chr19 | 41880866 | 41881372 | + | 41880980 | 41881372 | 392 | 1 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 1140 | 920.8 | 933.5 | 993.1 | 1610 | 769.5 | 710.9 | 573.2 | CD79A | 0 | 0.3077 | 0 | -0.08923 | 0 | 1.064 | 0 | 0.3102 |
| ENSG00000110651_1_S | ENST00000263645 | ENSG00000110651 | CD81 | chr11 | 2396803 | 2397419 | + | 2396866 | 2397419 | 553 | 1 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 598.9 | 542.6 | 440.1 | 603.3 | 302.6 | 260.3 | 140.6 | 135.8 | CD81 | 0 | 0.1421 | 0 | -0.4542 | 0 | 0.2163 | 0 | 0.05029 |
| ENSG00000166478_2_P | ENST00000299606 | ENSG00000166478 | ZNF143 | chr11 | 9527529 | 9527980 | + | 9527613 | 9527980 | 367 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | ZNF143 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| ENSG00000166478_3_D | ENST00000299606 | ENSG00000166478 | ZNF143 | chr11 | 9527529 | 9528275 | + | 9527613 | 9528275 | 662 | 5 | 0 | 8.115 | 0 | 10.85 | 71.07 | 0 | 100 | 0 | 0 | 0.672 | 0 | 0.535 | 14.73 | 0 | 3.176 | 0 | ZNF143 | -8.115 | -0.7416 | -10.85 | -0.6182 | 71.07 | 3.975 | 100 | 2.062 |
| ENSG00000166478_4_D | ENST00000299606 | ENSG00000166478 | ZNF143 | chr11 | 9527529 | 9528303 | + | 9527613 | 9528303 | 690 | 5 | 80.2 | 0 | 0 | 0 | 0 | 4.771 | 0 | 100 | 23.09 | 0 | 0 | 0 | 0 | 0.3741 | 0 | 11.93 | ZNF143 | 80.2 | 4.591 | 0 | 0 | -4.771 | -0.4585 | -100 | -3.693 |
| ENSG00000166478_1_D | ENST00000299606,ENST00000396604 | ENSG00000166478 | ZNF143 | chr11 | 9527529 | 9528065 | + | 9527613 | 9528065 | 452 | 5 | 19.8 | 50.98 | 100 | 0 | 28.93 | 0 | 0 | 0 | 5.701 | 4.221 | 24.39 | 0 | 5.994 | 0 | 0 | 0 | ZNF143 | -31.18 | 0.3599 | 100 | 4.666 | 28.93 | 2.806 | 0 | 0 |
| ENSG00000167005_1_D | ENST00000300291 | ENSG00000167005 | NUDT21 | chr16 | 56429132 | 56432733 | - | 56429132 | 56432711 | 3579 | 6 | 0.812 | 29.97 | 1.174 | 11.48 | 2.806 | 27.41 | 2.908 | 3.554 | 0.3714 | 8.447 | 0.5497 | 15.52 | 2.473 | 19.27 | 2.482 | 2.598 | NUDT21 | -29.16 | -2.784 | -10.31 | -3.414 | -24.61 | -2.545 | -0.646 | -0.04759 |
| ENSG00000167005_2_D | ENST00000300291 | ENSG00000167005 | NUDT21 | chr16 | 56431679 | 56432733 | - | 56431679 | 56432711 | 1032 | 6 | 14.45 | 0 | 0 | 0.069 | 0 | 1.303 | 2.84 | 16.84 | 6.61 | 0 | 0 | 0.09284 | 0 | 0.9162 | 2.424 | 12.31 | NUDT21 | 14.45 | 2.928 | -0.069 | -0.1281 | -1.303 | -0.9383 | -14 | -1.959 |
| ENSG00000167005_3_D | ENST00000300291 | ENSG00000167005 | NUDT21 | chr16 | 56431741 | 56432733 | - | 56431741 | 56432711 | 970 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | NUDT21 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| ENSG00000167005_4_D | ENST00000300291 | ENSG00000167005 | NUDT21 | chr16 | 56432422 | 56432733 | - | 56432422 | 56432711 | 289 | 6 | 0 | 0 | 17.55 | 0 | 10.11 | 5.915 | 0 | 2.27 | 0 | 0 | 8.215 | 2.1e-05 | 8.911 | 4.158 | 0 | 1.66 | NUDT21 | 0 | 0 | 17.55 | 3.204 | 4.196 | 0.9421 | -2.27 | -1.411 |
| ENSG00000167005_5_D | ENST00000300291 | ENSG00000167005 | NUDT21 | chr16 | 56432511 | 56432733 | - | 56432511 | 56432711 | 200 | 6 | 84.73 | 70.03 | 81.28 | 0 | 87.08 | 5.563 | 7.289 | 77.34 | 38.75 | 19.74 | 38.05 | 0 | 76.75 | 3.91 | 6.22 | 56.55 | NUDT21 | 14.71 | 0.9389 | 81.28 | 5.287 | 81.52 | 3.985 | -70.05 | -2.995 |
| ENSG00000167005_6_P | ENST00000300291 | ENSG00000167005 | NUDT21 | chr16 | 56432625 | 56432733 | - | 56432625 | 56432711 | 86 | 6 | 0 | 0 | 0 | 88.45 | 0 | 59.81 | 86.96 | 0 | 0 | 0 | 0 | 119.6 | 0 | 42.04 | 74.22 | 0 | NUDT21 | 0 | 0 | -88.45 | -6.914 | -59.81 | -5.428 | 86.96 | 6.233 |
| ENSG00000103855_1_P | ENST00000318424 | ENSG00000103855 | CD276 | chr15 | 73712933 | 73713193 | + | 73712956 | 73713193 | 237 | 2 | 0 | 0 |  |  |  |  |  |  | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | CD276 | 0 | 0 |  | 0 |  | 0 |  | 0 |
| ENSG00000103855_2_D | ENST00000318424 | ENSG00000103855 | CD276 | chr15 | 73712933 | 73714521 | + | 73712956 | 73714521 | 1565 | 2 | 100 | 100 |  |  |  |  |  |  | 1.519 | 0.2844 | 0 | 0 | 0 | 0 | 0 | 0 | CD276 | 0 | 0.9719 |  | 0 |  | 0 |  | 0 |
| ENSG00000055130_1_P | ENST00000325222 | ENSG00000055130 | CUL1 | chr7 | 148800501 | 148801034 | + | 148800582 | 148801034 | 452 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | CUL1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| ENSG00000055130_2_D | ENST00000325222 | ENSG00000055130 | CUL1 | chr7 | 148800501 | 148801110 | + | 148800582 | 148801110 | 528 | 2 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 73.28 | 70.43 | 65.26 | 96.72 | 77.36 | 88.49 | 68.24 | 75.61 | CUL1 | 0 | 0.05648 | 0 | -0.5605 | 0 | -0.1915 | 0 | -0.1459 |
| ENSG00000156738_2_D | ENST00000345732 | ENSG00000156738 | MS4A1 | chr11 | 60468249 | 60470760 | + | 60468468 | 60470760 | 2292 | 2 | 0 |  | 30.26 | 100 |  |  | 97.47 | 100 | 0 | 0 | 4.923 | 1.168 | 0 | 0 | 76.05 | 56.98 | MS4A1 |  | 0 | -69.74 | 1.45 |  | 0 | -2.532 | 0.4102 |
| ENSG00000156738_1_P | ENST00000345732,ENST00000532073 | ENSG00000156738 | MS4A1 | chr11 | 60468249 | 60470058 | + | 60468468 | 60470058 | 1590 | 2 | 100 |  | 69.74 | 0 |  |  | 2.532 | 0 | 5.129 | 0 | 11.35 | 0 | 0 | 0 | 1.976 | 0 | MS4A1 |  | 2.616 | 69.74 | 3.626 |  | 0 | 2.532 | 1.573 |
| ENSG00000157837_1_D | ENST00000353487 | ENSG00000157837 | SPPL3 | chr12 | 120762509 | 120765070 | - | 120762509 | 120764998 | 2489 | 7 | 0 | 27.1 | 8.351 | 51.32 | 2.91 | 33.66 | 36.97 | 11.84 | 0 | 3.145 | 1.642 | 6.363 | 0.3924 | 4.12 | 2.155 | 2.149 | SPPL3 | -27.1 | -2.051 | -42.97 | -1.479 | -30.75 | -1.878 | 25.12 | 0.002707 |
| ENSG00000157837_2_D | ENST00000353487 | ENSG00000157837 | SPPL3 | chr12 | 120763233 | 120765070 | - | 120763233 | 120764998 | 1765 | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | SPPL3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| ENSG00000157837_3_D | ENST00000353487 | ENSG00000157837 | SPPL3 | chr12 | 120763794 | 120765070 | - | 120763794 | 120764998 | 1204 | 7 | 0 | 72.9 | 22.71 | 34.3 | 2.898 | 66.34 | 0 | 39.96 | 0 | 8.46 | 4.465 | 4.253 | 0.3908 | 8.119 | 0 | 7.253 | SPPL3 | -72.9 | -3.242 | -11.59 | 0.05718 | -63.44 | -2.713 | -39.96 | -3.045 |
| ENSG00000157837_4_D | ENST00000353487 | ENSG00000157837 | SPPL3 | chr12 | 120763896 | 120765070 | - | 120763896 | 120764998 | 1102 | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | SPPL3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| ENSG00000157837_5_D | ENST00000353487 | ENSG00000157837 | SPPL3 | chr12 | 120764253 | 120765070 | - | 120764253 | 120764998 | 745 | 7 | 83.38 | 0 | 68.93 | 14.38 | 0 | 0 | 0 | 20.4 | 21.71 | 0 | 13.55 | 1.783 | 0 | 0 | 0 | 3.702 | SPPL3 | 83.38 | 4.505 | 54.55 | 2.386 | 0 | 0 | -20.4 | -2.233 |
| ENSG00000157837_6_D | ENST00000353487 | ENSG00000157837 | SPPL3 | chr12 | 120764447 | 120765070 | - | 120764447 | 120764998 | 551 | 7 | 16.62 | 0 | 0 | 0 | 94.19 | 0 | 63.03 | 27.8 | 4.329 | 0 | 0 | 0 | 12.7 | 0 | 3.675 | 5.045 | SPPL3 | 16.62 | 2.414 | 0 | 0 | 94.19 | 3.776 | 35.24 | -0.3708 |
| ENSG00000157837_7_P | ENST00000353487 | ENSG00000157837 | SPPL3 | chr12 | 120764612 | 120765070 | - | 120764612 | 120764998 | 386 | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | SPPL3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| ENSG00000196092_1_S | ENST00000358127,ENST00000523241,ENST00000651550 | ENSG00000196092 | PAX5 | chr9 | 36833274 | 36840636 | - | 36833274 | 36840528 | 7254 | 1 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 10.2 | 6.281 | 7.798 | 8.226 | 8.18 | 4.293 | 4.993 | 5.675 | PAX5 | 0 | 0.6212 | 0 | -0.06853 | 0 | 0.7945 | 0 | -0.1555 |
| ENSG00000112081_1_P | ENST00000373715 | ENSG00000112081 | SRSF3 | chr6 | 36601961 | 36602290 | + | 36601989 | 36602290 | 301 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | SRSF3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| ENSG00000112081_2_D | ENST00000373715 | ENSG00000112081 | SRSF3 | chr6 | 36601961 | 36602350 | + | 36601989 | 36602350 | 361 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | SRSF3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| ENSG00000112081_3_D | ENST00000373715 | ENSG00000112081 | SRSF3 | chr6 | 36601961 | 36602782 | + | 36601989 | 36602782 | 793 | 8 | 34.21 | 0 | 0 | 0 | 0.411 | 0 | 0 | 0 | 57.4 | 0 | 0 | 0 | 1.134 | 0 | 0 | 0 | SRSF3 | 34.21 | 5.868 | 0 | 0 | 0.411 | 1.094 | 0 | 0 |
| ENSG00000112081_4_D | ENST00000373715 | ENSG00000112081 | SRSF3 | chr6 | 36601961 | 36602921 | + | 36601989 | 36602921 | 932 | 8 | 59.59 | 80.64 | 71.22 | 82.77 | 90.23 | 76.37 | 67.12 | 63.33 | 99.98 | 168.2 | 82.33 | 279.8 | 248.8 | 321.8 | 136.8 | 109.8 | SRSF3 | -21.06 | -0.7443 | -11.55 | -1.753 | 13.86 | -0.3699 | 3.794 | 0.3152 |
| ENSG00000112081_5_D | ENST00000373715 | ENSG00000112081 | SRSF3 | chr6 | 36601961 | 36603431 | + | 36601989 | 36603431 | 1442 | 8 | 6.202 | 17.87 | 28.78 | 17.01 | 9.099 | 23 | 31.77 | 35.69 | 10.41 | 37.27 | 33.27 | 57.51 | 25.09 | 96.91 | 64.76 | 61.87 | SRSF3 | -11.67 | -1.746 | 11.77 | -0.772 | -13.9 | -1.908 | -3.923 | 0.06484 |
| ENSG00000112081_6_D | ENST00000373715 | ENSG00000112081 | SRSF3 | chr6 | 36601961 | 36604312 | + | 36601989 | 36604312 | 2323 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | SRSF3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| ENSG00000112081_7_D | ENST00000373715 | ENSG00000112081 | SRSF3 | chr6 | 36601961 | 36604466 | + | 36601989 | 36604466 | 2477 | 8 | 0 | 1.09 | 0 | 0.218 | 0.259 | 0.588 | 1.114 | 0.986 | 0 | 2.272 | 0 | 0.7358 | 0.7134 | 2.476 | 2.271 | 1.709 | SRSF3 | -1.09 | -1.71 | -0.218 | -0.7956 | -0.329 | -1.021 | 0.128 | 0.2722 |
| ENSG00000112081_8_D | ENST00000373715 | ENSG00000112081 | SRSF3 | chr6 | 36601961 | 36605600 | + | 36601989 | 36605600 | 3611 | 8 | 0 | 0.392 | 0 | 0 | 0 | 0.051 | 0 | 0 | 0 | 0.8175 | 0 | 0 | 0 | 0.2144 | 0 | 0 | SRSF3 | -0.392 | -0.862 | 0 | 0 | -0.051 | -0.2802 | 0 | 0 |

## GSE130819: Nalm6 CART19 CRISPR Screen (Priority Genes)

| screen_arm | gene_symbol | n_sgrnas | primary_log2fc | rank_resistance | total_genes |
| --- | --- | --- | --- | --- | --- |
| Nalm6_short_term_d1_CAR19_vs_NTD | CD19 | 4 | 0.5649 | 1 | 19112 |
| Nalm6_short_term_d1_CAR19_vs_NTD | PAX5 | 4 | 0.2886 | 2 | 19112 |
| Nalm6_short_term_d1_CAR19_vs_NTD | CD58 | 4 | 0.1809 | 33 | 19112 |
| Nalm6_short_term_d1_CAR19_vs_NTD | CD81 | 4 | 0.1633 | 59 | 19112 |
| Nalm6_short_term_d1_CAR19_vs_NTD | SPPL3 | 8 | 0.1012 | 524 | 19112 |
| Nalm6_short_term_d1_CAR19_vs_NTD | EBF1 | 4 | 0.08909 | 790 | 19112 |
| Nalm6_short_term_d1_CAR19_vs_NTD | ZNF143 | 4 | 0.08445 | 909 | 19112 |
| Nalm6_short_term_d1_CAR19_vs_NTD | CD22 | 4 | 0.08188 | 983 | 19112 |
| Nalm6_short_term_d1_CAR19_vs_NTD | CD276 | 4 | 0.06439 | 1660 | 19112 |
| Nalm6_short_term_d1_CAR19_vs_NTD | MS4A1 | 4 | 0.02327 | 4826 | 19112 |
| Nalm6_short_term_d1_CAR19_vs_NTD | SRSF3 | 4 | 0.01879 | 5316 | 19112 |
| Nalm6_short_term_d1_CAR19_vs_NTD | NUDT21 | 4 | 0.004952 | 6968 | 19112 |
| Nalm6_short_term_d1_CAR19_vs_NTD | CD79A | 4 | -0.04701 | 13746 | 19112 |
| Nalm6_short_term_d1_CAR19_vs_NTD | CD72 | 4 | -0.0709 | 16011 | 19112 |
| Nalm6_short_term_d1_CAR19_vs_NTD | CUL1 | 4 | -0.09783 | 17619 | 19112 |
| Nalm6_long_term_d36_CAR19_vs_alone | CD19 | 4 | 5.212 | 1 | 19112 |
| Nalm6_long_term_d36_CAR19_vs_alone | PAX5 | 4 | -0.09809 | 109 | 19112 |
| Nalm6_long_term_d36_CAR19_vs_alone | SRSF3 | 4 | -0.2274 | 280 | 19112 |
| Nalm6_long_term_d36_CAR19_vs_alone | NUDT21 | 4 | -0.2331 | 290 | 19112 |
| Nalm6_long_term_d36_CAR19_vs_alone | CD79A | 4 | -0.2727 | 342 | 19112 |
| Nalm6_long_term_d36_CAR19_vs_alone | EBF1 | 4 | -0.584 | 864 | 19112 |
| Nalm6_long_term_d36_CAR19_vs_alone | ZNF143 | 4 | -0.9457 | 1691 | 19112 |
| Nalm6_long_term_d36_CAR19_vs_alone | CUL1 | 4 | -1.153 | 2254 | 19112 |
| Nalm6_long_term_d36_CAR19_vs_alone | CD81 | 4 | -1.263 | 2616 | 19112 |
| Nalm6_long_term_d36_CAR19_vs_alone | SPPL3 | 8 | -1.449 | 3458 | 19112 |
| Nalm6_long_term_d36_CAR19_vs_alone | CD276 | 4 | -1.67 | 6218 | 19112 |
| Nalm6_long_term_d36_CAR19_vs_alone | CD58 | 4 | -1.837 | 11082 | 19112 |
| Nalm6_long_term_d36_CAR19_vs_alone | CD22 | 4 | -1.902 | 13328 | 19112 |
| Nalm6_long_term_d36_CAR19_vs_alone | MS4A1 | 4 | -1.919 | 13912 | 19112 |
| Nalm6_long_term_d36_CAR19_vs_alone | CD72 | 4 | -2.157 | 18776 | 19112 |

## DepMap 24Q4 Chronos Essentiality Check

| gene_symbol | n_all_lines | median_chronos_all | n_lymphoid_lines | median_chronos_lymphoid | n_b_cell_lines | median_chronos_b_cell | pan_essential_flag |
| --- | --- | --- | --- | --- | --- | --- | --- |
| CD19 | 1178 | -0.0938 | 93 | -0.2042 | 70 | -0.2397 | False |
| CD22 | 1178 | -0.04307 | 93 | -0.05342 | 70 | -0.04282 | False |
| MS4A1 | 1178 | 0.02252 | 93 | 0.03429 | 70 | 0.04776 | False |
| CD79A | 1178 | 0.1484 | 93 | 0.108 | 70 | 0.07611 | False |
| CD72 | 1178 | 0.003717 | 93 | 0.01951 | 70 | 0.02386 | False |
| CD276 | 1178 | -0.2097 | 93 | -0.2081 | 70 | -0.1992 | False |
| NUDT21 | 1178 | -1.714 | 93 | -1.818 | 70 | -1.81 | True |
| ZNF143 | 1178 | -0.5511 | 93 | -0.676 | 70 | -0.7111 | True |
| PAX5 | 1178 | -0.0825 | 93 | -0.3512 | 70 | -0.6758 | False |
| SRSF3 | 1178 | -2.572 | 93 | -2.616 | 70 | -2.636 | True |
| SPPL3 | 1178 | -0.004102 | 93 | -0.03839 | 70 | -0.03641 | False |
| CUL1 | 1178 | -0.7009 | 93 | -0.5679 | 70 | -0.5572 | True |
| CD81 | 1178 | 0.07188 | 93 | -0.008249 | 70 | -0.06538 | False |
| EBF1 | 1178 | -0.003504 | 93 | -0.6379 | 70 | -0.8335 | False |
| CD58 | 1178 | -0.1115 | 93 | -0.03677 | 70 | -0.01652 | False |

## Scientific Caveats
- An increase in CD19 mRNA following genetic perturbation (`NUDT21` KO) does not by itself prove functional CAR-T killing restoration without surface-protein and co-culture verification.
- Pan-essential genes (`median_chronos_all < -0.5`, e.g., `SRSF3`) carry viability confounding risk.
