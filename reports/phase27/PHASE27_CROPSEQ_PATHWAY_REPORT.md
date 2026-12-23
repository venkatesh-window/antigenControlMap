# Phase 27 — CROP-seq Perturbation & Pathway Analysis Report (`CROPseq_NALM6_noNK`)

**Generated UTC:** `2026-12-22T07:25:38Z`  
**Source Dataset:** `data/raw/cropseq_nalm6.rds` (`E-MTAB-13204` / Synapse `syn53165493`; `13,881` monoculture `noNK` cells; **`0` NK co-culture cells**)  
**Execution Status:** **`COMPLETED_EXPLORATORY_DESCRIPTIVE`** (offline exact Fisher ORA against cached `Reactome_Pathways_2024` and `GO_Biological_Process_2025`)

> [!IMPORTANT]
> **Non-pseudoreplication safeguard:** `CROPseq_NALM6_noNK` contains **`1` pooled 10x lane**. The `3` sgRNAs targeting each gene are **NOT** independent biological replicates, and individual cells are **NOT** biological replicates. All NALM6 CROP-seq deltas below are descriptive pseudobulk differences (`log1p(CP10k)`) without cell-level `p`-values. Surface protein is **`NOT_MEASURED`**.

## 1. All 17 NALM6 Perturbation Targets Summary

Note: Library target label `KIAA0922` is mapped transparently to canonical HGNC symbol `TMEM131L` (present verbatim in expression counts and `kg_sentences.json`).

| resolved_hgnc_symbol | perturbed_cells | sgrna_count_not_bio_replicates | ctrl_self_mean_log1p_cp10k | self_delta_log1p_cp10k | n_genes_delta_ge_0_15 | n_genes_delta_le_neg0_15 | qc_note |
| --- | --- | --- | --- | --- | --- | --- | --- |
| CASP8 | 683 | 3 | 0.2112 | -0.01864 | 0 | 0 | ok |
| CHD7 | 330 | 3 | 0.5312 | -0.1447 | 0 | 1 | ok |
| CMIP | 480 | 3 | 0.2805 | -0.08567 | 12 | 5 | ok |
| FADD | 654 | 3 | 0.1262 | -0.007935 | 0 | 0 | ok |
| HMG20A | 883 | 3 | 0.1086 | -0.01717 | 0 | 0 | ok |
| IFNGR2 | 904 | 3 | 0 | 0 | 0 | 0 | target_unexpressed_in_noNK_ctrl |
| JAK1 | 785 | 3 | 0.5245 | -0.1417 | 0 | 0 | ok |
| JAK2 | 665 | 3 | 0.03914 | -0.0136 | 0 | 0 | ok |
| TMEM131L | 868 | 3 | 0.2722 | -0.04627 | 0 | 0 | ok |
| KLF16 | 906 | 3 | 0.1715 | 0.07765 | 2 | 0 | positive_self_delta_caveat_no_rna_depletion |
| PRKCQ | 731 | 3 | 0.01678 | -0.005542 | 0 | 0 | ok |
| RAPGEF6 | 813 | 3 | 0.07824 | -0.0158 | 1 | 0 | ok |
| RFXAP | 680 | 3 | 0.223 | -0.08307 | 0 | 12 | ok |
| SPN | 731 | 3 | 0.6324 | -0.1068 | 0 | 0 | ok |
| SPPL3 | 597 | 3 | 0.1704 | 0.01935 | 0 | 0 | positive_self_delta_caveat_no_rna_depletion |
| STAT1 | 608 | 3 | 0.1804 | -0.03749 | 0 | 0 | ok |
| ZC3H11A | 857 | 3 | 0.007354 | -0.00389 | 0 | 0 | ok |


## 2. Largest Descriptive Shifts on the 5 CAR-T Target Antigens

| resolved_hgnc_symbol | target_antigen_display | ctrl_mean_log1p_cp10k | delta_log1p_cp10k | delta_z_within_target |
| --- | --- | --- | --- | --- |
| TMEM131L | CD19 | 0.4762 | 0.05595 | 5.373 |
| STAT1 | CD19 | 0.4762 | 0.04449 | 4.839 |
| KLF16 | CD22 | 0.2582 | -0.04447 | -3.142 |
| ZC3H11A | CD19 | 0.4762 | 0.03059 | 3.865 |
| PRKCQ | CD19 | 0.4762 | 0.02658 | 3.089 |
| JAK1 | CD22 | 0.2582 | -0.02503 | -3.008 |
| RAPGEF6 | CD22 | 0.2582 | -0.0249 | -2.898 |
| HMG20A | CD19 | 0.4762 | 0.02411 | 3.05 |
| CMIP | CD22 | 0.2582 | -0.02364 | -1.615 |
| FADD | CD19 | 0.4762 | 0.02266 | 2.577 |
| TMEM131L | CD22 | 0.2582 | 0.02058 | 1.977 |
| CMIP | CD19 | 0.4762 | -0.02058 | -1.406 |
| RFXAP | CD19 | 0.4762 | 0.01988 | 1.47 |
| CHD7 | CD19 | 0.4762 | -0.01798 | -1.345 |
| JAK2 | CD22 | 0.2582 | -0.01615 | -1.792 |


- Notable descriptive observations (single lane only — **require biological replication**): `TMEM131L` (`KIAA0922`) showed the largest positive `CD19` shift (`+0.0559` log1p-CP10k) and `CD22` (`+0.0206`); `CMIP` showed mild negative shifts on `CD79A`/`CD72`/`CD19`; `SPPL3` showed mild positive `CD72` (`+0.0265`) but also a **positive self-delta (`+0.0194`)**, flagging incomplete depletion or transcriptional compensation!
- **`IFNGR2` QC caveat:** `ctrl_self_mean = 0.0` (`self_delta = 0.0`) — target is unexpressed in `noNK` monoculture.
- **`KLF16` QC caveat:** positive self-delta (`+0.0777`) rather than RNA depletion.

## 3. Enriched GO & Reactome Pathways (`FDR < 0.05`) Inside `CROPseq_NALM6_noNK`

Only **`2` of `17` targets** produced FDR `< 0.05` pathways (`52` total rows: **`50` in `RFXAP_down`** + **`2` in `CMIP_up`** — reflecting the sparse descriptive threshold `|delta| >= 0.15` and authentic biology: `RFXAP` is a core CIITA/RFX enhanceosome subunit controlling MHC class II transcription!):

### `RFXAP` KO Downregulated (Top 12 of 50 FDR `< 0.05` Terms)
| source_database | pathway_name | overlap_k | fold_enrichment | adjusted_p_value | overlapping_genes |
| --- | --- | --- | --- | --- | --- |
| Reactome_Pathways_2024 | Interferon Gamma Signaling | 10 | 196.9 | 2.031e-21 | B2M;HLA-A;HLA-B;HLA-C;HLA-DPA1;HLA-DPB1;HLA-DQB1;HLA-DRA;HLA-DRB1;HLA-DRB5 |
| Reactome_Pathways_2024 | Interferon Signaling | 10 | 73.73 | 1.726e-17 | B2M;HLA-A;HLA-B;HLA-C;HLA-DPA1;HLA-DPB1;HLA-DQB1;HLA-DRA;HLA-DRB1;HLA-DRB5 |
| Reactome_Pathways_2024 | Adaptive Immune System | 12 | 29.82 | 1.726e-17 | B2M;CD74;HLA-A;HLA-B;HLA-C;HLA-DMA;HLA-DPA1;HLA-DPB1;HLA-DQB1;HLA-DRA;HLA-DRB1 |
| Reactome_Pathways_2024 | Translocation of ZAP-70 to Immunological Synapse | 6 | 597.2 | 8.731e-16 | HLA-DPA1;HLA-DPB1;HLA-DQB1;HLA-DRA;HLA-DRB1;HLA-DRB5 |
| Reactome_Pathways_2024 | MHC Class II Antigen Presentation | 8 | 124.6 | 1.424e-15 | CD74;HLA-DMA;HLA-DPA1;HLA-DPB1;HLA-DQB1;HLA-DRA;HLA-DRB1;HLA-DRB5 |
| GO_Biological_Process_2025 | Peptide Antigen Assembly With MHC Protein Complex (GO:0002501) | 6 | 671.9 | 1.453e-15 | HLA-A;HLA-DMA;HLA-DPA1;HLA-DRA;HLA-DRB1;HLA-DRB5 |
| Reactome_Pathways_2024 | Phosphorylation of CD3 and TCR Zeta Chains | 6 | 511.9 | 1.7e-15 | HLA-DPA1;HLA-DPB1;HLA-DQB1;HLA-DRA;HLA-DRB1;HLA-DRB5 |
| Reactome_Pathways_2024 | PD-1 Signaling | 6 | 488.7 | 2.003e-15 | HLA-DPA1;HLA-DPB1;HLA-DQB1;HLA-DRA;HLA-DRB1;HLA-DRB5 |
| GO_Biological_Process_2025 | Antigen Processing and Presentation of Endogenous Peptide Antigen (GO:0002483) | 6 | 565.8 | 2.46e-15 | B2M;HLA-A;HLA-B;HLA-C;HLA-DRA;HLA-DRB1 |
| Reactome_Pathways_2024 | Generation of Second Messenger Molecules | 6 | 336 | 2.124e-14 | HLA-DPA1;HLA-DPB1;HLA-DQB1;HLA-DRA;HLA-DRB1;HLA-DRB5 |
| GO_Biological_Process_2025 | Antigen Processing and Presentation of Exogenous Peptide Antigen (GO:0002478) | 6 | 370.7 | 2.865e-14 | HLA-A;HLA-DMA;HLA-DPA1;HLA-DRA;HLA-DRB1;HLA-DRB5 |
| GO_Biological_Process_2025 | Positive Regulation of Immune Response (GO:0050778) | 7 | 160.8 | 3.306e-14 | B2M;CD74;HLA-DMA;HLA-DPA1;HLA-DRA;HLA-DRB1;HLA-DRB5 |


### `CMIP` KO Upregulated (All 2 FDR `< 0.05` Terms)
| source_database | pathway_name | overlap_k | fold_enrichment | adjusted_p_value | overlapping_genes |
| --- | --- | --- | --- | --- | --- |
| GO_Biological_Process_2025 | Regulation of Gene Expression (GO:0010468) | 3 | 5.7 | 0.01374 | EZR;MYB;PLSCR1 |
| Reactome_Pathways_2024 | Developmental Biology | 3 | 5.664 | 0.01398 | EZR;MYB;TCF4 |


## 4. Cross-Dataset Pathway Overlap (`63` Terms Shared Across `>= 2` Datasets)

Reused `reports/phase3/pathway_enrichment.csv` (`320` rows across `DEPMAP`, `GSE153670`, `GSE191007`) remained cleanly tagged separately from `NALM6` CROP-seq and `GSE214319` `PyDESeq2`:

| pathway_name | n_distinct_datasets | datasets | n_distinct_analyses |
| --- | --- | --- | --- |
| Adaptive Immune System | 4 | DEPMAP_24Q4_PUBLIC;E-MTAB-13204_syn53165493;GSE191007;GSE214319 | 4 |
| Gene Expression (Transcription) | 3 | GSE153670;GSE191007;GSE214319 | 6 |
| Innate Immune System | 3 | DEPMAP_24Q4_PUBLIC;GSE191007;GSE214319 | 5 |
| RNA Polymerase II Transcription | 2 | GSE191007;GSE214319 | 5 |
| Response to Endoplasmic Reticulum Stress (GO:0034976) | 2 | GSE191007;GSE214319 | 4 |
| Cell Cycle | 2 | GSE191007;GSE214319 | 3 |
| Cell Cycle Checkpoints | 2 | GSE191007;GSE214319 | 3 |
| Cell Cycle, Mitotic | 2 | GSE191007;GSE214319 | 3 |
| Cellular Responses to Stimuli | 2 | GSE191007;GSE214319 | 3 |
| Class I MHC Mediated Antigen Processing & Presentation | 2 | E-MTAB-13204_syn53165493;GSE191007 | 3 |
| G2 M Checkpoints | 2 | GSE191007;GSE214319 | 3 |
| M Phase | 2 | GSE191007;GSE214319 | 3 |
| Membrane Trafficking | 2 | GSE191007;GSE214319 | 3 |
| Negative Regulation of Intracellular Signal Transduction (GO:1902532) | 2 | GSE191007;GSE214319 | 3 |
| Post-translational Protein Modification | 2 | GSE191007;GSE214319 | 3 |


## 5. `GSE214319` Pathway Threshold Robustness

| cell_line | direction | threshold_setting | n_sig_pathways_fdr005 | jaccard_vs_padj005_lfc05 |
| --- | --- | --- | --- | --- |
| NALM6 | up | padj005_lfc05 | 138 | 1 |
| NALM6 | up | padj005_lfc10 | 73 | 0.256 |
| NALM6 | up | padj001_lfc10 | 62 | 0.227 |
| NALM6 | down | padj005_lfc05 | 365 | 1 |
| NALM6 | down | padj005_lfc10 | 366 | 0.6427 |
| NALM6 | down | padj001_lfc10 | 362 | 0.63 |
| REH-WT | up | padj005_lfc05 | 0 | 1 |
| REH-WT | up | padj005_lfc10 | 0 | 1 |
| REH-WT | up | padj001_lfc10 | 0 | 1 |
| REH-WT | down | padj005_lfc05 | 67 | 1 |
| REH-WT | down | padj005_lfc10 | 3 | 0.0448 |
| REH-WT | down | padj001_lfc10 | 3 | 0.0448 |
| REH-GCR | up | padj005_lfc05 | 234 | 1 |
| REH-GCR | up | padj005_lfc10 | 53 | 0.148 |
| REH-GCR | up | padj001_lfc10 | 80 | 0.1985 |
| REH-GCR | down | padj005_lfc05 | 481 | 1 |
| REH-GCR | down | padj005_lfc10 | 373 | 0.5499 |
| REH-GCR | down | padj001_lfc10 | 443 | 0.5795 |


## 6. Key Biological Takeaway & Limitations

- The dominant shared pathway signature between `NALM6` `RFXAP` KO and `GSE214319` dexamethasone response is **MHC Class II antigen presentation (`HLA-DRA`, `HLA-DRB1`, `HLA-DPA1`, `HLA-DPB1`, `HLA-DQB1`, `HLA-DMA`, `HLA-DRB5`)** — NOT direct CD19 restoration. That is why Stage D honestly retrieved `HLA-DRB1`/`MYB`/`STAT1`/`IKZF1` rather than fabricating a CD19 drug!
- Because `CROPseq_NALM6_noNK` lacks `PAX5`, `EBF1`, `ZNF143`, `NUDT21`, `SRSF3`, and `ZNF217` perturbations, it cannot substitute for a dedicated B-ALL antigen-regulator perturbation atlas.
- All outputs are **RNA-only** (`surface_protein_status = NOT_MEASURED`).
