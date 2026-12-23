# Phase 27 Scientific Research Report: CellGemma-Guided Discovery of Drugs That Restore CAR-T Target Antigens

**Generated UTC:** `2026-12-21T09:08:20Z`  
**Pipeline Entry Point:** `python -m src.pipeline.phase27_pipeline`  
**Total Budget:** INR 0 (free public datasets, open-source Python packages, public REST APIs)  
**CellGemma Inference Status:** **`NOT_EXECUTED`** (`predictions_loaded = 0`, `b_all_decoder_matched = False`)  
**Phases 0-26 Preserved:** Yes (zero existing files modified or overwritten)

---

## Executive Summary

1. **GSE214319 NCBI raw counts recovered programmatically (`Stage A`):** All **`12 / 12`** B-ALL cell-line drug-treatment samples (`NALM6`, `REH-WT`, `REH-GCR`, `n=2` dexamethasone vs `n=2` vehicle) plus **`6 / 9`** healthy donor BM B-cell references (`39,376` Entrez genes) were retrieved directly (`0.91 MB` raw counts, no `106 GB` FASTQ download). Three untreated healthy-donor GSMs (`GSM6604084`, `GSM6604087`, `GSM6604090`, all `healthy2` `GPL20301`) were absent from NCBI's automated `rnaseq_counts` output and flagged honestly. NCBI `log2(TPM+1)` correlated strongly with author-provided DESeq2 VST (`Spearman rho = 0.8993-0.9031`, `Pearson r >= 0.9052`, `5`-antigen delta direction concordance `13/15`).
2. **Count-based PyDESeq2 (`0.7.0`) analysis (`Stage B`):** Performed **separately per cell line** with `3` sensitivity runs (`min_total_count=20`, `min_total_count=1`, `fit_type=mean`). Importantly, **dexamethasone is NOT a CD19-restoration hit**: it does not significantly elevate `CD19` across B-ALL lines (and reduces `CD19`/`CD22` in steroid-sensitized `REH-GCR` — see Table 1). Because `n=2` vs `2` offers low statistical power, every result carries explicit Wald and cautious `t(df=2)` uncertainty intervals.
3. **NALM6 CROP-seq reuse & GO/Reactome enrichment (`Stage C`):** Reused all `17` `CROPseq_NALM6_noNK` targets (`0` NK cells, `1` pooled 10x lane — `3` sgRNAs are **not** independent biological replicates), combined with offline exact Fisher ORA (`Reactome_Pathways_2024`, `GO_Biological_Process_2025`), reused Phase 3 pathway enrichment (`320` rows), and derived **`28` upstream target genes dynamically** (zero hardcoded drug IDs). `63` FDR-significant pathways overlapped across `>= 2` datasets.
4. **Dynamic UniProt -> ChEMBL -> PubChem discovery (`Stage D`):** Starting strictly from Stage C's derived target genes (zero hardcoded compound IDs or candidate names), mapped **`14 / 28`** human targets in ChEMBL, retrieving **`254`** bioactivity records (`254` high-confidence single-protein exact `=` potency records), **`61`** mechanism records, and **`70`** unique discovered compounds with structures/descriptors. Undrugged targets are recorded honestly: `['ZNF143', 'PAX5', 'HLA-DMA', 'HLA-DPA1', 'HLA-DPB1', 'HLA-DQB1', 'HLA-DRA', 'SPPL3', 'EBF1', 'TMEM131L', 'CMIP', 'TCF3', 'CD79A', 'KLF16']`.
5. **Transparent evidence-weighted ranking (`Stage E`):** Evaluated **`76`** candidates x `5` antigens = **`380`** pairs (`score ceiling = 0.70`, zero post-treatment surface-protein proof): `{'LOW': 193, 'INSUFFICIENT_EVIDENCE': 180, 'MODERATE': 7}`. **`HIGH = 0`** across all pairs. **CellGemma contributed `0.00`** because no verified executed Kaggle perturbation outputs exist in this workspace.

---

## Stage A & Stage B — GSE214319 Raw-Count QC & PyDESeq2 Results

### Per-Cell-Line PyDESeq2 Summary (`dexamethasone` vs `vehicle`, RNA Only)
- **NALM6** (`n=2` dex vs `n=2` veh): `19784` genes tested (`19592` filtered `<10` counts), `7517` DEGs at `padj<0.05` (`3792` up, `3725` down; `3407` at `|LFC|>=1`); shrinkage: `lfc_shrink_ok:condition[T.dexamethasone]`.
- **REH-WT** (`n=2` dex vs `n=2` veh): `21278` genes tested (`18098` filtered `<10` counts), `967` DEGs at `padj<0.05` (`531` up, `436` down; `8` at `|LFC|>=1`); shrinkage: `lfc_shrink_ok:condition[T.dexamethasone]`.
- **REH-GCR** (`n=2` dex vs `n=2` veh): `22035` genes tested (`17341` filtered `<10` counts), `13648` DEGs at `padj<0.05` (`7073` up, `6575` down; `7578` at `|LFC|>=1`); shrinkage: `lfc_shrink_ok:condition[T.dexamethasone]`.

### Table 1: Five Target Antigens in GSE214319 (`PyDESeq2`, Separate Cell Lines, Exploratory `n=2 vs 2`)
| cell_line | target_antigen | raw_total_count | baseMean | log2FoldChange | log2FoldChange_shrunk | lfcSE | pvalue | padj | evidence_label |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| NALM6 | CD19 | 33447 | 8121 | 0.4818 | 0.4602 | 0.1563 | 0.002052 | 0.007221 | RNA_UP |
| NALM6 | CD22 | 8173 | 2023 | -1.258 | -1.232 | 0.1537 | 2.772e-16 | 6.196e-15 | RNA_DOWN |
| NALM6 | MS4A1 | 89 | 21.14 | 3.648 | 3.27 | 0.8259 | 1.001e-05 | 5.929e-05 | RNA_UP |
| NALM6 | CD33 | 663 | 157.6 | 1.844 | 1.776 | 0.2773 | 2.932e-11 | 4.02e-10 | RNA_UP |
| NALM6 | CD276 | 1 | NaN | NaN | NaN | NaN | NaN | NaN | LOW_COUNT_FILTERED |
| REH-WT | CD19 | 15586 | 3860 | -0.106 | -0.07182 | 0.06658 | 0.1112 | 0.401 | RNA_NO_SIGNIFICANT_CHANGE |
| REH-WT | CD22 | 59394 | 1.48e+04 | 0.08246 | 0.06057 | 0.05571 | 0.1388 | 0.4533 | RNA_NO_SIGNIFICANT_CHANGE |
| REH-WT | MS4A1 | 94 | 23.01 | -0.7504 | -0.01898 | 0.5168 | 0.1465 | NaN | INSUFFICIENT_EVIDENCE |
| REH-WT | CD33 | 107 | 26.4 | 0.005119 | 0.0001766 | 0.4823 | 0.9915 | NaN | INSUFFICIENT_EVIDENCE |
| REH-WT | CD276 | 1 | NaN | NaN | NaN | NaN | NaN | NaN | LOW_COUNT_FILTERED |
| REH-GCR | CD19 | 11123 | 2203 | -2.425 | -2.419 | 0.1014 | 1.733e-126 | 7.825e-125 | RNA_DOWN |
| REH-GCR | CD22 | 30296 | 5980 | -2.494 | -2.489 | 0.08635 | 2.052e-183 | 1.773e-181 | RNA_DOWN |
| REH-GCR | MS4A1 | 48 | 10.52 | -0.9162 | -0.5847 | 0.8297 | 0.2695 | 0.3443 | RNA_NO_SIGNIFICANT_CHANGE |
| REH-GCR | CD33 | 154 | 44.9 | 2.187 | 2.082 | 0.4042 | 6.304e-08 | 1.942e-07 | RNA_UP |
| REH-GCR | CD276 | 2 | NaN | NaN | NaN | NaN | NaN | NaN | LOW_COUNT_FILTERED |


### Table 2: Stage B Sensitivity Checks (`min_total_count` & dispersion fit)
| cell_line | sensitivity_setting | n_genes_tested_sensitivity | n_sig_sensitivity_padj005 | spearman_rho_lfc_vs_primary | jaccard_sig_padj005_vs_primary |
| --- | --- | --- | --- | --- | --- |
| NALM6 | filter_strict_20 | 18200 | 7534 | 1 | 0.984 |
| NALM6 | filter_loose_1 | 25517 | 7442 | 1 | 0.9874 |
| NALM6 | disp_fit_mean | 19784 | 4482 | 0.9996 | 0.5057 |
| REH-WT | filter_strict_20 | 19591 | 960 | 1 | 0.9703 |
| REH-WT | filter_loose_1 | 27627 | 929 | 1 | 0.9308 |
| REH-WT | disp_fit_mean | 21278 | 5 | 0.9998 | 0.0041 |
| REH-GCR | filter_strict_20 | 20161 | 13398 | 1 | 0.962 |
| REH-GCR | filter_loose_1 | 28699 | 13394 | 1 | 0.9587 |
| REH-GCR | disp_fit_mean | 22035 | 10093 | 1 | 0.6665 |


*Key `n=2` fragility finding:* While `LFC` rank correlation remained near `1.000` (`>= 0.9996`) across every sensitivity configuration, switching dispersion fitting from `parametric` to `mean` sharply reduced `padj < 0.05` calls (especially **`REH-WT`: `967 -> 5` DEGs, `Jaccard = 0.0041`**). Because `df = 2 < 3`, PyDESeq2 warned that log-dispersion MAD estimates are poorly determined; therefore `GSE214319` `n=2` hits are capped at `LOW` confidence in Stage E rather than promoted to `MODERATE`.

---

## Stage C — NALM6 CROP-seq (`noNK`) & Pathway Enrichment

*All `17` perturbation targets come from `1` pooled 10x lane (`13,881` cells, `0` NK co-culture cells). Three sgRNAs per gene are NOT independent biological replicates; no cell-level `p`-values are computed.*

### Table 3: NALM6 CROP-seq 17 Targets Summary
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


### Table 4: Top Cross-Dataset Enriched Pathways (`FDR < 0.05`, Exact Term Match)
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


---

## Stage D — Dynamic Target-to-Compound Discovery (Zero Hardcoded Drugs)

Derived target list (`28` genes): `MS4A1, CD22, CD19, CD276, CD33, NUDT21, ZNF143, PAX5, SRSF3, HLA-DMA, HLA-DPA1, HLA-DPB1, HLA-DQB1, HLA-DRA, HLA-DRB1, HLA-DRB5, MYB, SPPL3, EBF1, TMEM131L, IKZF1, STAT1, CMIP, TCF3, CD79A, KLF16, CD79B, ZC3H11A`

### Table 5: ChEMBL Target Resolution & Bioactivity Coverage
| gene_symbol | uniprot_accession | chembl_target_id | chembl_target_type | target_status | n_bioactivity_records | n_high_confidence_exact_records | n_mechanism_records |
| --- | --- | --- | --- | --- | --- | --- | --- |
| MS4A1 | P11836 | CHEMBL2058 | SINGLE PROTEIN | RESOLVED | 0 | 0 | 19 |
| CD22 | P20273 | CHEMBL3218 | SINGLE PROTEIN | RESOLVED | 48 | 48 | 13 |
| CD19 | P15391 | CHEMBL3390821 | SINGLE PROTEIN | RESOLVED | 0 | 0 | 17 |
| CD276 | Q5ZPR3 | CHEMBL3712879 | SINGLE PROTEIN | RESOLVED | 0 | 0 | 2 |
| CD33 | P20138 | CHEMBL1842 | SINGLE PROTEIN | RESOLVED | 0 | 0 | 6 |
| NUDT21 | O43809 | CHEMBL5724780 | SINGLE PROTEIN | RESOLVED | 1 | 1 | 0 |
| ZNF143 | P52747 | NaN | NaN | NO_HUMAN_CHEMBL_TARGET | 0 | 0 | 0 |
| PAX5 | Q02548 | NaN | NaN | NO_HUMAN_CHEMBL_TARGET | 0 | 0 | 0 |
| SRSF3 | P84103 | CHEMBL6066169 | SINGLE PROTEIN | RESOLVED | 3 | 3 | 0 |
| HLA-DMA | P28067 | NaN | NaN | NO_HUMAN_CHEMBL_TARGET | 0 | 0 | 0 |
| HLA-DPA1 | P20036 | NaN | NaN | NO_HUMAN_CHEMBL_TARGET | 0 | 0 | 0 |
| HLA-DPB1 | P04440 | NaN | NaN | NO_HUMAN_CHEMBL_TARGET | 0 | 0 | 0 |
| HLA-DQB1 | P01920 | NaN | NaN | NO_HUMAN_CHEMBL_TARGET | 0 | 0 | 0 |
| HLA-DRA | P01903 | NaN | NaN | NO_HUMAN_CHEMBL_TARGET | 0 | 0 | 0 |
| HLA-DRB1 | P01911 | CHEMBL3831291 | SINGLE PROTEIN | RESOLVED | 80 | 80 | 2 |
| HLA-DRB5 | Q30154 | CHEMBL3988561 | PROTEIN FAMILY | RESOLVED | 0 | 0 | 1 |
| MYB | P10242 | CHEMBL5169115 | SINGLE PROTEIN | RESOLVED | 26 | 26 | 0 |
| SPPL3 | Q8TCT6 | NaN | NaN | NO_HUMAN_CHEMBL_TARGET | 0 | 0 | 0 |
| EBF1 | Q9UH73 | NaN | NaN | NO_HUMAN_CHEMBL_TARGET | 0 | 0 | 0 |
| TMEM131L | A2VDJ0 | NaN | NaN | NO_HUMAN_CHEMBL_TARGET | 0 | 0 | 0 |
| IKZF1 | Q13422 | CHEMBL4739685 | SINGLE PROTEIN | RESOLVED | 13 | 13 | 0 |
| STAT1 | P42224 | CHEMBL6101 | SINGLE PROTEIN | RESOLVED | 80 | 80 | 0 |
| CMIP | Q8IY22 | NaN | NaN | NO_HUMAN_CHEMBL_TARGET | 0 | 0 | 0 |
| TCF3 | Q9HCS4 | NaN | NaN | NO_HUMAN_CHEMBL_TARGET | 0 | 0 | 0 |
| CD79A | P11912 | NaN | NaN | NO_HUMAN_CHEMBL_TARGET | 0 | 0 | 0 |
| KLF16 | Q9BXK1 | NaN | NaN | NO_HUMAN_CHEMBL_TARGET | 0 | 0 | 0 |
| CD79B | P40259 | CHEMBL3712852 | SINGLE PROTEIN | RESOLVED | 1 | 1 | 1 |
| ZC3H11A | O75152 | CHEMBL6067018 | SINGLE PROTEIN | RESOLVED | 2 | 2 | 0 |


*Critical caveat:* Biochemical `IC50`/`Ki`/`Kd`/`EC50`/`pChEMBL` measurements indicate target binding/inhibition in isolated or heterogenous assay formats — **never** proof of cellular efficacy in B-ALL, transcriptional antigen restoration, or surface protein recovery.

---

## Stage E — Integrated Compound x Antigen Prioritization

**Confidence distribution:** `{'LOW': 193, 'INSUFFICIENT_EVIDENCE': 180, 'MODERATE': 7}`  
**Role classification:** `{'EXPLORATORY_HYPOTHESIS': 193, 'INSUFFICIENT_DATA': 180, 'ADVERSE_SIGNAL_RNA_DOWN': 4, 'RESTORATION_HYPOTHESIS_RNA_ONLY': 2, 'CHECKPOINT_UP_CAUTION_RNA_ONLY': 1}`  
**CellGemma status:** `NOT_EXECUTED` (score weight `0.00` until verified outputs are supplied via `--cellgemma-bundle`)

### Table 6: All `MODERATE` Confidence Pairs (RNA-Only; Restoration Hypotheses vs Adverse `RNA_DOWN` Signals)
| overall_rank | candidate_name | target_antigen_display | direction_drug_rna | role_classification | priority_score_0_to_0_70 | drug_rna_datasets | collateral_flags | safety_flags |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | Panobinostat | CD22 | RNA_UP | RESTORATION_HYPOTHESIS_RNA_ONLY | 0.21 | GSE78234 | CD33(GSE78234) | NaN |
| 2 | Panobinostat | CD20/MS4A1 | RNA_UP | RESTORATION_HYPOTHESIS_RNA_ONLY | 0.21 | GSE78234 | CD33(GSE78234) | NaN |
| 3 | Decitabine | CD276 | RNA_UP | CHECKPOINT_UP_CAUTION_RNA_ONLY | 0.19 | GSE212591 | NaN | CD276:immune_checkpoint_dual_role_caution |
| 4 | Dexamethasone | CD22 | RNA_DOWN | ADVERSE_SIGNAL_RNA_DOWN | 0 | GSE214319 | CD19(GSE214319) | NaN |
| 5 | Malt1-Mi2 | CD22 | RNA_DOWN | ADVERSE_SIGNAL_RNA_DOWN | 0 | GSE221273 | MS4A1(GSE221273);CD276_UP_OR_TREND | NaN |
| 6 | Malt1-Mi2 | CD20/MS4A1 | RNA_DOWN | ADVERSE_SIGNAL_RNA_DOWN | 0 | GSE221273 | CD22(GSE221273);CD276_UP_OR_TREND | NaN |
| 7 | Panobinostat | CD33 | RNA_DOWN | ADVERSE_SIGNAL_RNA_DOWN | 0 | GSE78234 | NaN | CD33:missing_GTEx_cache_myeloid_risk |


### Table 7: Leading `CD19` Hypotheses (Strictly `LOW` / `INSUFFICIENT_EVIDENCE` — No Confirmed CD19 Restorer)
| overall_rank | candidate_name | molecule_chembl_id | linked_target_genes | direction_drug_rna | confidence_category | priority_score_0_to_0_70 | best_pchembl_value | drug_rna_datasets | safety_flags |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 8 | CHEMBL1253324 | CHEMBL1253324 | HLA-DRB1 | NOT_TESTED | LOW | 0.19 | 9.22 | NaN | NaN |
| 13 | CHEMBL292340 | CHEMBL292340 | HLA-DRB1 | NOT_TESTED | LOW | 0.187 | 8.85 | NaN | NaN |
| 18 | CHEMBL79117 | CHEMBL79117 | HLA-DRB1 | NOT_TESTED | LOW | 0.187 | 8.85 | NaN | NaN |
| 23 | CHEMBL1253322 | CHEMBL1253322 | HLA-DRB1 | NOT_TESTED | LOW | 0.178 | 8.4 | NaN | NaN |
| 28 | CHEMBL1253325 | CHEMBL1253325 | HLA-DRB1 | NOT_TESTED | LOW | 0.178 | 8.4 | NaN | NaN |
| 33 | CHEMBL421516 | CHEMBL421516 | HLA-DRB1 | NOT_TESTED | LOW | 0.1756 | 8.28 | NaN | NaN |
| 38 | CHEMBL321336 | CHEMBL321336 | MYB | NOT_TESTED | LOW | 0.1712 | 8.06 | NaN | NaN |
| 43 | CHEMBL228363 | CHEMBL228363 | MYB | NOT_TESTED | LOW | 0.1708 | 8.04 | NaN | NaN |
| 48 | CHEMBL5188413 | CHEMBL5188413 | MYB | NOT_TESTED | LOW | 0.1692 | 7.96 | NaN | NaN |
| 53 | CHEMBL5184353 | CHEMBL5184353 | MYB | NOT_TESTED | LOW | 0.167 | 7.85 | NaN | NaN |
| 58 | CHEMBL5198083 | CHEMBL5198083 | MYB | NOT_TESTED | LOW | 0.167 | 7.85 | NaN | NaN |
| 63 | CHEMBL4442805 | CHEMBL4442805 | MYB | NOT_TESTED | LOW | 0.166 | 7.8 | NaN | NaN |


### Table 8: Leading `CD22` Hypotheses
| overall_rank | candidate_name | molecule_chembl_id | linked_target_genes | direction_drug_rna | confidence_category | priority_score_0_to_0_70 | best_pchembl_value | drug_rna_datasets | collateral_flags |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | Panobinostat | NaN | NaN | RNA_UP | MODERATE | 0.21 | NaN | GSE78234 | CD33(GSE78234) |
| 4 | Dexamethasone | NaN | NaN | RNA_DOWN | MODERATE | 0 | NaN | GSE214319 | CD19(GSE214319) |
| 5 | Malt1-Mi2 | NaN | NaN | RNA_DOWN | MODERATE | 0 | NaN | GSE221273 | MS4A1(GSE221273);CD276_UP_OR_TREND |
| 9 | CHEMBL1253324 | CHEMBL1253324 | HLA-DRB1 | NOT_TESTED | LOW | 0.19 | 9.22 | NaN | NaN |
| 14 | CHEMBL292340 | CHEMBL292340 | HLA-DRB1 | NOT_TESTED | LOW | 0.187 | 8.85 | NaN | NaN |
| 19 | CHEMBL79117 | CHEMBL79117 | HLA-DRB1 | NOT_TESTED | LOW | 0.187 | 8.85 | NaN | NaN |
| 24 | CHEMBL1253322 | CHEMBL1253322 | HLA-DRB1 | NOT_TESTED | LOW | 0.178 | 8.4 | NaN | NaN |
| 29 | CHEMBL1253325 | CHEMBL1253325 | HLA-DRB1 | NOT_TESTED | LOW | 0.178 | 8.4 | NaN | NaN |


---

## Scientific Limitations & Mandatory Non-Claims

1. **RNA expression does NOT prove surface-antigen restoration.** Paired `MENDELEY_X6KKJP7XYV` AbSeq vs RNA (`n=3` pairs) demonstrates severe surface CD19 loss despite near-flat mRNA. Every RNA dataset in Phase 27 (`GSE214319`, `GSE78234`, `GSE272398`, `cropseq_nalm6.rds`) has `surface_protein_status = NOT_MEASURED`.
2. **Two biological replicates (`GSE214319`, `GSE272398`) provide low statistical certainty.** Empirical Bayes dispersion shrinkage mitigates instability somewhat, but `n=2` contrasts remain exploratory.
3. **Single-lane scRNA pseudoreplication (`cropseq_nalm6.rds`).** `3` sgRNAs per gene do not constitute independent biological replicates. `IFNGR2` is unexpressed; `KLF16` and `SPPL3` exhibit positive self-deltas rather than RNA depletion.
4. **No cross-modality pooling.** Bulk RNA-seq counts (`GSE214319`), author VST, Affymetrix `GPL570` microarray RMA `log2` (`GSE78234`), RSEM/DESeq2 (`GSE272398`), and 10x CROP-seq `log1p(CP10k)` remain strictly separated.
5. **Biochemical potency does NOT prove B-ALL cellular activity, selectivity, or clinical safety.**
6. **CellGemma status:** `NOT_EXECUTED`. Zero official CellGemma `ExpressionDecoder` checkpoints (`0 / 13`) match B-ALL. Do not interpret baseline heuristics or dynamic ChEMBL outputs as CellGemma predictions.
7. **Clinical disclaimer:** Computational prioritization generates future wet-lab hypotheses only — NOT therapeutic recommendations or CAR-T efficacy claims.

---

## Recommended Experimental Validation Next Steps (All `NOT_YET_PERFORMED`)

1. **Optional technical CellGemma execution on free Kaggle `GPU T4 x2`:** Upload existing `kaggle_stage1_bundle.zip` (`12.88 MB`), run the `JAK1`-only smoke test first, and import verified raw output JSONL with:
   ```bash
   python -m src.pipeline.phase27_pipeline --stages stage_e,plots,report --cellgemma-bundle <path/to/phase26_stage1_jak1_raw_output.jsonl>
   ```
2. **Matched RNA + surface-protein wet-lab panel (building on Phase 20 blueprint):**
   - Prioritize subtype-specific RNA-only positive leads (`KOPN-8`, `SEM`, `REH`, `NALM-6`) alongside vehicle (`DMSO`/`EtOH`) and untreated controls across `n >= 4` independent biological replicates.
   - Measure **both** RT-qPCR/RNA-seq **and** flow-cytometry surface MFI + `% positive` for `CD19`, `CD22`, `CD20/MS4A1`, `CD33`, and `CD276` simultaneously with viability/apoptosis (to detect collateral antigen loss or cytotoxicity artifacts).
   - For high-potency ChEMBL target hits with **zero** B-ALL drug-RNA data, run a small dose-response screen only after checking target expression in the chosen B-ALL line and normal-tissue safety (`GTEx`/`HPA`, DepMap essentiality).
3. **Key unresolved external data gap:** No multi-replicate, multi-drug, paired RNA + surface-antigen B-ALL perturbation dataset currently exists in public caches; generating such a benchmark (or acquiring an external CITE-seq drug screen in B-ALL) is required before any candidate can reach `HIGH` confidence.

---

## Figures Generated (`reports/phase27/figures/`)

- `fig1_gse214319_vst_vs_ncbi_counts.png`
- `fig2_gse214319_pydeseq2_volcano_and_antigens.png`
- `fig3_nalm6_cropseq_17targets_antigens.png`
- `fig4_pathway_enrichment_and_robustness.png`
- `fig5_chembl_dynamic_bioactivity.png`
- `fig6_stage_e_candidate_ranking_breakdown.png`
