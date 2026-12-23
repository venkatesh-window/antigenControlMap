# Phase 18: External B-ALL RNA Evidence Integration (`GSE214319`, `GSE78234`, `GSE272398`)

- **Generated UTC:** `2026-12-20T03:46:38Z`
- **Total Evidence Records:** `45` (`duplicates=0`)
- **Label Distribution:** `{"INSUFFICIENT_EVIDENCE": 4, "NOT_MEASURED": 2, "RNA_DOWN": 3, "RNA_NO_SIGNIFICANT_CHANGE": 34, "RNA_UP": 2}`
- **Modality/Platform Groups:** `{"microarray_gpl570_rma_log2": 20, "rnaseq_gpl24676_deseq2_vst": 15, "rnaseq_gpl24676_rsem_deseq2": 10}`
- **CellGemma Decoder Training Eligibility:** **`False` (0 / 45 records)** — external RNA evidence/reference layer only.
- **Pooled Effect Sizes Computed:** **`False`** — incompatible modalities, perturbations, and cell lines are never combined.
- **Total-Protein / Surface-Protein Evidence:** **`NOT_MEASURED` (0 / 45 records)** — RNA changes do NOT prove CD19 or CD22 surface restoration.

## Generated Artifacts

- `reports/phase18/ball_external_evidence.csv` — full standardized 45-row table preserving raw per-replicate values, original gene/probeset IDs, HGNC symbols, stats, SHA-256 provenance, and limitations.
- `reports/phase18/ball_external_evidence.json` — machine-readable JSON companion (`schema_version: phase18.v1`).
- `reports/phase18/ball_cross_dataset_consistency.csv` — non-pooled per-`(gene_symbol, canonical_cell_line)` consistency matrix.
- `reports/phase18/phase18_provenance.json` — URLs, byte sizes, SHA-256 checksums, mapping policy, and labeling rules.

## Explicit Evidence Label Rules

- **`NOT_MEASURED`:** Gene absent from processed table or all-zero expected counts (`CD276` in `GSE272398`).
- **`RNA_UP` / `RNA_DOWN`:** Statistically supported directional RNA shift (`GSE272398`: genome-wide DESeq2 `padj < 0.05`; `GSE78234`: paired `n=4` BH-FDR across 20 tests `< 0.05`; `GSE214319`: requires all 3 `n=2` tests — Student, Welch, and paired BH-FDR `< 0.05`).
- **`INSUFFICIENT_EVIDENCE`:** Low-replicate test sensitivity where `GSE214319` (`n=2` vs `2` VST-only) yields conflicting significance across Student, Welch, and paired tests.
- **`RNA_NO_SIGNIFICANT_CHANGE`:** Measured gene with no statistically significant shift under the dataset's test.

## Modality Group 1: Bulk RNA-seq DESeq2 VST (`GSE214319`, Dexamethasone 48 h vs Ethanol Vehicle)

*Modality key: `rnaseq_gpl24676_deseq2_vst` | Unit: `delta_deseq2_vst` (NOT raw counts or `log2FC` at low counts) | Total/Surface protein: `NOT_MEASURED`.*

| cell_line | gene_display | original_gene_id | n_treated | n_control | mean_control | mean_treated | effect_size | effect_size_unit | adjusted_p_value | adjusted_p_value_welch | adjusted_p_value_paired | evidence_label |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| NALM6 | CD19 | ENSG00000177455 | 2 | 2 | 12.87 | 13.26 | 0.3864 | delta_deseq2_vst | 0.3225 | 0.3862 | 0.1967 | RNA_NO_SIGNIFICANT_CHANGE |
| REH-WT | CD19 | ENSG00000177455 | 2 | 2 | 11.71 | 11.58 | -0.1294 | delta_deseq2_vst | 0.2173 | 0.2349 | 0.156 | RNA_NO_SIGNIFICANT_CHANGE |
| REH-GCR | CD19 | ENSG00000177455 | 2 | 2 | 11.85 | 9.661 | -2.186 | delta_deseq2_vst | 0.01324 | 0.09839 | 0.1259 | INSUFFICIENT_EVIDENCE |
| NALM6 | CD22 | ENSG00000012124 | 2 | 2 | 11.8 | 10.63 | -1.17 | delta_deseq2_vst | 0.02706 | 0.06848 | 0.1259 | INSUFFICIENT_EVIDENCE |
| REH-WT | CD22 | ENSG00000012124 | 2 | 2 | 13.63 | 13.69 | 0.06217 | delta_deseq2_vst | 0.3225 | 0.4404 | 0.5582 | RNA_NO_SIGNIFICANT_CHANGE |
| REH-GCR | CD22 | ENSG00000012124 | 2 | 2 | 13.45 | 10.97 | -2.479 | delta_deseq2_vst | 0.002631 | 0.01495 | 0.1259 | INSUFFICIENT_EVIDENCE |
| NALM6 | MS4A1/CD20 | ENSG00000156738 | 2 | 2 | 6.568 | 7.303 | 0.7351 | delta_deseq2_vst | 0.06117 | 0.2292 | 0.1967 | RNA_NO_SIGNIFICANT_CHANGE |
| REH-WT | MS4A1/CD20 | ENSG00000156738 | 2 | 2 | 7.124 | 6.878 | -0.2457 | delta_deseq2_vst | 0.4065 | 0.5193 | 0.5989 | RNA_NO_SIGNIFICANT_CHANGE |
| REH-GCR | MS4A1/CD20 | ENSG00000156738 | 2 | 2 | 6.865 | 6.632 | -0.2327 | delta_deseq2_vst | 0.4942 | 0.5727 | 0.6072 | RNA_NO_SIGNIFICANT_CHANGE |
| NALM6 | CD33 | ENSG00000105383 | 2 | 2 | 7.597 | 8.672 | 1.075 | delta_deseq2_vst | 0.09163 | 0.2292 | 0.3017 | RNA_NO_SIGNIFICANT_CHANGE |
| REH-WT | CD33 | ENSG00000105383 | 2 | 2 | 7.095 | 7.147 | 0.05206 | delta_deseq2_vst | 0.8216 | 0.8463 | 0.7545 | RNA_NO_SIGNIFICANT_CHANGE |
| REH-GCR | CD33 | ENSG00000105383 | 2 | 2 | 7.055 | 8.002 | 0.9473 | delta_deseq2_vst | 0.02353 | 0.04358 | 0.1841 | INSUFFICIENT_EVIDENCE |
| NALM6 | CD276 | ENSG00000103855 | 2 | 2 | 7.337 | 7.304 | -0.03286 | delta_deseq2_vst | 0.8734 | 0.8735 | 0.3716 | RNA_NO_SIGNIFICANT_CHANGE |
| REH-WT | CD276 | ENSG00000103855 | 2 | 2 | 7.24 | 7.155 | -0.08532 | delta_deseq2_vst | 0.5324 | 0.628 | 0.6072 | RNA_NO_SIGNIFICANT_CHANGE |
| REH-GCR | CD276 | ENSG00000103855 | 2 | 2 | 7.222 | 7.279 | 0.05702 | delta_deseq2_vst | 0.6099 | 0.6767 | 0.655 | RNA_NO_SIGNIFICANT_CHANGE |

## Modality Group 2: Affymetrix `GPL570` Microarray RMA `log2` (`GSE78234`, Panobinostat 5 nM 24 h vs Control)

*Modality key: `microarray_gpl570_rma_log2` | Unit: `delta_rma_log2` (never merge with RNA-seq) | `Jurkat` is T-ALL (`is_b_all_context=False`) | Total/Surface protein: `NOT_MEASURED`.*

| cell_line | is_b_all_context | gene_display | original_gene_id | n_treated | n_control | mean_control | mean_treated | effect_size | effect_size_unit | p_value | adjusted_p_value | evidence_label |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| KOPN8 | True | CD19 | 206398_s_at | 4 | 4 | 11.63 | 11.66 | 0.03298 | delta_rma_log2 | 0.5401 | 0.7201 | RNA_NO_SIGNIFICANT_CHANGE |
| REH | True | CD19 | 206398_s_at | 4 | 4 | 9.797 | 9.629 | -0.1685 | delta_rma_log2 | 0.05265 | 0.1854 | RNA_NO_SIGNIFICANT_CHANGE |
| SEM | True | CD19 | 206398_s_at | 4 | 4 | 11.58 | 11.43 | -0.1554 | delta_rma_log2 | 0.09504 | 0.1854 | RNA_NO_SIGNIFICANT_CHANGE |
| Jurkat | False | CD19 | 206398_s_at | 4 | 4 | 4.471 | 4.33 | -0.1411 | delta_rma_log2 | 0.5189 | 0.7201 | RNA_NO_SIGNIFICANT_CHANGE |
| KOPN8 | True | CD22 | 204581_at;217422_s_at;220674_at;38521_at | 4 | 4 | 8.38 | 9.116 | 0.7361 | delta_rma_log2 | 0.004499 | 0.02999 | RNA_UP |
| REH | True | CD22 | 204581_at;217422_s_at;220674_at;38521_at | 4 | 4 | 7.83 | 7.798 | -0.03188 | delta_rma_log2 | 0.7068 | 0.7853 | RNA_NO_SIGNIFICANT_CHANGE |
| SEM | True | CD22 | 204581_at;217422_s_at;220674_at;38521_at | 4 | 4 | 7.59 | 7.492 | -0.09812 | delta_rma_log2 | 0.3783 | 0.582 | RNA_NO_SIGNIFICANT_CHANGE |
| Jurkat | False | CD22 | 204581_at;217422_s_at;220674_at;38521_at | 4 | 4 | 4.318 | 4.077 | -0.2413 | delta_rma_log2 | 0.09314 | 0.1854 | RNA_NO_SIGNIFICANT_CHANGE |
| KOPN8 | True | MS4A1/CD20 | 210356_x_at;217418_x_at;228592_at;228599_at | 4 | 4 | 7.202 | 9.998 | 2.796 | delta_rma_log2 | 0.0003662 | 0.007323 | RNA_UP |
| REH | True | MS4A1/CD20 | 210356_x_at;217418_x_at;228592_at;228599_at | 4 | 4 | 3.515 | 3.459 | -0.05612 | delta_rma_log2 | 0.6894 | 0.7853 | RNA_NO_SIGNIFICANT_CHANGE |
| SEM | True | MS4A1/CD20 | 210356_x_at;217418_x_at;228592_at;228599_at | 4 | 4 | 6.109 | 6.03 | -0.07875 | delta_rma_log2 | 0.6688 | 0.7853 | RNA_NO_SIGNIFICANT_CHANGE |
| Jurkat | False | MS4A1/CD20 | 210356_x_at;217418_x_at;228592_at;228599_at | 4 | 4 | 3.398 | 3.246 | -0.1521 | delta_rma_log2 | 0.2102 | 0.3503 | RNA_NO_SIGNIFICANT_CHANGE |
| KOPN8 | True | CD33 | 206120_at | 4 | 4 | 7.577 | 7.407 | -0.1701 | delta_rma_log2 | 0.07744 | 0.1854 | RNA_NO_SIGNIFICANT_CHANGE |
| REH | True | CD33 | 206120_at | 4 | 4 | 5.212 | 5.179 | -0.03284 | delta_rma_log2 | 0.8651 | 0.8651 | RNA_NO_SIGNIFICANT_CHANGE |
| SEM | True | CD33 | 206120_at | 4 | 4 | 6.918 | 6.29 | -0.6273 | delta_rma_log2 | 0.00127 | 0.0127 | RNA_DOWN |
| Jurkat | False | CD33 | 206120_at | 4 | 4 | 4.809 | 4.414 | -0.3953 | delta_rma_log2 | 0.01732 | 0.08662 | RNA_NO_SIGNIFICANT_CHANGE |
| KOPN8 | True | CD276 | 1552914_a_at;1559583_at;224859_at | 4 | 4 | 4.479 | 4.195 | -0.2844 | delta_rma_log2 | 0.06621 | 0.1854 | RNA_NO_SIGNIFICANT_CHANGE |
| REH | True | CD276 | 1552914_a_at;1559583_at;224859_at | 4 | 4 | 4.328 | 4.016 | -0.3121 | delta_rma_log2 | 0.07987 | 0.1854 | RNA_NO_SIGNIFICANT_CHANGE |
| SEM | True | CD276 | 1552914_a_at;1559583_at;224859_at | 4 | 4 | 4.341 | 4.135 | -0.2055 | delta_rma_log2 | 0.1019 | 0.1854 | RNA_NO_SIGNIFICANT_CHANGE |
| Jurkat | False | CD276 | 1552914_a_at;1559583_at;224859_at | 4 | 4 | 4.127 | 4.144 | 0.01614 | delta_rma_log2 | 0.8084 | 0.8509 | RNA_NO_SIGNIFICANT_CHANGE |

## Modality Group 3: Bulk RNA-seq RSEM + DESeq2 (`GSE272398`, `KOPN-8` `ZNF217` KO vs `sgScramble`)

*Modality key: `rnaseq_gpl24676_rsem_deseq2` | Unit: `deseq2_log2fc` (`hg38`, `GENCODE v37`) | Total/Surface protein: `NOT_MEASURED`.*

| cell_line | perturbation | gene_display | original_gene_id | n_treated | n_control | mean_control | mean_treated | effect_size | effect_size_unit | p_value | adjusted_p_value | evidence_label |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| KOPN-8 | CRISPR_KO_sgZNF217-1164 | CD19 | ENSG00000177455.15 | 2 | 2 | 1333 | 1456 | -0.05872 | deseq2_log2fc | 0.4223 | 0.8885 | RNA_NO_SIGNIFICANT_CHANGE |
| KOPN-8 | CRISPR_KO_sgZNF217-833 | CD19 | ENSG00000177455.15 | 2 | 2 | 1333 | 1616 | 0.07748 | deseq2_log2fc | 0.2456 | 0.8993 | RNA_NO_SIGNIFICANT_CHANGE |
| KOPN-8 | CRISPR_KO_sgZNF217-1164 | CD22 | ENSG00000012124.17 | 2 | 2 | 2445 | 2470 | -0.1682 | deseq2_log2fc | 0.006795 | 0.07116 | RNA_NO_SIGNIFICANT_CHANGE |
| KOPN-8 | CRISPR_KO_sgZNF217-833 | CD22 | ENSG00000012124.17 | 2 | 2 | 2445 | 2870 | 0.04228 | deseq2_log2fc | 0.4386 | 0.993 | RNA_NO_SIGNIFICANT_CHANGE |
| KOPN-8 | CRISPR_KO_sgZNF217-1164 | MS4A1/CD20 | ENSG00000156738.18 | 2 | 2 | 91 | 21.5 | -2.121 | deseq2_log2fc | 4.025e-08 | 1.668e-06 | RNA_DOWN |
| KOPN-8 | CRISPR_KO_sgZNF217-833 | MS4A1/CD20 | ENSG00000156738.18 | 2 | 2 | 91 | 17 | -2.455 | deseq2_log2fc | 1.131e-09 | 1.061e-07 | RNA_DOWN |
| KOPN-8 | CRISPR_KO_sgZNF217-1164 | CD33 | ENSG00000105383.15 | 2 | 2 | 518 | 508 | -0.1777 | deseq2_log2fc | 0.09007 | 0.4451 | RNA_NO_SIGNIFICANT_CHANGE |
| KOPN-8 | CRISPR_KO_sgZNF217-833 | CD33 | ENSG00000105383.15 | 2 | 2 | 518 | 609 | 0.03073 | deseq2_log2fc | 0.7102 | 0.993 | RNA_NO_SIGNIFICANT_CHANGE |
| KOPN-8 | CRISPR_KO_sgZNF217-1164 | CD276 | ENSG00000103855.18 | 2 | 2 | 0 | 0 | NaN | deseq2_log2fc | NaN | NaN | NOT_MEASURED |
| KOPN-8 | CRISPR_KO_sgZNF217-833 | CD276 | ENSG00000103855.18 | 2 | 2 | 0 | 0 | NaN | deseq2_log2fc | NaN | NaN | NOT_MEASURED |

## Cross-Dataset Consistency Matrix (Non-Pooled, Separated by Cell Line)

No cross-modality or cross-perturbation effect sizes are averaged or pooled. Notice in `KOPN-8` that Panobinostat (microarray) and `ZNF217` KO (RNA-seq) drive **opposite** directions on `MS4A1`/`CD20` (`RNA_UP` vs `RNA_DOWN`) while leaving `CD19` unchanged in both assays.

| gene_display | canonical_cell_line | is_b_all_context | datasets_present | modalities_present | consistency_status | pooled_effect_size_computed | surface_protein_status |
| --- | --- | --- | --- | --- | --- | --- | --- |
| CD19 | Jurkat | False | GSE78234 | microarray_gpl570_rma_log2 | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |
| CD19 | KOPN-8 | True | GSE272398;GSE78234 | microarray_gpl570_rma_log2;rnaseq_gpl24676_rsem_deseq2 | NO_REPLICATED_SIGNIFICANT_CHANGE_NON_POOLABLE | False | NOT_MEASURED |
| CD19 | NALM6 | True | GSE214319 | rnaseq_gpl24676_deseq2_vst | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |
| CD19 | REH | True | GSE214319;GSE78234 | microarray_gpl570_rma_log2;rnaseq_gpl24676_deseq2_vst | NO_REPLICATED_SIGNIFICANT_CHANGE_NON_POOLABLE | False | NOT_MEASURED |
| CD19 | REH-GCR | True | GSE214319 | rnaseq_gpl24676_deseq2_vst | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |
| CD19 | SEM | True | GSE78234 | microarray_gpl570_rma_log2 | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |
| CD22 | Jurkat | False | GSE78234 | microarray_gpl570_rma_log2 | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |
| CD22 | KOPN-8 | True | GSE272398;GSE78234 | microarray_gpl570_rma_log2;rnaseq_gpl24676_rsem_deseq2 | SIGNIFICANT_IN_SUBSET_UP_NON_POOLABLE | False | NOT_MEASURED |
| CD22 | NALM6 | True | GSE214319 | rnaseq_gpl24676_deseq2_vst | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |
| CD22 | REH | True | GSE214319;GSE78234 | microarray_gpl570_rma_log2;rnaseq_gpl24676_deseq2_vst | NO_REPLICATED_SIGNIFICANT_CHANGE_NON_POOLABLE | False | NOT_MEASURED |
| CD22 | REH-GCR | True | GSE214319 | rnaseq_gpl24676_deseq2_vst | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |
| CD22 | SEM | True | GSE78234 | microarray_gpl570_rma_log2 | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |
| CD276 | Jurkat | False | GSE78234 | microarray_gpl570_rma_log2 | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |
| CD276 | KOPN-8 | True | GSE272398;GSE78234 | microarray_gpl570_rma_log2;rnaseq_gpl24676_rsem_deseq2 | NO_REPLICATED_SIGNIFICANT_CHANGE_NON_POOLABLE | False | NOT_MEASURED |
| CD276 | NALM6 | True | GSE214319 | rnaseq_gpl24676_deseq2_vst | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |
| CD276 | REH | True | GSE214319;GSE78234 | microarray_gpl570_rma_log2;rnaseq_gpl24676_deseq2_vst | NO_REPLICATED_SIGNIFICANT_CHANGE_NON_POOLABLE | False | NOT_MEASURED |
| CD276 | REH-GCR | True | GSE214319 | rnaseq_gpl24676_deseq2_vst | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |
| CD276 | SEM | True | GSE78234 | microarray_gpl570_rma_log2 | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |
| CD33 | Jurkat | False | GSE78234 | microarray_gpl570_rma_log2 | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |
| CD33 | KOPN-8 | True | GSE272398;GSE78234 | microarray_gpl570_rma_log2;rnaseq_gpl24676_rsem_deseq2 | NO_REPLICATED_SIGNIFICANT_CHANGE_NON_POOLABLE | False | NOT_MEASURED |
| CD33 | NALM6 | True | GSE214319 | rnaseq_gpl24676_deseq2_vst | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |
| CD33 | REH | True | GSE214319;GSE78234 | microarray_gpl570_rma_log2;rnaseq_gpl24676_deseq2_vst | NO_REPLICATED_SIGNIFICANT_CHANGE_NON_POOLABLE | False | NOT_MEASURED |
| CD33 | REH-GCR | True | GSE214319 | rnaseq_gpl24676_deseq2_vst | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |
| CD33 | SEM | True | GSE78234 | microarray_gpl570_rma_log2 | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |
| MS4A1/CD20 | Jurkat | False | GSE78234 | microarray_gpl570_rma_log2 | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |
| MS4A1/CD20 | KOPN-8 | True | GSE272398;GSE78234 | microarray_gpl570_rma_log2;rnaseq_gpl24676_rsem_deseq2 | DISCORDANT_ACROSS_DISTINCT_PERTURBATIONS_AND_MODALITIES | False | NOT_MEASURED |
| MS4A1/CD20 | NALM6 | True | GSE214319 | rnaseq_gpl24676_deseq2_vst | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |
| MS4A1/CD20 | REH | True | GSE214319;GSE78234 | microarray_gpl570_rma_log2;rnaseq_gpl24676_deseq2_vst | NO_REPLICATED_SIGNIFICANT_CHANGE_NON_POOLABLE | False | NOT_MEASURED |
| MS4A1/CD20 | REH-GCR | True | GSE214319 | rnaseq_gpl24676_deseq2_vst | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |
| MS4A1/CD20 | SEM | True | GSE78234 | microarray_gpl570_rma_log2 | SINGLE_DATASET_SINGLE_PERTURBATION | False | NOT_MEASURED |

## RNA vs Total-Protein vs Surface-Protein Boundary

- **RNA evidence only:** All 45 records measure mRNA abundance (bulk RNA-seq VST, Affymetrix microarray RMA `log2`, or bulk RSEM/DESeq2).
- **Total protein:** `NOT_MEASURED` in all 3 datasets.
- **Cell-surface protein:** `NOT_MEASURED` in all 3 datasets. None of these findings prove CD19 or CD22 surface restoration, CAR-T recognition, or therapeutic efficacy.

## Source File Checksums (Processed Files Only; Zero Multi-GB Raw Downloads)

| Key | Bytes | SHA-256 (first 16 hex) |
|---|---:|---|
| `GSE214319_cell_lines_xlsx` | `6269427` | `361beb279b07130d` |
| `GSE272398_rsem_counts` | `461285` | `b346abcd10786d73` |
| `GSE272398_deseq2_1164` | `1317122` | `b734d32e235982c6` |
| `GSE272398_deseq2_833` | `1269909` | `eb6c3d67e2a71e3b` |
| `GSE78234_series_matrix` | `9795254` | `0ba8550f1394f1a8` |
| `GPL570_annot` | `8471521` | `d7cd44352127b1e3` |

## Guardrails Preserved

- `src/cellgemma/decoder_registry.py`, `src/cellgemma/inference_engine.py`, and eligibility gates were **not modified**.
- No `ExpressionDecoder` was trained; `0 / 13` upstream CellGemma decoders are B-ALL-compatible.
- No GPU inference was executed.
