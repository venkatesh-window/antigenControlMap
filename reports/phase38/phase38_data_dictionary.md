# Phase 38 — Data Dictionary (Bulk RNA-seq & Safe Upload Package)

Source: [schemas.py](file:///c:/Users/gsven/antigenControlMap/src/pipeline/phase38/schemas.py) and [deseq2_adapter.py](file:///c:/Users/gsven/antigenControlMap/src/pipeline/phase38/deseq2_adapter.py).

## 1. Bulk RNA-seq Raw Count Matrix (`bulk_rnaseq_counts.csv` / `.tsv`)
- **Shape:** Genes (rows) × Samples (columns).
- **First column:** Unique non-empty gene identifier (e.g., `gene_id` / HGNC symbol matching `CD19`, `CD22`, `MS4A1`, `CD33`, `CD276`, `CD79A`, `CD72`).
- **Remaining columns:** Unique sample IDs matching `bulk_rnaseq_metadata.csv`.
- **Values:** Non-negative finite integers (`>= 0`). Fractional/TPM/FPKM/VST/negative/NaN/Inf values are strictly rejected.

## 2. Bulk RNA-seq Sample Metadata (`bulk_rnaseq_metadata.csv` / `.tsv`)
- **Mandatory columns:** `sample_id` (unique string), `condition` (string, `>= 2` levels), `bio_rep_id` (non-empty string; `(condition, bio_rep_id)` unique to block pseudoreplication).
- **Optional columns:** `batch` (`~batch + condition` used when complete, `>= 2` levels, non-confounded, and full rank), `cell_line`, `dose_nM`, `time_h`, `notes`.

## 3. Supported Interactive Upload Filenames (`8` Allowed Exact Basenames)
1. `sample_tracking_log.csv` (Phase 37 required)
2. `rna_rtqpcr_results.csv` (Phase 37 required)
3. `surface_flow_results.csv` (Phase 37 required)
4. `cell_health_results.csv` (Phase 37 required)
5. `cart_cytotoxicity_results.csv` (Phase 37 optional)
6. `bulk_rnaseq_counts.csv` (Phase 38 bulk required)
7. `bulk_rnaseq_metadata.csv` (Phase 38 bulk required)
8. `sha256sums.txt` (optional external checksum manifest)

## 4. Key PyDESeq2 Output Artifacts
- `deseq2_results_full.csv` — `gene_id`, `baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj`, `ci95_low_wald`, `ci95_high_wald`, `mean_norm_count_ref`, `mean_norm_count_treated`, `raw_total_count`, `evidence_label`, `surface_protein_status = NOT_MEASURED_BY_RNASEQ`.
- `deseq2_normalized_counts.csv`, `deseq2_target_antigens_summary.csv`, `deseq2_sample_metadata.csv`, `pca_coordinates.csv`, `sample_distance_matrix.csv`.
- `analysis_config.json`, `software_versions.json`, `execution.log`, `input_sha256_manifest.json`, `output_sha256_manifest.json`, `phase38_deseq2_results.json`, `phase38_reproducibility_summary.md`.
- `figures/fig1_bulk_rnaseq_pca.png`, `figures/fig2_bulk_rnaseq_sample_distance_heatmap.png`, `figures/fig3_bulk_rnaseq_volcano.png`.
