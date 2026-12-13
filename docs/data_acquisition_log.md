# Data Acquisition Log — CellGemma Antigen Control Map (Phase 2)

## Execution Environment and Provenance Rules

- **Execution Timestamp (UTC):** 2026-12-13T11:02:42Z (plus automated Ensembl/Entrez gene reference `Homo_sapiens.gene_info.gz` cached at `data/raw/reference/` during Phase 2 preprocessing)
- **Command:** `python -m src.data.data_downloader --max-size-mb 550`
- **Python Version:** 3.12.10 (CPU-only, zero-budget open-source pipeline)
- **File Integrity:** Verified via byte counts, HTML verification-gate rejection, HTTP Range resume on `ndownloader.figshare.com`, PRIDE SHA-1 verification (`PXD016800`), and SHA-256 / MD5 checksums stored in `data/raw/download_manifest.json`.
- **Raw Data Policy:** All downloaded files under `data/raw/` are preserved unmodified and excluded from Git via `.gitignore`.

## Downloaded Datasets Summary

| Dataset / Resource | Repository | Files Acquired | Total Size (approx.) | Checksum / Integrity Verification |
| --- | --- | --- | ---: | --- |
| `GSE153697` | NCBI GEO | `GSE153697_filtered_raw_expression_matrix.tsv.gz`, `GSE153697_filtered_metadata_matrix.tsv.gz` + GEO SOFT/GSM metadata | 6.78 MB | SHA-256 recorded in manifest |
| `GSE255306` | NCBI GEO | `GSE255306_RAW.tar` (contains parental & anti-CD19-resistant REH `.counts.gz`) + GEO SOFT | 0.47 MB | SHA-256 verified |
| `GSE309375` | NCBI GEO | 7 standalone 10x `.h5` files (`APH7`–`APH10`, `BM4`, `BM9`, `BM11`), 4 samplesheets, 4 barcode assignment CSVs, `singlecellRNA_samplesmeta.xlsx` + SOFT | ~133.6 MB | SHA-256 verified |
| `GSE153670` | NCBI GEO | `GSE153670_Tisagenlecleucel_patient_RNAseq_Count_matrix.xlsx` + SOFT | 2.94 MB | SHA-256 verified |
| `GSE191007` | NCBI GEO | `GSE191007_Bulk_RNAseq_raw_counts_matrix.csv.gz` + SOFT | 1.77 MB | SHA-256 verified |
| `GSE190841` (subseries of `GSE190844`) | NCBI GEO | `GSE190841_pau_results.tsv.gz` (QAPA MACE-seq 3'-UTR APA + TPM) + SOFT | 1.86 MB | SHA-256 verified |
| `GSE130819` | NCBI GEO | `GSE130819_short_term_mageck.count.csv.gz`, `GSE130819_long_term_mageck.count.csv.gz` + SOFT | 2.25 MB | SHA-256 verified |
| `GSE283984` | NCBI GEO | `GSE283984_Combined_IGD-Low-Abseq_DBEC_MolsPerCell.csv.gz`, `GSE283984_IGD-Low-Abseq_Sample_Tag_Calls.csv.gz` + SOFT | 39.99 MB | SHA-256 verified (panel verified: CD21/CD24/CD27/CD38 AbSeq only) |
| `GSE133344` | NCBI GEO | Filtered barcodes, cell identities, and genes TSV/CSV + SOFT | 2.53 MB | SHA-256 verified (1.05 GB matrix skipped by policy) |
| `DEPMAP_24Q4_PUBLIC` | Figshare (`10.25452/figshare.plus.27993248.v1`) | `Model.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `CRISPRGeneEffect.csv`, `OmicsSomaticMutationsMatrixDamaging.csv`, `OmicsSomaticMutationsMatrixHotspot.csv` | ~1,037.4 MB | HTTP Range resume + exact remote byte size + SHA-256 |
| `CCLE_PROTEOMICS_2020` | Gygi Lab HMS (`protein_quant_current_normalized.csv.gz`) | Total whole-cell lysate TMT-MS3 matrix | 29.48 MB | SHA-256 verified |
| `PXD016800` | PRIDE | `proteinGroups-surfaceome.txt`, `evidence-RS411-CD72i.txt` | 35.35 MB | PRIDE API SHA-1 verified (`sha1_ok=True`) |
| `HPA_ANTIGEN_PANEL` | Human Protein Atlas | 11 gene JSONs (`ENSG*.json`) + `rna_tissue_consensus.tsv.zip`, `rna_immune_cell.tsv.zip`, `normal_ihc_data.tsv.zip` | ~13.1 MB | SHA-256 verified (gzip Content-Encoding handled) |
| `TAHOE_100M` | Hugging Face (`tahoebio/Tahoe-100M`) | `cell_line_metadata.parquet`, `drug_metadata.parquet`, `sample_metadata.parquet` | 0.12 MB | SHA-256 verified |
| `NCBI_GENE_INFO` | NCBI Gene FTP | `Homo_sapiens.gene_info.gz` | 4.95 MB | SHA-256 verified |

## Intentionally Skipped or Unavailable Files

1. **`DEPMAP_24Q4_PUBLIC/OmicsCNGene.csv` (`1,330.0 MB`):** Exceeds `--max-size-mb 550.0` safety cap; copy-number irreversibility uses somatic mutation matrices in Phase 2 unless size cap is raised explicitly.
2. **`GSE139944` (`GSE139944_RAW.tar`, `~9.44 GB`):** No processed expression matrix uploaded alongside raw sequencing tarball; SOFT metadata preserved, multi-GB raw FASTQ/TAR excluded.
3. **`GSE133344` (`filtered_matrix.mtx.gz` ~1.05 GB, `RAW.tar` ~10.1 GB, `raw_matrix.mtx.gz`):** Multi-GB raw/filtered MTX archives excluded under `--max-size-mb 550.0`; cell-identity metadata preserved.
4. **`GSE309375/GSE309375_RAW.tar` (~190 MB) & redundant tarballs (`GSE153697_RAW.tar`, `GSE190841_RAW.tar`):** Skipped via selective processed-file allowlist; the 7 standalone 10x `.h5` pools (`APH7`–`APH10`, `BM4`, `BM9`, `BM11`) were acquired directly.
5. **`FIGSHARE_29498366` (Nadig 2025 Perturb-seq):** Deferred (`include_large_perturb=False`) because it assays non-B-ALL cell lines (K562, Jurkat, HepG2, RPE1); see `docs/cellgemma_compatibility.md` for out-of-context scope constraints.
6. **`TAHOE_100M` expression shards (85+ GB):** Deferred because `cell_line_metadata.parquet` confirms 0 B-ALL cell lines.
7. **`PXD016800` instrument `.raw` spectra:** Skipped intentionally; processed MaxQuant search tables (`proteinGroups-surfaceome.txt`, `evidence-RS411-CD72i.txt`) contain complete peptide/LFQ quantifications.
