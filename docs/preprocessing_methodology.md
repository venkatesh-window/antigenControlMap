# Phase 2 Preprocessing Methodology — CellGemma Antigen Control Map

## 1. Guiding Principles

1. **Zero-Cost Reproducibility:** All preprocessing executes locally on CPU using open-source Python libraries (`pandas`, `numpy`, `scipy`, `scanpy`, `anndata`, `openpyxl`, `pyarrow`).
2. **Preserve Raw Data & Missingness:** Original downloaded files under `data/raw/` are never modified. Missing values (`NaN`) and mass-spectrometry non-detections (`0` LFQ intensity in MaxQuant) are preserved as `NaN` rather than coerced to biological zeros.
3. **Assay-Specific Normalization:** Bulk RNA-seq counts, pre-normalized `log2(TPM+1)` matrices, single-cell RNA-seq (`AnnData`), CITE-seq/AbSeq surface antibodies (`|pAbO`), total-cell proteomics, and cell-surface proteomics are processed strictly according to their biological and technical measurement scales. Incompatible units are never pooled.
4. **No Single-Cell Pseudoreplication:** Single-cell datasets (`GSE153697`, `GSE309375`, `GSE283984`) are normalized per cell for exploration/QC while differential comparisons aggregate raw counts to **donor/hash/sample pseudobulks**.

## 2. Gene Identifier Standardization

Implemented in `src/preprocessing/gene_identifier_mapper.py`:
- Strips DepMap `"SYMBOL (ENTREZ)"` format (`CD19 (930)` -> `CD19`) and Ensembl version suffixes (`ENSG00000177455.13` -> `ENSG00000177455`).
- Maps curated CAR-T antigen aliases (`CD20` -> `MS4A1`, `B7-H3` -> `CD276`, `CFIM25`/`CPSF5` -> `NUDT21`, `STAF` -> `ZNF143`, `IMP3` -> `SPPL3`).
- Maps numeric NCBI Entrez IDs (`GSE255306`) using official `Homo_sapiens.gene_info.gz` (falling back to DepMap headers), logging unmapped IDs explicitly (`ENTREZ_<id>`).
- Aggregates duplicate mapped symbols deterministically (`sum` for raw counts, `mean` for normalized log matrices).

## 3. Assay-Specific Workflows

### Bulk RNA-seq (`GSE191007`, `GSE153670`, `GSE255306`)
- Raw integer gene counts preserved in `raw_counts.parquet`.
- Normalized via `log2(CPM + 1)` (`counts / library_size * 1e6`) saved in `normalized_expression.parquet`.

### Pre-Normalized Cell-Line Expression (`DEPMAP_24Q4_PUBLIC`)
- Preserves Broad DepMap `log2(TPM + 1)` values directly without applying a second library-size normalization.
- Joins `Model.csv` lineage annotations (`is_lymphoid_lineage`, `is_b_all_or_b_lymphoma`) and `CD19` hotspot/damaging somatic mutation status.

### Single-Cell RNA-seq (`GSE153697`, `GSE309375`)
- Loaded into `AnnData` preserving raw counts in `adata.layers["raw_counts"]`.
- Scanpy QC (`min_genes >= 200`, `pct_counts_mt <= 20%`, `min_cells >= 3` or `5`), followed by `normalize_total(1e4) + log1p`.
- Donor/hash/pool pseudobulk matrices aggregated by summing raw counts (`min_cells_per_group >= 10` or `20`) and normalizing via `log2(CPM + 1)`.

### CITE-seq / AbSeq Multi-Omics (`GSE283984`)
- Antibody-derived tags (`|pAbO`: `CD21`, `CD24`, `CD27`, `CD38`) are strictly separated from WTA mRNA columns prior to normalization.
- Surface ADT counts are normalized independently using Centered Log-Ratio (`CLR`) across surface antibodies; WTA RNA undergoes Scanpy QC + CP10k/`log1p` + donor tag pseudobulk.
- Explicitly documents that surface CD19 protein is NOT present in the 4-antibody AbSeq panel (`CD19+` was the pre-sort gate).

### Proteomics & Healthy-Tissue Reference (`CCLE_PROTEOMICS_2020`, `PXD016800`, `HPA_ANTIGEN_PANEL`)
- `CCLE_PROTEOMICS_2020`: TMT-MS3 normalized **total cell-lysate** protein abundances; surface localization is never inferred from this table.
- `PXD016800`: MaxQuant `proteinGroups-surfaceome.txt` filtered for Reverse/Contaminant/Site-only artifacts, zero intensities converted to `NaN`, and `log2`-transformed as genuine **cell-surface N-glycosite** evidence.
- `HPA_ANTIGEN_PANEL`: Normal-tissue consensus RNA (`nTPM`), immune-cell RNA, and IHC protein tables extracted for `CD19`, `CD22`, `MS4A1`, `CD79A`, `CD72`, `CD276`, and priority regulators.

### Genetic Perturbation Screens (`GSE130819`, `GSE190841`, `DEPMAP_24Q4_PUBLIC`)
- `GSE130819`: CPM normalization of Brunello sgRNA counts in `Nalm6` under CART19 vs. NTD/control selection (`log2FC` aggregated by gene median/mean).
- `GSE190841`: MACE-seq 3'-UTR PolyA Usage (`PAU`) extracted for `CD19` and global APA events.
- `DEPMAP_24Q4_PUBLIC`: Chronos CRISPR gene-effect fitness scores extracted for lymphoid/B-ALL vs. pan-cancer essentiality auditing.

## 4. CD19 Antigen-State Construction

Implemented in `src/preprocessing/antigen_state_builder.py`:
- Uses experimentally defined antigen/perturbation groups when available (`GSE153697` hash-sorted `CD19pos` vs `CD19neg`; `GSE255306` parental vs resistant REH; `GSE191007` `sgROSA`/`sgNUDT21`/`sgZNF143`; `GSE153670` CR vs NR) AND transparent quantile thresholds (`Q25` low / `Q75` high for `n >= 8`, median split for smaller cohorts, missing entries preserved as `missing_measurement`).
