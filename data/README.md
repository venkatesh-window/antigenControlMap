# Data Directory Overview

This directory manages datasets and dataset metadata for the CellGemma Antigen Control Map project under strict zero-budget, reproducible, and Git-safe rules.

## Subdirectories

- `raw/` (Git-ignored): Local storage for downloaded raw datasets (expression matrices, GEO SOFT/tarballs, DepMap CSVs, HPA tables). Large biological files must never be committed to Git.
- `processed/` (Git-ignored): Local storage for preprocessed AnnData/CSVs and normalized pseudobulk profiles created in Phase 2+.
- `registry/` (Tracked in Git): Verified metadata catalog of discovered public datasets:
  - `dataset_registry.csv`: Tabular registry exported from verified records.
  - `dataset_registry.json`: Structured JSON registry (canonical source for programmatic validation).
  - `dataset_summary.md`: Auto-generated summary statistics and pillar-level breakdown.

## Policy

1. No fabricated accessions, synthetic records, or unverified dataset claims may be stored in `registry/`.
2. Large datasets are downloaded on demand via documented download instructions or scripts into `raw/` and kept outside Git version control.
3. Measurement types (RNA vs. total protein vs. surface protein vs. genetic alteration vs. drug perturbation vs. CRISPR perturbation) are explicitly separated and never treated as interchangeable.
