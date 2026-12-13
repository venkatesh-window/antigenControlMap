# Development Log — CellGemma Antigen Control Map

## 2026-12-13 — Phase 0 (Project Setup) & Phase 1 (Dataset Discovery and Verification)

### Completed in Phase 0
- Initialized repository directory structure across `config/`, `data/`, `src/`, `dashboard/`, `tests/`, `docs/`, and `reports/`.
- Added `.gitignore` excluding `.env`, `.venv/`, `__pycache__/`, `.pytest_cache/`, `data/raw/`, `data/processed/`, and model weight/dataset archive extensions.
- Configured `config/project_config.yaml` and `config/settings.py` for zero-budget operation and polite NCBI E-utilities rate limits.
- Built multipage Streamlit dashboard (`app.py`, `dashboard/home.py`, and four modular pages under `dashboard/pages/`) presenting the six planned pillars, phase tracker, registry explorer, live read-only public API lookup, CellGemma audit, and scientific limitations without any fabricated predictions.

### Completed in Phase 1
- Implemented `src/data/metadata_validator.py` with Pydantic v2 schema checks for all 19 verification criteria, per-pillar suitability levels, measurement distinction enforcement, and synthetic-fixture isolation.
- Implemented `src/data/dataset_registry.py` for deduplicated upserts, CSV/JSON exports, and automated Markdown summary generation.
- Implemented `src/data/dataset_discovery.py` with official public API clients for NCBI GEO (E-utilities + GEO SOFT / `GEOparse`), Human Protein Atlas JSON API, Proteomic Data Commons GraphQL, CZ CELLxGENE Discover REST API, and DepMap file catalog checks with retry/rate-limit handling.
- Audited `google/cellgemma-e4b` on Hugging Face (license, parameters, 13 `ExpressionDecoder`s, gene coverage, input/output formats, hardware requirements, and absence of a B-ALL-specific decoder) in `docs/cellgemma_compatibility.md`.
- Populated verified real public datasets in `data/registry/` and validated with automated `pytest` tests.

### Completed in Phase 2 (Data Acquisition and Preprocessing)
- Implemented `src/data/download_manager.py`, `geo_downloader.py`, `depmap_downloader.py`, `proteomics_downloader.py`, and `data_downloader.py` with HTTP Range resume, HTML gate detection, SHA-256/MD5/SHA-1 validation, file-size bounds, and immutable raw caching under `data/raw/`.
- Acquired verified public datasets across GEO (`GSE153697`, `GSE255306`, `GSE309375`, `GSE153670`, `GSE191007`, `GSE190841`, `GSE130819`, `GSE283984`, `GSE133344`), Figshare DepMap 24Q4 (`10.25452/figshare.plus.27993248.v1`), CCLE 2020 TMT-MS3 proteomics, PRIDE `PXD016800` B-ALL surfaceome, Human Protein Atlas reference tables, and Tahoe-100M metadata.
- Implemented assay-specific preprocessing under `src/preprocessing/` (`expression_loader.py`, `metadata_processor.py`, `gene_identifier_mapper.py`, `expression_normalizer.py`, `quality_control.py`, `bulk_expression_processor.py`, `single_cell_processor.py`, `perturbation_processor.py`, `protein_processor.py`, `antigen_state_builder.py`, `preprocessing_pipeline.py`).
- Caught and resolved real-world bioinformatics pitfalls during Phase 2 inspection: removed the colliding `IMP3 -> SPPL3` alias in `CANONICAL_GENE_ALIASES` (protecting `SPPL3` from ribosome factor `IMP3`), added Ensembl (`ENSG...`) mapping via NCBI `Homo_sapiens.gene_info.gz` for `GSE255306`, added FASTA `GN=` extraction for `PXD016800`, and switched `GSE283984` to chunked CSR sparse loading. All 13 Phase 2 modules completed with `qc_passed=True`.

### Completed in Phase 3 (Baseline Biological Analysis)
- Implemented `src/baseline/` (`statistical_utils.py`, `expression_analysis.py`, `differential_expression.py`, `correlation_analysis.py`, `pathway_analysis.py`, `perturbation_analysis.py`, `antigen_comparison.py`, `cross_dataset_validation.py`).
- Quantified unit-stratified `CD19` RNA distributions, replicate-aware Welch t-test / Hedges' g / BH-FDR contrasts (explicitly omitting p-values for n=1 vs 1 `GSE255306`), vectorized genome-wide Spearman CD19 correlations, DepMap vs. CCLE RNA-to-total-protein concordance, Reactome/GO enrichment via GSEApy, multi-antigen co-expression/detection (`CD19`, `CD22`, `MS4A1`, `CD79A`, `CD72`, `CD276`), perturbation effects (`GSE191007`, `GSE190841`, `GSE130819`, DepMap Chronos), and explicit 6-category evidence classification without composite score heuristics.
- Extended the Streamlit dashboard with 5 Phase 2–3 pages, documented methodologies (`docs/preprocessing_methodology.md`, `docs/data_acquisition_log.md`, `docs/baseline_analysis_methodology.md`), and verified isolated tests under `tests/`.

### Next Planned Steps (Phase 4+)
- Integrate CellGemma inference (`src/cellgemma/`), virtual CRISPR screening and regulator-to-drug mapping (`src/pillars/`), RNA-to-surface-protein filtering, and healthy-tissue selectivity benchmarking without training leakage.
