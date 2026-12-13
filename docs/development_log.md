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

### Next Planned Steps (Phase 2)
- Build `src/preprocessing/` (antigen-low vs. antigen-high population builder, protein-coding subsetting, library-size normalization, `log1p`, top-1,000 gene formatting).
- Implement DepMap copy-number and somatic mutation genetic irreversibility check in `src/pillars/pillar1_context/`.
- Implement mean-shift and average-effect non-CellGemma baselines in `src/baseline/`.
