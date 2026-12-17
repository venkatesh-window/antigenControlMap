# Architecture Overview — CellGemma Antigen Control Map

## 1. Purpose and Scope

**CellGemma Antigen Control Map** is an open-source, zero-budget computational oncology framework designed to investigate CAR-T target-antigen loss (starting with **CD19** in B-cell malignancies such as B-ALL), prioritize molecular regulators and candidate antigen-restoring compounds, and evaluate supporting RNA, protein, genetic, and healthy-tissue selectivity evidence.

This architecture document details **currently implemented modules (Phases 0–6)** and distinguishes executed CPU-feasible computations from cloud GPU CellGemma inference (`google/cellgemma-e4b`).

## 2. Repository Structure

```text
antigenControlMap/
├── app.py                        # Streamlit multipage dashboard entry point (Phases 0-5)
├── requirements.txt              # Zero-budget CPU-only dependencies
├── requirements-cloud.txt        # Optional Colab/Kaggle GPU ML dependencies
├── notebooks/                    # Phase 4-6 Google Colab Free & Kaggle Notebooks Free workflows
├── README.md
├── LICENSE                       # MIT License
├── .gitignore                    # Excludes .env, .venv/, data/raw/, data/processed/, multi-MB CSVs
├── .env.example                  # Sample environment variables (no secrets)
├── config/
│   ├── project_config.yaml       # Six pillars, phases, antigen scope, suitability schema
│   ├── phase5_config.yaml        # Phase 5 targets, GEO/DepMap CN/HPA scope, hardware gates
│   ├── phase6_config.yaml        # Phase 6 pinned CellGemma SHA, Gemma4 gate, B-ALL/AbSeq & 7-tier drug audit
│   └── settings.py               # Environment-aware paths and polite NCBI settings
├── data/
│   ├── raw/                      # Git-ignored local download target
│   ├── processed/                # Git-ignored normalized intermediates (Phase 2)
│   ├── registry/                 # Git-tracked verified metadata catalog (CSV, JSON, MD)
│   └── README.md
├── src/
│   ├── data/
│   │   ├── metadata_validator.py # Pydantic v2 schema + scientific verification invariants
│   │   ├── dataset_registry.py   # Idempotent upsert, deduplication, CSV/JSON/MD export
│   │   ├── dataset_discovery.py  # Public API clients (GEO, HPA, PDC, DepMap, CELLxGENE)
│   │   └── *downloader*.py       # Resumable Phase 2 dataset downloaders & manifest manager
│   ├── preprocessing/            # Implemented (Phase 2): assay-specific loaders, normalizers, QC
│   ├── baseline/                 # Implemented (Phase 3): DE, correlations, GSEApy, perturbations
│   ├── cellgemma/                # Implemented (Phase 4-6): Gemma4 version gate, pinned SHA loader, log1p engine, decoders
│   ├── cloud/                    # Implemented (Phase 4-8): Colab/Kaggle adapters, multi-GPU/PLE Gemma4 audit, checkpoints
│   ├── genetics/                 # Implemented (Phase 5): DepMap 24Q4 OmicsAbsoluteCNGene copy-number & alteration analyzer
│   ├── safety/                   # Implemented (Phase 5): 20-gene Human Protein Atlas tissue, immune-cell & IHC expansion
│   ├── validation/               # Implemented (Phase 5-8): B-ALL GEO expansion, AbSeq, pseudobulk & conventional benchmark
│   ├── drug_discovery/           # Implemented (Phase 4-7): free APIs, Phase 5 refinement & Phase 6-7 strict 7-tier audit
│   ├── pillars/                  # Implemented (Phase 4-8): Pillars 1-6, phase4/5/6/7 & phase8_execution orchestrators
│   └── visualization/
│       ├── registry_views.py     # Phase 1 metadata & pillar matrix tables
│       ├── phase2_phase3_views.py# Phase 2 & Phase 3 Streamlit artifact loaders
│       ├── phase4_views.py       # Read-only Phase 4 CSV/JSON/PNG artifact loaders (never downloads weights)
│       ├── phase5_views.py       # Read-only Phase 5 CSV/JSON/PNG artifact loaders (never downloads weights)
│       ├── phase6_views.py       # Read-only Phase 6 CSV/JSON/PNG/manuscript artifact loaders
│       ├── phase7_views.py       # Read-only Phase 7 pseudobulk, pilot-gate & status-badge artifact loaders
│       ├── phase8_views.py       # Read-only Phase 8 CD19 visibility, conventional benchmark & status loaders
│       ├── phase9_views.py       # Read-only Phase 9 pilot-gate, NaN-honest prediction & 7-status loaders
│       ├── phase10_views.py      # Read-only Phase 10 preflight & Outcome A/B/C feasibility loaders
│       └── phase12_views.py      # Read-only Phase 12 recovery preflight & Outcome A-E validation loaders
├── dashboard/
│   ├── home.py                   # Overview, research objective, phase tracker, 6 pillars
│   └── pages/                    # Phases 0-12 multipage views (Discovery through Phase 12 Recovery)
├── tests/                        # Automated unit & UI test suite across Phases 0-12
├── docs/                         # Architecture, methodologies, Phase 6-12 research reports/refs, dev log
└── reports/                      # Phase 2 through Phase 12 evaluation outputs and figures
```

## 3. Implemented Data Pipeline (Phase 0 & Phase 1)

```text
Public Repositories                Discovery Clients             Validation Gate               Verified Artifacts
───────────────────                ─────────────────             ───────────────               ──────────────────
NCBI GEO (E-utils + SOFT)  ───┐
Human Protein Atlas (JSON) ───┼──▶ src/data/dataset_discovery ──▶ metadata_validator.py  ──▶ data/registry/
CZ CELLxGENE (REST API)    ───┤    (retries, rate-limits,         (19 criteria, URL checks,      dataset_registry.json
PDC / CPTAC (GraphQL)      ───┤     accession format checks)       HIGH requires VERIFIED +       dataset_registry.csv
DepMap / Tahoe / TISCH2    ───┘                                    inspected fields, surface      dataset_summary.md
(Catalog & Primary Studies)                                        protein guard, no synthetic)
```

### Key Architectural Invariants

1. **No Unverified HIGH Suitability**: `DatasetRecord` enforces that `overall_suitability="HIGH"` cannot be assigned unless `verification_status="VERIFIED"` and `inspected_metadata_fields` is non-empty (blocking title/snippet-only classification).
2. **Non-Interchangeable Measurement Separation**: `MeasurementCategory` strictly separates single-cell RNA, bulk RNA, total protein, surface protein (flow/CITE-seq ADT), genetic alterations (copy-number loss/mutations), drug-induced expression changes, and CRISPR perturbations.
3. **Synthetic Isolation**: Unit test fixtures carry `is_synthetic_test_fixture=True` and are rejected by `DatasetRegistry(allow_synthetic=False)`.
4. **Idempotent Re-Discovery**: `DatasetRegistry.upsert_many()` deduplicates by case-insensitive canonical accession.

## 4. Six-Pillar Pipeline (Phases 2–5)

| Pillar | Module | Role (Phases 4–5 Executed) | Primary Verified Evidence Modalities |
| --- | --- | --- | --- |
| 1 | `src/pillars/pillar1_mechanism.py` + `src/genetics/depmap_cn_analyzer.py` | Antigen-loss layer stratification, copy-number vs downregulation check & genetic irreversibility | Single-cell/bulk B-ALL RNA, DepMap 24Q4 mutations & `OmicsAbsoluteCNGene` |
| 2 | `src/pillars/pillar2_regulator.py` + `src/validation/b_all_validation.py` | Perturbation synthesis, 7-regulator evidence & out-of-context CellGemma adapter | Perturb-seq (`GSE191007`, `GSE190844`, `GSE130819`), `GSE225754`, Tahoe-100M/LINCS/CellGemma |
| 3 | `src/pillars/pillar3_protein_validation.py` | Strict Level A (RNA) vs Level B (total protein) vs Level C (surface protein) separation | CITE-seq ADT (`GSE153697`, `GSE283984`), CCLE total proteomics, `PXD016800` surfaceome |
| 4 | `src/pillars/pillar4_safety_selectivity.py` + `src/safety/hpa_expansion.py` | 20-gene HPA healthy-tissue, immune-cell & IHC selectivity + Chronos essentiality penalties | Human Protein Atlas RNA/immune/IHC (20 genes), DepMap Chronos |
| 5 | `src/pillars/pillar5_secondary_escape.py` | Secondary escape profiling for `CD22`, `MS4A1` (`CD20`), `CD79A`, `CD72`, `CD276` | Multi-antigen B-ALL cohorts (`GSE255306`, `GSE309375`, `GSE153670`, `GSE78234`, `GSE34880`, `GSE304223`) |
| 6 | `src/pillars/pillar6_validation/` + `src/validation/b_all_validation.py` | Independent cohort replication, leakage prevention & scoring sensitivity analysis | Independent B-ALL GEO cohorts, DepMap/CCLE, HPA, published clinical/experimental benchmarks |
| Consolidated (Phases 0–13) | `src/pillars/phase13_integration.py` + `src/visualization/phase13_plots.py` + `dashboard/pages/phase13_research_overview_page.py` | Source-verified Master Evidence Ledger, Six-Pillar reassessment (`<=0.70` cap), 82-drug review, publication figures & reproducibility specification | Verified outputs across `reports/phase2..12/` + `data/registry/` |
