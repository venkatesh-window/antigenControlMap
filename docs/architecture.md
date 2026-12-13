# Architecture Overview — CellGemma Antigen Control Map

## 1. Purpose and Scope

**CellGemma Antigen Control Map** is an open-source, zero-budget computational oncology framework designed to investigate CAR-T target-antigen loss (starting with **CD19** in B-cell malignancies such as B-ALL), prioritize molecular regulators and candidate antigen-restoring compounds, and evaluate supporting RNA, protein, genetic, and healthy-tissue selectivity evidence.

This architecture document details **currently implemented modules (Phases 0–4)** and distinguishes executed CPU-feasible computations from cloud GPU CellGemma inference (`google/cellgemma-e4b`).

## 2. Repository Structure

```text
antigenControlMap/
├── app.py                        # Streamlit multipage dashboard entry point (Phases 0-4)
├── requirements.txt              # Zero-budget CPU-only dependencies
├── requirements-cloud.txt        # Optional Colab/Kaggle GPU ML dependencies
├── notebooks/                    # Phase 4 Google Colab Free & Kaggle Notebooks Free workflows
├── README.md
├── LICENSE                       # MIT License
├── .gitignore                    # Excludes .env, .venv/, data/raw/, data/processed/, multi-MB CSVs
├── .env.example                  # Sample environment variables (no secrets)
├── config/
│   ├── project_config.yaml       # Six pillars, phases, antigen scope, suitability schema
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
│   ├── cellgemma/                # Implemented (Phase 4): resource-gated compatibility, loader, prompts, decoders
│   ├── cloud/                    # Implemented (Phase 4): Colab/Kaggle adapters, runtime audit, SHA-256 checkpoints
│   ├── drug_discovery/           # Implemented (Phase 4): free DGIdb/PubChem/ChEMBL/Tahoe registry & safety ranking
│   ├── pillars/                  # Implemented (Phase 4): Pillars 1-6 + integrated scoring + phase4_pipeline orchestrator
│   └── visualization/
│       ├── registry_views.py     # Phase 1 metadata & pillar matrix tables
│       ├── phase2_phase3_views.py# Phase 2 & Phase 3 Streamlit artifact loaders
│       └── phase4_views.py       # Read-only Phase 4 CSV/JSON/PNG artifact loaders (never downloads weights)
├── dashboard/
│   ├── home.py                   # Overview, research objective, phase tracker, 6 pillars
│   └── pages/                    # Discovery, Pillar Matrix, Phase 2 Explorer, Phase 3 Views, Limits
├── tests/                        # Automated config, registry, Phase 2, Phase 3 & AppTest suite
├── docs/                         # Architecture, methodologies, acquisition log, audit, dev log
└── reports/                      # Phase 2 & Phase 3 evaluation outputs and figures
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

## 4. Planned Six-Pillar Pipeline (Phases 2–5)

| Pillar | Module | Planned Role | Primary Verified Evidence Modalities |
| --- | --- | --- | --- |
| 1 | `src/pillars/pillar1_context` | Antigen-loss layer stratification & genetic irreversibility filter | Single-cell/bulk B-ALL RNA, DepMap CN/mutations |
| 2 | `src/pillars/pillar2_regulators` | Virtual CRISPR screen + regulator-to-drug mapping + two-route scoring | Perturb-seq, Tahoe-100M, SciPlex 3, LINCS, ChEMBL |
| 3 | `src/pillars/pillar3_protein` | RNA-to-protein concordance & RNA-blind mechanism flagging (e.g., SPPL3) | CITE-seq surface ADT, DepMap/CCLE total proteomics, PRIDE |
| 4 | `src/pillars/pillar4_drug_risk` | Antigen Therapeutic Index & immunosuppressive/stress gene penalties | Human Protein Atlas healthy tissue expression, CellGemma predictions |
| 5 | `src/pillars/pillar5_escape` | Secondary escape profiling for CD22, MS4A1 (CD20), CD79A, CD276 | Multi-antigen B-ALL relapse cohorts & CellGemma multi-gene outputs |
| 6 | `src/pillars/pillar6_validation` | Held-out split checks, AntigenBench blind recovery, ablations | Published ground-truth chains, independent clinical cohorts |
