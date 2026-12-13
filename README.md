# CellGemma Antigen Control Map

**Full Research Title:** *CellGemma-Powered Antigen Control Map: A Six-Pillar Computational Framework for Discovering Antigen-Restoration Mechanisms and Drug Candidates in CAR-T Resistance.*

## 1. Project Introduction

**CellGemma Antigen Control Map** is an open-source, zero-budget computational oncology research repository for investigating target-antigen loss in Chimeric Antigen Receptor T-cell (CAR-T) therapy. Instead of screening small molecules as isolated black-box scores, the framework models **what molecular regulators control a CAR-T target antigen**, **which drugs modulate those regulators**, and **whether biological evidence across RNA, protein, genomics, and healthy tissues supports safe antigen restoration**.

## 2. Research Problem

CAR-T therapy has transformed treatment outcomes in relapsed/refractory B-cell malignancies, yet tumor relapse driven by **target-antigen loss or downregulation** (most prominently **CD19**) remains a major barrier to durable remission. Antigen loss occurs across distinct biological layers:

- **Genetic loss or truncation** (e.g., *CD19* deletions or frameshift mutations — typically irreversible by drugs)
- **Alternative splicing** (e.g., exon-skipping isoforms removing the CAR-recognized epitope)
- **Transcriptional repression** (e.g., promoter/enhancer regulators such as *ZNF143*)
- **RNA stability / polyadenylation control** (e.g., *NUDT21* limiting *CD19* mRNA stability)
- **Post-translational / trafficking mechanisms** (e.g., *SPPL3* overexpression or *CUL1*/*CD81* loss reducing surface CD19 protein independently of RNA)

A predictive framework must distinguish reversible RNA-visible mechanisms from genetic or RNA-blind post-translational mechanisms, and separate mRNA changes from cell-surface protein presentation.

## 3. Research Objective

Build a modular, reproducible, open-access computational platform that integrates publicly available cancer transcriptomics, genetic perturbation screens, proteomics, and healthy-tissue references with compatible [CellGemma](https://huggingface.co/google/cellgemma-e4b) capabilities to:

1. Characterize CAR-T target-antigen loss contexts (initial focus: **CD19** in **B-cell malignancies / B-ALL**; future expansion: **CD22**, **CD20 (`MS4A1`)**, **CD79A**, and solid-tumor benchmarks such as **B7-H3 (`CD276`)**).
2. Prioritize candidate molecular regulators and small-molecule antigen-restoring hypotheses.
3. Audit RNA-to-protein concordance and healthy-tissue selectivity risks.
4. Benchmark methods transparently against non-CellGemma baselines and curated ground-truth literature without training data leakage.

## 4. Six Computational Research Pillars

| Pillar | Name | Module Path | Current Status |
| --- | --- | --- | --- |
| 1 | Cancer Context and Antigen-Loss Mechanism Classification | `src/pillars/pillar1_context/` | Baseline Data Ready (Phases 2–3) |
| 2 | Multi-Mechanism Regulator Discovery | `src/pillars/pillar2_regulators/` | Baseline Regulators Evaluated (Phase 3) |
| 3 | RNA-to-Protein Evidence Validation | `src/pillars/pillar3_protein/` | Total & Surface Proteome Indexed (Phases 2–3) |
| 4 | Drug Safety and Selectivity Risk Assessment | `src/pillars/pillar4_drug_risk/` | HPA Healthy Reference & Chronos Indexed (Phases 2–3) |
| 5 | Secondary Antigen Escape Analysis | `src/pillars/pillar5_escape/` | Multi-Antigen Baseline Profiled (Phase 3) |
| 6 | Multi-Context Validation and Reproducibility | `src/pillars/pillar6_validation/` | Cross-Cohort Consistency Evaluated (Phase 3) |

## 5. Technology Stack

- **Language:** Python 3.12+
- **Phase 0–3 Stack (CPU-only, INR 0):** `streamlit`, `pandas`, `numpy`, `scipy`, `statsmodels`, `scanpy`, `anndata`, `gseapy`, `matplotlib`, `seaborn`, `pyarrow`, `openpyxl`, `requests`, `PyYAML`, `pydantic`, `python-dotenv`, `GEOparse`, `lxml`, `pytest`
- **Planned Phase 4+ ML Stack (not active yet):** PyTorch, Hugging Face `transformers`, `safetensors`, `accelerate`, RDKit
- **Configuration & Testing:** YAML (`config/project_config.yaml`), environment templates (`.env.example`), automated validation (`pytest`)

## 6. Project Architecture

```text
antigenControlMap/
├── app.py                        # Streamlit multipage dashboard entry point (10 pages)
├── requirements.txt              # Zero-budget CPU-only Phase 0-3 dependencies
├── pyproject.toml                # Pytest configuration
├── LICENSE                       # MIT License
├── .gitignore                    # Excludes .env, .venv/, data/raw/, data/processed/, multi-MB dumps
├── .env.example                  # Sample environment variables
├── config/
│   ├── project_config.yaml       # Project scope, 6 pillars, phases, suitability rules
│   └── settings.py               # Environment-aware paths & NCBI settings
├── data/
│   ├── raw/                      # Git-ignored raw dataset download directory + manifest
│   ├── processed/                # Git-ignored normalized assay-specific matrices & antigen states
│   ├── registry/                 # Verified dataset catalog (CSV, JSON, Markdown summary)
│   └── README.md
├── src/
│   ├── data/                     # Metadata schema, registry, discovery, download managers
│   ├── preprocessing/            # Phase 2 assay-specific loaders, normalizers, QC, antigen states
│   ├── baseline/                 # Phase 3 DE, correlations, GSEApy pathways, perturbations, validation
│   ├── cellgemma/                # Planned (Phase 4+ — inference not executed yet)
│   ├── pillars/                  # Planned (Phase 4+ predictive scoring modules)
│   └── visualization/            # Phase 1-3 table formatting & Streamlit artifact loaders
├── dashboard/
│   ├── home.py                   # Overview, research objective, phase tracker, 6 pillars
│   └── pages/                    # Discovery, Pillar Matrix, Phase 2 Explorer, Phase 3 Analyses, Limits
├── tests/                        # Isolated synthetic unit, Phase 2, Phase 3 & AppTest suite
├── docs/                         # Architecture, methodologies, acquisition log, CellGemma audit, dev log
└── reports/                      # Phase 2 & Phase 3 summaries, CSVs, and figures
```

See [docs/architecture.md](docs/architecture.md) for the detailed pipeline architecture.

## 7. Installation Instructions

### Windows (PowerShell)

```powershell
git clone https://github.com/venkatesh-window/antigenControlMap.git
cd antigenControlMap
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
Copy-Item .env.example .env
```

### Linux / macOS (bash)

```bash
git clone https://github.com/venkatesh-window/antigenControlMap.git
cd antigenControlMap
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
cp .env.example .env
```

## 8. Running the Streamlit Application

Start the research dashboard locally (no GPU required):

### Windows / Linux

```bash
streamlit run app.py
```

The application opens at `http://localhost:8501` with pages for:
1. **Overview & Six Pillars**
2. **Dataset Registry & Discovery**
3. **Pillar & Measurement Matrix**
4. **Processed Datasets (Phase 2)** (QC summary, antigen availability, sample-level state explorer, download manifest provenance)
5. **CD19 Expression & DE (Phase 3)** (unit-stratified distributions, CD19-high vs. low comparisons, volcano/gene filterable DE tables)
6. **Regulators & Pathways (Phase 3)** (candidate regulators, 6-category evidence classification, Reactome/GO enrichment)
7. **Multi-Antigen & Perturbations** (CD19/CD22/MS4A1/CD79A/CD72/CD276 RNA, total & surface protein comparisons; GSE191007 KO, GSE190841 APA, GSE130819 CRISPR screen, DepMap Chronos)
8. **Cross-Dataset Validation** (pairwise cohort rank consistency, RNA-to-total-protein concordance, reproducibility manifest)
9. **CellGemma Compatibility**
10. **Sources & Scientific Limits**

## 9. Running Dataset Discovery, Preprocessing, and Baseline Pipelines

### Run Automated Tests

```bash
pytest -v
```

### Run Live Public API Discovery & Registry Verification

```bash
python -m src.data.dataset_discovery --probe
```

To regenerate/verify the canonical registry exports (`data/registry/dataset_registry.json`, `data/registry/dataset_registry.csv`, `data/registry/dataset_summary.md`) cleanly without duplicating records:

```bash
python -m src.data.dataset_discovery --sync-registry
```

### Run Phase 2 Data Acquisition & Preprocessing (Reproducible Pipeline)

```bash
python -m src.data.data_downloader --max-size-mb 550
python -m src.preprocessing.preprocessing_pipeline
```

To incrementally process only uncached datasets without re-running completed matrices:

```bash
python -m src.preprocessing.preprocessing_pipeline --skip-existing
```

### Run Phase 3 Baseline Biological Analysis

```bash
python -m src.baseline.cross_dataset_validation
```

## 10. Dataset Sources Investigated

- **NCBI GEO** (`https://www.ncbi.nlm.nih.gov/geo/`): B-ALL CAR-T resistance cohorts, *NUDT21*/*ZNF143* perturbation RNA-seq, *SPPL3* CRISPR screen metadata, CITE-seq B-cell surface protein + RNA, Perturb-seq, SciPlex 3, and LINCS L1000.
- **DepMap Portal / Public Releases** (`https://depmap.org/portal/`): Cell-line gene expression, *CD19* copy number and somatic mutations, CRISPR gene effect, PRISM drug sensitivity, and CCLE quantitative proteomics.
- **LINCS** (`https://lincsproject.org/`): Phase I (`GSE92742`) and Phase II (`GSE70138`) bulk L1000 drug-response transcriptional signatures.
- **Human Protein Atlas** (`https://www.proteinatlas.org/`): Healthy tissue RNA and IHC protein expression for `CD19`, `CD22`, `MS4A1`, `CD79A`, and `CD276`.
- **Proteomics Repositories (PRIDE, PDC/CPTAC, ProteomicsDB, CCLE Proteomics)**: Investigated to explicitly separate total cell lysate proteomics from cell-surface protein evidence.
- **Additional Open Resources:** CZ CELLxGENE Discover, Tahoe-100M (`tahoebio/Tahoe-100M`), TISCH2, and primary peer-reviewed studies via PubMed/PMC.

## 11. Data Verification Methodology

Every cataloged dataset is checked across **19 required metadata fields**, assigned an overall suitability (`HIGH`, `MEDIUM`, `LOW`, `UNSUITABLE`) plus per-pillar suitability ratings, and strictly typed across non-interchangeable biological measurements (`CD19 RNA expression`, `Total CD19 protein`, `Surface CD19 protein`, `CD19 genetic alterations`, `Drug-induced gene-expression changes`, and `CRISPR perturbation evidence`). Assigning `HIGH` suitability from a title or search-result snippet alone is programmatically rejected. See [docs/dataset_methodology.md](docs/dataset_methodology.md) and [data/registry/dataset_summary.md](data/registry/dataset_summary.md).

## 12. Current Implementation Status

- **Phase 0 (Project Initialization):** Completed.
- **Phase 1 (Dataset Discovery and Verification):** Completed (verified public registry + CellGemma compatibility audit in [docs/cellgemma_compatibility.md](docs/cellgemma_compatibility.md)).
- **Phase 2 (Data Acquisition and Preprocessing):** Completed across 13 processed dataset modules under `src/preprocessing/` (`reports/phase2/`, [docs/preprocessing_methodology.md](docs/preprocessing_methodology.md), [docs/data_acquisition_log.md](docs/data_acquisition_log.md)).
- **Phase 3 (Baseline Biological Analysis):** Completed across statistical DE, correlation, pathway enrichment, multi-antigen, perturbation, and cross-dataset validation (`reports/phase3/`, [docs/baseline_analysis_methodology.md](docs/baseline_analysis_methodology.md)).
- **Phases 4–5 (CellGemma Inference, Drug Prioritization, Predictive Validation):** Reserved for future phases; no CellGemma inference has been run.

## 13. Zero-Budget Constraints

- **Software & Dataset Budget:** INR 0.
- All tools and libraries are open-source Python packages.
- No paid APIs, cloud subscriptions, or commercial datasets are used.
- Phases 0–3 execute completely on **CPU** without GPU hardware. Raw/processed biological matrices, multi-MB genome-wide dumps, and model weights are excluded from Git tracking.

## 14. Scientific Limitations

1. **RNA is not surface protein:** Transcriptomic changes do not guarantee surface CD19 presentation; post-translational regulators such as *SPPL3*, *CUL1*, and *CD81* must be modeled explicitly as potential RNA-blind mechanisms.
2. **Genetic antigen loss is irreversible:** *CD19* deletions or truncating mutations cannot be reversed by small-molecule transcription modulators.
3. **No B-ALL-specific CellGemma decoder exists:** Verified `google/cellgemma-e4b` decoders cover K562, Jurkat, HepG2, RPE1, hESC, PBMCs, Tahoe-100M, SciPlex 3, EmeraldBay, LINCS L1000, and TISCH2; cross-context extrapolation to B-ALL requires rigorous held-out validation or decoder retraining.
4. **Assay mismatch:** Bulk L1000 (`l1000` decoder, 11,923 genes, missing `CD276` and `SPPL3`) cannot be mixed directly with single-cell decoders.
5. **Research use only:** Computational findings are hypothesis-generating only and never clinical or medical recommendations.

## 15. Future Phases

- **Phase 4:** CellGemma Stage 1 + Stage 2 inference (free cloud GPUs / quantized weights), virtual CRISPR regulator discovery, regulator-to-drug mapping (ChEMBL/PubChem), two-route agreement scoring, RNA-to-protein validation, and healthy-tissue Antigen Therapeutic Index filtering.
- **Phase 5:** Secondary antigen escape (`CD22`, `MS4A1`, `CD79A`) and blind benchmarking on curated literature chains (`AntigenBench`).
