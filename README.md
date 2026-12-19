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
| 1 | Cancer Context and Antigen-Loss Mechanism Classification | `src/pillars/pillar1_mechanism.py` + `src/genetics/depmap_cn_analyzer.py` | Phase 5 Updated (7 Layers + DepMap 24Q4 Absolute CN) |
| 2 | Multi-Mechanism Regulator Discovery | `src/pillars/pillar2_regulator.py` + `src/validation/b_all_validation.py` | Phase 5 Scored (7 Priority Regulators + Context Split) |
| 3 | RNA-to-Protein Evidence Validation | `src/pillars/pillar3_protein_validation.py` | Phase 5 Audited (Level A/B/C Separated) |
| 4 | Drug Safety and Selectivity Risk Assessment | `src/pillars/pillar4_safety_selectivity.py` + `src/safety/hpa_expansion.py` | Phase 5 Expanded (20-Gene HPA Tissue/Immune/IHC + Chronos) |
| 5 | Secondary Antigen Escape Analysis | `src/pillars/pillar5_secondary_escape.py` | Phase 5 Profiled (CD22/MS4A1/CD79A/CD72/CD276) |
| 6 | Multi-Context Validation and Reproducibility | `src/pillars/pillar6_validation/` + `src/validation/b_all_validation.py` | Phase 5 Expanded (Independent B-ALL GEO Validation + Anti-Leakage) |

## 5. Technology Stack

- **Language:** Python 3.12+
- **Phase 0–3 Stack (CPU-only, INR 0):** `streamlit`, `pandas`, `numpy`, `scipy`, `statsmodels`, `scanpy`, `anndata`, `gseapy`, `matplotlib`, `seaborn`, `pyarrow`, `openpyxl`, `requests`, `PyYAML`, `pydantic`, `python-dotenv`, `GEOparse`, `lxml`, `pytest`
- **Phase 4 Cloud ML Stack (`requirements-cloud.txt`, Google Colab Free / Kaggle Free):** PyTorch, Hugging Face `transformers`, `safetensors`, `accelerate`, `bitsandbytes`, `huggingface_hub`, `psutil`, `nbformat` (never downloaded automatically on CPU-only local hosts)
- **Configuration & Testing:** YAML (`config/project_config.yaml`), environment templates (`.env.example`), automated validation (`pytest`)

## 6. Project Architecture

```text
antigenControlMap/
├── app.py                        # Streamlit multipage dashboard entry point (Phases 0-6)
├── requirements.txt              # Zero-budget CPU-only dependencies
├── requirements-cloud.txt        # Optional Colab/Kaggle GPU dependencies (transformers>=5.18.0 for gemma4_text)
├── notebooks/
│   ├── phase4_colab.ipynb        # Phase 4 free cloud execution notebook (Google Colab Free + Drive sync)
│   ├── phase4_kaggle.ipynb       # Phase 4 backup cloud execution notebook (Kaggle Notebooks Free)
│   ├── phase5_colab.ipynb        # Phase 5 primary free cloud GPU notebook (CellGemma + B-ALL validation)
│   ├── phase5_kaggle.ipynb       # Phase 5 backup cloud notebook (Kaggle Notebooks Free)
│   ├── phase6_colab.ipynb        # Phase 6 Gemma4-verified Colab notebook (pinned HF SHA + prediction validation)
│   └── phase6_kaggle.ipynb       # Phase 6 Kaggle Notebooks Free equivalent
├── pyproject.toml                # Pytest configuration
├── LICENSE                       # MIT License
├── .gitignore                    # Excludes .env, .venv/, data/raw/, data/processed/, multi-MB dumps
├── .env.example                  # Sample environment variables
├── config/
│   ├── project_config.yaml       # Project scope, 6 pillars, phases, suitability rules
│   ├── phase5_config.yaml        # Phase 5 targets, GEO/DepMap CN/HPA scope, hardware gates
│   ├── phase6_config.yaml        # Phase 6 pinned CellGemma revision, new GEO/AbSeq cohorts, 7-tier drug audit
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
│   ├── cloud/                    # Phase 4-6 runtime hardware audit, Gemma4 version check, Colab/Kaggle, SHA-256 checkpoints
│   ├── cellgemma/                # Resource-gated google/cellgemma-e4b compatibility, loader (pinned SHA), log1p engine, decoders
│   ├── genetics/                 # Phase 5 DepMap 24Q4 OmicsAbsoluteCNGene copy-number & alteration analyzer
│   ├── safety/                   # Phase 5 20-gene Human Protein Atlas tissue, immune-cell & IHC safety audit
│   ├── validation/               # Phase 5-6 B-ALL GEO expansion, GSE302493 AbSeq surfaceome, trade-offs & wet-lab protocol
│   ├── pillars/                  # Six-pillar scoring modules + phase4_pipeline, phase5_pipeline & phase6_consolidation
│   ├── drug_discovery/           # Free DGIdb/PubChem/ChEMBL registry, Phase 5 refinement & Phase 6 strict 7-tier audit
│   └── visualization/            # Phase 1-6 table formatting & read-only Streamlit artifact loaders
├── dashboard/
│   ├── home.py                   # Overview, research objective, phase tracker, 6 pillars
│   └── pages/                    # Phases 0-6 multipage views (Discovery through Phase 6 Manuscript & Translation)
├── tests/                        # Isolated synthetic unit & UI tests across Phases 0-6
├── docs/                         # Architecture, methodologies, Phase 6 research manuscript/methods/refs, dev log
└── reports/                      # Phase 2, Phase 3, Phase 4, Phase 5 & Phase 6 evaluation outputs and figures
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

The application opens at `http://localhost:8501` organized cleanly into four sidebar sections:
- **Baseline Research (Phases 0-3):** Overview, Dataset Registry, Pillar Coverage Matrix, Processed Datasets (Phase 2), CD19 Expression & DE (Phase 3), Regulators & Pathways (Phase 3), Multi-Antigen & Perturbations, Cross-Dataset Validation, CellGemma Compatibility (Phase 1).
- **Phase 4: Cloud, CellGemma & Six Pillars:** Cloud Execution & Runtime Status, CellGemma Compatibility, CellGemma Perturbation Results, Antigen-Loss Mechanism Analysis (Pillar 1), Regulator Discovery (Pillar 2), RNA-to-Protein Validation (Pillar 3), Safety and Selectivity (Pillar 4), Secondary Antigen Escape (Pillar 5), Independent Validation (Pillar 6), Drug Candidate Discovery, Integrated Candidate Ranking (with Sensitivity Analysis), Scientific Limitations.
- **Phase 5: Cloud GPU, Validation & Refinement:** Phase 5 Overview, Live Cloud Runtime Status, CellGemma Inference Results, Decoder Compatibility, B-ALL Validation, Expanded HPA Safety Evidence, Copy-Number & Genetic Alterations, Refined Drug Candidates, Phase 5 Six-Pillar Comparison, Wet-Lab Validation Readiness, Phase 5 Reproducibility & Limitations.
- **Phase 6: Translation & Independent Validation:** Phase 6 Research Overview, Cloud Inference Execution, CellGemma Prediction Validation, Antigen Restoration Evidence, Secondary Antigen Trade-offs, Drug Evidence Audit, Independent Dataset Comparison, Updated Six-Pillar Ranking, Research Manuscript Status, Phase 6 Reproducibility.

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

### Run Phase 4–12 CPU Pipelines & Cloud Recovery Workflow

```bash
python -m src.pillars.phase4_pipeline
python -m src.pillars.phase5_pipeline
python -m src.pillars.phase6_consolidation
python -m src.pillars.phase7_execution --no-execute-model
python -m src.pillars.phase8_execution --no-execute-model
python -m src.pillars.phase9_execution --no-execute-model
python -m src.pillars.phase10_execution --no-execute-model
python -m src.pillars.phase12_execution --no-execute-model
python -m src.pillars.phase13_integration
python -m src.data.phase14_downloader
python -m src.data.phase14_dataset_registry
python -m src.preprocessing.phase14_multimodal
python -m src.cellgemma.phase14_inference_audit
python -m src.pillars.phase14_scoring_and_validation
```

To verify free cloud hardware cleanly **without downloading 15.46 GB weights**, run [notebooks/phase12_preflight.ipynb](notebooks/phase12_preflight.ipynb) on Google Colab Free (`T4 GPU`) or Kaggle Free (`GPU T4 x2`). If preflight passes (`free_vram_gb`, tiny NF4 kernel test, and `9.071 GiB` 4-bit static headroom), run [notebooks/phase12_cloud_execution.ipynb](notebooks/phase12_cloud_execution.ipynb) and ingest results locally with `python -m src.pillars.phase12_execution --ingest-bundle <phase12_reports_bundle.zip>` (earlier Phase 7–10 notebooks remain archived under `notebooks/`).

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
- **Phase 4 (Cloud-Based CellGemma Integration, Six-Pillar Evidence Synthesis & Drug Discovery):** Implemented across `src/cloud/`, `src/cellgemma/`, `src/pillars/`, `src/drug_discovery/`, and `notebooks/phase4_{colab,kaggle}.ipynb` (`reports/phase4/`, [docs/phase4_methodology.md](docs/phase4_methodology.md)). Pillars 1–6 and Free-API Drug Discovery ran completely on CPU; CellGemma (`google/cellgemma-e4b`) GPU inference was deferred locally (`cellgemma_inference_executed = false`, no weights downloaded locally).
- **Phase 5 (Cloud GPU Readiness, B-ALL Validation, DepMap Copy-Number & Candidate Refinement):** Implemented across `src/genetics/`, `src/safety/`, `src/validation/`, Phase 5 `cellgemma`/`cloud`/`drug_discovery`/`pillars` modules, `notebooks/phase5_{colab,kaggle}.ipynb`, 11 Streamlit Phase 5 pages, [docs/phase5_methodology.md](docs/phase5_methodology.md), [docs/phase5_execution_guide.md](docs/phase5_execution_guide.md), and [docs/phase5_validation_protocol.md](docs/phase5_validation_protocol.md). CPU components (DepMap `OmicsAbsoluteCNGene` CN analysis, 20-gene HPA expansion, independent B-ALL GEO validation, drug candidate refinement, 6-pillar comparison, wet-lab protocol) execute locally; cloud GPU `google/cellgemma-e4b` inference remains hardware-gated for free Colab/Kaggle runtimes.
- **Phase 6 (Execution Readiness, Expanded B-ALL/AbSeq Validation, 7-Tier Drug Audit & Manuscript Package):** Implemented across `src/validation/phase6_prediction_validation.py`, `src/drug_discovery/phase6_evidence_audit.py`, `src/pillars/phase6_consolidation.py`, `notebooks/phase6_{colab,kaggle}.ipynb`, 10 Streamlit Phase 6 pages, [docs/phase6_research_manuscript.md](docs/phase6_research_manuscript.md), [docs/phase6_supplementary_methods.md](docs/phase6_supplementary_methods.md), and [docs/phase6_references.md](docs/phase6_references.md). Expanded validation covered `GSE212591`, `GSE176418`, `GSE302493` (paired BD AbSeq `CD19:SJ25C1`/`CD22`/`CD81` across 42,999 BCP-ALL cells), `GSE221273`, and rejected corrupted `GSE169152`; CellGemma inference (`0/13`) remains deferred to free cloud GPU execution and wet-lab testing remains prospective.
- **Phase 7 (Live Cloud Execution Tooling, Pseudobulk Validation & Evidence Closure):** Implemented & Tested Locally across Gemma-4 E4B PLE memory/multi-GPU runtime checks, pre-flight `kg_sentences.json` (`19,881` genes) & Tahoe SMILES checks, mandatory 2-perturbation pilot gating, non-pseudoreplicated sample-level B-ALL validation + `GSE302493` `Mouse 60/62/63` `CD44+`/`CD44-` PDX analysis, 5 Streamlit Phase 7 pages, and [docs/phase7_research_manuscript.md](docs/phase7_research_manuscript.md).
- **Phase 8 (CD19 Target-Visibility Closure, Cloud Inference Readiness & Conventional B-ALL Benchmark):** Implemented & Tested Locally (`src/cellgemma/target_visibility.py`, `src/validation/phase8_conventional_benchmark.py`, `src/pillars/phase8_execution.py`, `notebooks/phase8_{colab,kaggle}.ipynb`, 4 Streamlit Phase 8 pages, [docs/phase8_research_report.md](docs/phase8_research_report.md)). Resolved `CD19` `top_k=1000` prompt visibility via primary Pre-CART19 B-ALL baseline selection (`GSE153670_PreCART19_BM_RAW` rank `#325` `jurkat` / `#356` `tahoe`), verified atomic `tokenizer.json` encoding & `ExpressionDecoder` residual vs fallback behavior, and executed conventional B-ALL co-expression/Chronos (`DEPMAP_24Q4_BALL_Only`), matched RNA-to-total vs surface epitope concordance, and 6-antigen secondary trade-off audits. Live cloud CellGemma inference (`0/13`) remains deferred pending manual Colab/Kaggle GPU execution.
- **Phase 9 (Live CellGemma Inference Readiness, Controlled Pilot Gate, and B-ALL Validation):** Implemented & Tested Locally (`config/phase9_config.yaml`, `src/validation/phase9_validation_and_ranking.py`, `src/pillars/phase9_execution.py`, `notebooks/phase9_{colab,kaggle}.ipynb`, 3 Streamlit Phase 9 pages, [docs/phase9_research_report.md](docs/phase9_research_report.md)). Resolved free-cloud Drive quota risk via ephemeral VM shard caching, enforced native `float16` over Turing `T4` emulated BF16 and multi-GPU `T4 x2` VRAM accounting, implemented single-load 7-criterion Pilot GO/NO-GO Gate (`CRISPR_KD_ZNF143_jurkat` & `DRUG_Panobinostat_tahoe`), enforced strict `genuine_stage1_residual_prediction` vs `mean_global_fallback_only` isolation across dual-track B-ALL validation & 3-level separated antigen evidence matrices, and preserved Phase 8 Six-Pillar baseline (`PAX5 0.6926`, `<= 0.70` cap) with zero fabricated predictions (`0/13` local; `deferred` to manual Colab/Kaggle run; wet-lab `not_executed`).
- **Phase 10 (Live Cloud Execution Verification, CellGemma Feasibility Validation & Research Decision):** Implemented & Tested Locally (`src/cellgemma/upstream_audit.py`, `src/pillars/phase10_execution.py`, `config/phase10_config.yaml`, portable cloud baseline `config/ball_primary_baseline_gse153670.json`, zero-download preflight notebook [notebooks/phase10_preflight.ipynb](notebooks/phase10_preflight.ipynb), unified execution notebook [notebooks/phase10_cloud_execution.ipynb](notebooks/phase10_cloud_execution.ipynb), Streamlit summary view, and [docs/phase10_research_report.md](docs/phase10_research_report.md)). Verified exact pinned safetensors footprint (`15,461,062,740` B total, `6.999 GiB` unquantized PLE+Embed, `9.071 GiB` 4-bit NF4 static), enforced identical-failure retry locking and strict ZIP/CSV ingestion validation, and evaluated Three-Outcome feasibility decision (`OUTCOME_C_CLOUD_HARDWARE_OR_EXECUTION_DEFERRED` locally, `0/13` executed, `NaN` preserved, zero paid services).
- **Phase 12 (CellGemma Cloud Inference Recovery, Execution & Prediction Validation):** Implemented & Tested Locally (`config/phase12_config.yaml`, `src/pillars/phase12_execution.py`, [notebooks/phase12_preflight.ipynb](notebooks/phase12_preflight.ipynb), [notebooks/phase12_cloud_execution.ipynb](notebooks/phase12_cloud_execution.ipynb), [dashboard/pages/phase12_cloud_execution_page.py](dashboard/pages/phase12_cloud_execution_page.py), and [docs/phase12_research_report.md](docs/phase12_research_report.md)). Confirmed no Phase 11 artifacts exist in Git history (`ac7dd07` baseline), added live `mem_get_info` free-VRAM telemetry + split snapshot-download vs model-load timing + per-task runtime metrics, and classified Five-Outcome decision (`OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE` locally, `0/13` cloud executed, `NaN` preserved cleanly).
- **Phase 13 (Scientific Evidence Integration, Reproducibility & Research Finalization):** Completed (`config/phase13_config.yaml`, `src/pillars/phase13_integration.py`, `src/visualization/phase13_plots.py`, `src/visualization/phase13_views.py`, [dashboard/pages/phase13_research_overview_page.py](dashboard/pages/phase13_research_overview_page.py), [docs/phase13_reproducibility.md](docs/phase13_reproducibility.md), and [docs/phase13_final_research_report.md](docs/phase13_final_research_report.md)). Integrated `285` source-verified ledger records across all 6 pillars, confirmed Phase 11 absence, mathematically reproduced the 21-regulator Six-Pillar baseline (`PAX5 0.6926`, `<= 0.70` cap), classified all `82` compound hypotheses (`0` statistically significant B-ALL CD19 RNA rescue; `0` surface-proven), preserved Phase 12 `OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE` (`0/13` GPU runs), and generated 6 publication figures under `reports/phase13/figures/`.
- **Phase 14 (CAR-T Dataset Integration, Multi-Modal Analysis, CellGemma Audit & Platform Upgrade):** Completed (`config/phase14_config.yaml`, `src/data/phase14_downloader.py`, `src/data/phase14_dataset_registry.py`, `src/preprocessing/phase14_multimodal.py`, `src/cellgemma/phase14_inference_audit.py`, `src/pillars/phase14_scoring_and_validation.py`, `src/visualization/phase14_plots.py`, `notebooks/phase14_cellgemma_pilot.ipynb`, 4 Streamlit Phase 14 pages, 5 300 DPI figures under `reports/phase14/figures/`, and 9 root reports led by [PHASE14_FINAL_REPORT.md](PHASE14_FINAL_REPORT.md)). Cataloged `27` datasets (`22 ANALYSED`, `4 BLOCKED`, `1 ACCESS_VERIFIED`; `27/27` SHA-256 checksums verified). Quantified paired primary B-ALL relapse surface `CD19` AbSeq collapse (`-2.38` to `-2.93` CLR vs `+0.03` to `-0.13` RNA log1p across `3` paired patients in `MENDELEY_X6KKJP7XYV`), `GSE153697` single-patient relapse B-cell/mRNA retention (`n=1`, `2,919` cells), `GSE225755` ATAC+RNA integration (`SPPL3` FDR `0.0187`), `GSE235760` isolated CAR-T immune T-cell context (`52,499` T cells), and `GTEx v8` safety catch (`PRDX1` `51/51` non-lymphoid tissues `>=10 TPM`, max `790.598`). CellGemma inference remains `NOT EXECUTED` (`0/12`, `BLOCKED_LOCAL_HARDWARE_AND_NO_B_ALL_DECODER`); `0` `EXPERIMENTALLY VALIDATED` claims; full suite `93 passed, 1 warning, 0 failed, 0 skipped` + Streamlit `HTTP_STATUS=200`.

### Phase 14 Reports

- [PHASE14_FINAL_REPORT.md](PHASE14_FINAL_REPORT.md) | [PHASE14_PLAN.md](PHASE14_PLAN.md) | [PHASE14_PROGRESS.md](PHASE14_PROGRESS.md)
- [DATASET_INTEGRATION_REPORT.md](DATASET_INTEGRATION_REPORT.md) | [CELLGEMMA_INFERENCE_REPORT.md](CELLGEMMA_INFERENCE_REPORT.md) | [SCIENTIFIC_VALIDATION_REPORT.md](SCIENTIFIC_VALIDATION_REPORT.md)
- [DATA_PROVENANCE.md](DATA_PROVENANCE.md) | [LIMITATIONS.md](LIMITATIONS.md) | [REPRODUCIBILITY.md](REPRODUCIBILITY.md)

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

- **Future Prospective Phase:** Collaborating wet-lab flow-cytometry (`CD19`/`CD22`), qRT-PCR, immunoblot, viability, and CAR-T co-culture execution using [docs/phase5_validation_protocol.md](docs/phase5_validation_protocol.md), plus optional B-ALL-specific CellGemma decoder calibration if suitable perturbation cohorts become available.
