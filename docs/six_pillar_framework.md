# Six-Pillar Evidence Framework

Each research pillar evaluates an orthogonal layer of CD19 antigen regulation and CAR-T resistance, producing independent CSV tables, Markdown reports, and bounded `[0.0, 1.0]` evidence scores without collapsing biological modalities into an opaque black-box score.

## Pillar Summaries

### Pillar 1 — Antigen-Loss Mechanism Discovery (`src/pillars/pillar1_mechanism.py`)
Stratifies CD19 escape biology across 7 regulatory layers:
`genetic_alterations`, `transcriptional_regulation`, `rna_processing_apa_splicing`, `rna_stability`, `protein_processing`, `protein_trafficking`, and `protein_degradation`.
- Audits DepMap somatic damaging mutations across lymphoid lines (`OmicsSomaticMutationsMatrixDamaging.csv`) while explicitly flagging `OmicsCNGene.csv` (1.33 GB) exclusion so copy-number deletion analysis is never falsely claimed.

### Pillar 2 — Regulator Discovery (`src/pillars/pillar2_regulator.py`)
Evaluates the 5 priority regulators (`ZNF143`, `NUDT21`, `PAX5`, `SRSF3`, `SPPL3`) plus extended Phase 3 regulators (`EBF1`, `CUL1`, `CD81`, `IKZF1`, `TCF3`, `BTK`, `SYK`, `EZH2`, `RHOA`).
- Combines direct `GSE191007` KO LFCs, `GSE130819` Nalm6 CART19 CRISPR resistance ranks, DepMap lymphoid & `GSE153670` CD19 correlations (capped so non-causal correlation cannot outweigh perturbations), optional out-of-context CellGemma support, context-conflict flags (`NUDT21` KO divergent in BCP-ALL vs HG3/TMD8 lymphoma), and DepMap Chronos viability penalties (`SRSF3`, `NUDT21`, `ZNF143`).

### Pillar 3 — RNA-to-Protein Validation (`src/pillars/pillar3_protein_validation.py`)
Strictly separates three non-interchangeable measurement levels:
- **Level A (RNA):** `GSE153670`, `GSE191007`, `GSE153697`, `GSE309375`, `GSE283984`, `GSE255306`, `DEPMAP_24Q4_PUBLIC`.
- **Level B (Total Whole-Cell Protein):** `CCLE_PROTEOMICS_2020` TMT-MS3 lysate abundances & Spearman RNA-to-total-protein concordance.
- **Level C (Cell-Surface Protein):** `PXD016800` B-cell surface N-glycoproteome MS + `HPA` subcellular localization.
- Sets `rna_to_surface_restoration_proven = False` whenever paired drug/KO-induced surface CD19 protein measurements are missing.

### Pillar 4 — Biological Safety & Selectivity (`src/pillars/pillar4_safety_selectivity.py`)
Screens potential therapeutic targets against `HPA_ANTIGEN_PANEL` (50 consensus normal tissues RNA, immune cell T/NK vs B-cell RNA, normal tissue IHC staining), `DepMap` pan-essentiality Chronos scores, and `GSE191007` global DEG count. Preclinical selectivity scores strictly inform hazard triage and are never presented as clinical toxicology proof.

### Pillar 5 — Secondary Antigen Escape (`src/pillars/pillar5_secondary_escape.py`)
Tracks `CD22`, `MS4A1` (CD20), `CD79A`, `CD72`, and `CD276` alongside `CD19`.
- Quantifies co-expression (`DepMap`, `GSE153670`), dual loss/preservation patterns under `GSE191007` KOs (e.g., `sgZNF143` reducing `CD19` and `MS4A1` while increasing `CD22` and `CD79A` RNA in BCP-ALL), and normal-tissue expression risks (`CD276`).

### Pillar 6 — Independent Validation & Reproducibility (`src/pillars/pillar6_validation/validation.py`)
Enforces biological independence and anti-leakage auditing across cohorts:
- Prevents cell-level pseudoreplication in single-cell data (`GSE309375` pseudobulk).
- Flags underpowered donor/replicate constraints (`GSE153697` T1/T2 = 1 unique donor; `GSE255306` = n=1 vs 1).
- Explicitly tracks DepMap vs CCLE cell-line overlap and CellGemma single-cell decoder non-overlap with bulk validation cohorts.

## Integrated Scoring & Sensitivity (`src/pillars/integrated_scoring.py`)
Weights from `config/scoring_config.yaml` aggregate Pillars 1–6 while capping scores at `<= 0.70` whenever paired surface-protein restoration is unproven, then stress-test rank stability across 5 alternative weight presets.
