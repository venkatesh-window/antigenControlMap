# Phase 4 Methodology: Cloud-Executable CellGemma Integration, Six-Pillar Evidence Synthesis, and Drug Candidate Discovery

## 1. Scientific Objective

Phase 4 integrates predictive foundation-model compatibility checks (`google/cellgemma-e4b`) with Phase 2/3 processed multi-omic B-cell datasets, a structured Six-Pillar scoring framework, and a conservative public drug-discovery workflow—designed to execute reproducibly under a strict **INR 0 budget** across **Google Colab Free**, **Kaggle Notebooks Free**, or **CPU-only local workstations**.

## 2. Strict Evidentiary Hierarchy

Every computation separates biological evidence into distinct categories that are never conflated:

1. **Experimental Perturbation Observations:** Direct CRISPR knockout (`GSE191007` BCP-ALL & lymphoma RNA-seq) and genome-wide CART19 survival screens (`GSE130819`).
2. **Clinical / Observational Associations:** Pre-CART19 B-ALL bone marrow RNA-seq (`GSE153670`), sorted scRNA pseudobulk (`GSE153697`, n=1 donor T1/T2), patient scRNA (`GSE309375`), DepMap 24Q4 lymphoid RNA & Chronos essentiality.
3. **Proteomic Evidence (Strictly Stratified):** Whole-cell lysate MS3 (`CCLE_PROTEOMICS_2020`) kept separate from cell-surface N-glycoprotein MS (`PXD016800`) and normal-tissue HPA RNA/IHC (`HPA_ANTIGEN_PANEL`). RNA elevation never implies surface-protein restoration.
4. **Computational Predictions:** `google/cellgemma-e4b` perturbation responses (`cellgemma_inference_executed` flag explicitly tracks whether GPU inference actually ran; predictions in T-ALL Jurkat or pan-cancer Tahoe decoders are permanently marked out-of-context for B-ALL).
5. **Mechanistic Drug Hypotheses:** Documented public target interactions (`DGIdb v5`, `ChEMBL`, `PubChem`, `Tahoe-100M` metadata) that lack direct experimental B-ALL CD19 restoration assays are explicitly capped (`<= 0.45`) and labelled hypotheses.

## 3. Pipeline Execution Stages

Orchestrated by `src/pillars/phase4_pipeline.py` with SHA-256 checkpoints (`src/cloud/cloud_checkpoint.py`):

1. `stage_1_runtime_audit`: Detect Colab/Kaggle/Local platform, CPU/RAM/Disk/CUDA/VRAM (`reports/phase4/runtime_resource_report.json`).
2. `stage_2_dataset_verification`: Verify tracked Phase 3 & HPA tables and optional Phase 2 processed matrices (`reports/phase4/cloud_input_audit.csv`).
3. `stage_3_cellgemma_compatibility`: Audit live Hugging Face `google/cellgemma-e4b` metadata, 13 decoders, and B-ALL mismatch (`reports/phase4/cellgemma_compatibility_report.md`).
4. `stage_4_drug_registry_and_mapping`: Query free DGIdb v5, PubChem PUG-REST, ChEMBL REST, and cached Tahoe-100M compound metadata.
5. `stage_5_cellgemma_perturbation`: Attempt resource-gated inference ONLY when explicitly enabled and GPU thresholds pass; otherwise record honest skipped status without halting downstream analysis.
6. `stage_6_pillars_1_to_6`: Run Pillars 1 through 6 and persist per-pillar CSV + Markdown reports.
7. `stage_7_drug_prioritisation`: Merge safety/essentiality penalties, mechanism alignment, and evidence caps into drug rankings.
8. `stage_8_integrated_scoring_and_reports`: Compute primary six-pillar composite scores, run 5-preset weight sensitivity analysis, render static PNG figures, write `phase4_manifest.json` & `phase4_summary.md`, and optionally sync/ZIP outputs for cloud download.
