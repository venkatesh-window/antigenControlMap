# PHASE 14 PLAN — CAR-T Dataset Integration, CellGemma Audit & Platform Upgrade

## Objective
Upgrade the existing Phases 0–13 **CellGemma Antigen Control Map** repository (`e20e5c1`) without rebuilding or removing existing functionality, keeping total cost strictly at **INR 0**.

## Planned 8-Stage Execution Order
1. **Stage 1 — Repository & Hardware Audit:** Verify git history, Phase 13 outputs (`285` ledger records, `82` drugs, `6` figures, `18` manuscript sections, `0` cloud GPU runs, `0` wet-lab confirmations, Phase 11 absent), local GPU (`RTX 3050 6.0 GiB` vs `9.071 GiB` 4-bit NF4 requirement), and installed packages.
2. **Stage 2 — Central Dataset Registry & Acquisition:** Build `data/dataset_registry.yaml` / `data/registry/phase14_dataset_registry.{json,csv}` with strict statuses (`DISCOVERED`, `ACCESS_VERIFIED`, `DOWNLOADED`, `PREPROCESSED`, `QC_PASSED`, `INTEGRATED`, `ANALYSED`, `BLOCKED`). Acquire:
   - `GSE153697` normalized matrix (1 patient, 2,919 cells; raw+meta already cached).
   - `GSE176418` `scATAC-seq` count matrix (NALM-6 model, 728 RNA + 245 ATAC; 0 patients).
   - `GSE225755` SuperSeries metadata + `GSE225752` 12 ATAC `narrowPeak.gz` files (skipping 4.95 GB bigWigs).
   - Mendeley `10.17632/x6kkjp7xyv.1` (Domizi et al., Nat Commun 2025 CITE-seq: 3 paired pre/relapse patients + healthy BM bridge `BM17492`).
   - `GSE235760` (`RAW.tar`, strictly secondary CAR-T product immune context) & `GSE197215` (metadata only; 4x1GB Seurat RDS skipped).
   - `GTEx v8` live REST API v2 (54 normal tissues, hg38 TSS coords) & `ChEMBL` REST API (16 priority drugs MoA/SMILES).
   - Verify and honestly mark `Cytobank 121064/121078/121091` and `DrugBank` bulk XML as `BLOCKED` (auth required).
3. **Stage 3 — Multi-Modal Bioinformatics Pipeline:** Assay-specific normalization, HGNC harmonization, `GSE153697` 4-population subclone contrasts + intron-retention check, `GSE176418` RNA+scATAC integration, `GSE225752` narrowPeak vs hg38 TSS (`±2kb`/`±25kb`) joined with `GSE225754` RNA, Mendeley CITE-seq paired RNA vs AbSeq CLR concordance, `GSE235760` immune-only T-cell summary.
4. **Stage 4 — CellGemma Two-Stage Inference Audit:** Verify live HF revision (`6212145e0131d3744171739ea5232afc6aaa7c76`), 13 decoders (`0` B-ALL decoders), local hardware blocker, strict `NOT EXECUTED` / `UNSUPPORTED` matrix, and zero-cost Colab/Kaggle pilot notebook (`notebooks/phase14_cellgemma_pilot.ipynb`).
5. **Stage 5 — Six-Pillar Upgrade, Two-Route Scoring & AntigenBench:** Dual-atlas safety (`GTEx v8` + `HPA`), `ChEMBL` MoA direction-of-effect, Two-Route Agreement (no high confidence without Route 1), 7-antigen secondary risk (`CD19, CD22, MS4A1, CD79A, CD72, CD276, GPNMB`), bootstrap CIs, ablation, multi-seed stability, leakage audit, and AntigenBench.
6. **Stage 6 — Streamlit Dashboard Upgrade:** Add 4 focused Phase 14 pages covering all 20 required sections plus live CSV/MD download buttons while keeping all Phase 0–13 pages intact.
7. **Stage 7 — Testing, Figures & 9 Documentation Reports:** Run full Phase 0–14 pytest suite, generate 300 DPI Phase 14 figures, write all 9 requested Phase 14 reports, and visually inspect figures.
8. **Stage 8 — Final Audit & Git Commit:** Review diff, ensure zero raw data/secrets/weights staged, commit cleanly, and push to `origin/main`.
