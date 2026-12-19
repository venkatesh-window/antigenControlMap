# Phase 14 Final Report — CellGemma Antigen Control Map

**Repository:** `https://github.com/venkatesh-window/antigenControlMap` (`main` branch)  
**Pre-Phase 14 Base Commit:** `e20e5c1` (`feat: implement phase13 scientific evidence integration and research finalization`)  
**Total Cost:** **INR 0** (open-source tools & open-access datasets only)  
**Clinical / Wet-Lab Disclaimer:** Research hypothesis platform only. Zero clinical treatment recommendations (`clinical_treatment_recommendation = False` for all 85 drugs) and zero `EXPERIMENTALLY VALIDATED` claims.

## 1. Repository Audit Summary
Verified live on disk against Phase 13 outputs: `285` deduplicated ledger records, `82` audited compound-target hypotheses, `6` Phase 13 figures, `18`-section manuscript draft (`docs/phase13_final_research_report.md`), `phase11_confirmed_absent = True`, `phase12_outcome_code = OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE` (`78` unexecuted NaN rows), and Top 6 ranking baseline (`PAX5 0.6926`, `EBF1 0.6251`, `BTK 0.5788`, `ZNF143 0.5494`, `PRDX1 0.5058`, `IKZF1 0.5043`). All Phase 0–13 code, datasets, reports, notebooks, and dashboard pages were preserved intact.

## 2. Newly Integrated Datasets & Statuses
Central registry (`data/dataset_registry.yaml`, `data/registry/phase14_dataset_registry.{csv,json}`): **`27` datasets** -> **`22 ANALYSED`**, **`4 BLOCKED`**, **`1 ACCESS_VERIFIED`**. New/expanded Phase 14 datasets:
- `GSE153697` (`primary_cart_tumor`, `n=1` patient, `2` GSMs, `2,919` cells, `17,516` genes): `ANALYSED`
- `GSE176418` (`primary_cart_tumor`, `0` patients, `973` GSMs = `728` RNA + `245` ATAC NALM-6 cells): `ANALYSED`
- `MENDELEY_X6KKJP7XYV` (`primary_cart_tumor`, `3` cartridges, `32,973` singlets, `3` paired pre/relapse patients, `8` AbSeq `pAbO` epitopes): `ANALYSED`
- `GSE225755` (`GSE225752` `12/12` ATAC `narrowPeak.gz` + `GSE225754` bulk RNA, `n=3` B-ALL lines): `ANALYSED`
- `GSE235760` (`secondary_cart_product_immune`, `5` patients, `20` MTX libraries, `52,499` T cells; strictly isolated from tumor data): `ANALYSED`
- `GSE197215` (`secondary_cart_product_immune`, SOFT metadata only; 4x ~1 GB Seurat `.rds.gz` skipped): `ACCESS_VERIFIED`
- `GTEX_V8` (`54` healthy tissues, `22/22` genes, `1,188` rows via API v2): `ANALYSED`
- `CHEMBL_REST_V35` (`16/16` priority drugs, `24` target-action rows): `ANALYSED`

## 3. Blocked / Inaccessible Datasets
- `CYTOBANK_121064`, `CYTOBANK_121078`, `CYTOBANK_121091`: **`BLOCKED`** (HTTP 302 login redirect to `https://community.cytobank.org/cytobank/login`).
- `DRUGBANK_PUBLIC`: **`BLOCKED`** (academic registration required for bulk XML download).
- `GSE169152`: Quarantined (98.8% corrupted decimals; excluded from quantitative scoring).

## 4. `GSE153697` Findings (`PUBLIC-DATASET SUPPORTED`, `n=1` patient)
- `T1-CD19pos` (`1,189`): B-cell identity `0.9579`, `CD19` mean log1p `1.2191` (`71.4%` nonzero), `CD22` `0.4706`.
- `T1-CD19neg` (`524` pre-existing): B-cell identity `0.1368`, `CD19` `0.0811` (`4.77%` nonzero), `CD22` `0.0470`.
- `T2-CD19pos` (`442`): B-cell identity `1.0931`, `CD19` `0.6204` (`36.2%` nonzero), `CD22` `0.5019`.
- `T2-CD19neg` (`764` relapse): B-cell identity **`1.1330`**, `CD19` **`0.6035` (`46.47%` nonzero)**, `CD22` **`0.6139`**. Relapse `CD19`-negative sorted cells retained B-cell identity and `CD19` mRNA.
- **Intron-retention audit:** `intron_retention_features_in_matrix = 0` (requires raw SRA BAM reprocessing via `PRJNA643723`).

## 5. `GSE176418` Findings (`PUBLIC-DATASET SUPPORTED`, `0` patients, 1 exp/arm)
- RNA (`495` CAR-T vs `233` Ctrl-T SMART-seq2 cells; `32,257` genes): descriptive activation shifts (`CD69 +0.7723`, `CD19 +0.3788`, `IRF4 +0.3131`, `IKZF1 +0.2334`, `CUL1 +0.2061`, `MKI67 -0.4029`).
- scATAC (`63,045` peaks × `245` cells): **245/245 cells are CAR-T co-culture (`0` Ctrl-T ATAC controls in processed matrix)**; control comparisons remain `NaN`. Cell-level p-values suppressed to avoid pseudoreplication.

## 6. IKAROS 2025 Multi-Modal Findings (`GSE225755` + `MENDELEY_X6KKJP7XYV`)
- **CITE-seq (`SURFACE-PROTEIN SUPPORTED`, `3` paired primary pre/relapse patients, `32,973` singlets, 8 AbSeq epitopes, NO `CD22` AbSeq):**
  - `CHP105 -> CHP105R`: `CD19` RNA `+0.0305` (`0.2289 -> 0.2594`), AbSeq CLR **`-2.3822`** (`0.2645 -> -2.1177`), `rho` `+0.4909 -> -0.1042`.
  - `CHP136 -> CHP136R`: `CD19` RNA `-0.1245` (`0.2760 -> 0.1515`), AbSeq CLR **`-2.9292`** (`1.4915 -> -1.4377`), `rho` `+0.3212 -> -0.1176`.
  - `UP29B -> UP29BR`: `CD19` RNA `-0.1293` (`0.3007 -> 0.1714`), AbSeq CLR **`-2.5417`** (`0.9495 -> -1.5922`), `rho` `+0.2601 -> -0.1182`.
  - Healthy BM bridge `BM17492`: `CD19` `rho = 0.0756–0.1455` (`97.42–99.68%` AbSeq+); `MS4A1` `rho = 0.6246–0.6631`.
- **Bulk ATAC+RNA (`GSE225752`/`GSE225754`, `n=3` lines `NALM6`, `REH`, `SUP-B15`):** `CD19` cis25kb ATAC `+0.0301`, RNA `-0.2586` (FDR `0.5117`); `CD22` cis25kb `+0.1596`, RNA `-0.6826` (FDR `0.4677`); `SPPL3` cis25kb `-0.1078`, RNA `-0.1846` (**FDR `0.0187`**); `PAX5` cis25kb `+0.1683`, RNA `+0.2851` (FDR `0.1376`).

## 7. Secondary Immune-Product Dataset Separation
`GSE235760` (`5` patients, `20` MTX libraries, `52,499` T cells) verified `CD19` mean log1p `0.0000–0.0008` and `PAX5` `0.0000–0.0004`, confirming T-cell identity. Stored exclusively in `reports/phase14/gse235760_cart_product_immune_context.csv` and never merged with tumor blast cohorts.

## 8. CellGemma Compatibility & Execution Status
- Status: **`NOT EXECUTED`** (`0/12` pilot runs; `70` `NOT EXECUTED` + `14` `UNSUPPORTED` = `84` rows, all predictions `NaN`).
- Outcome: **`BLOCKED_LOCAL_HARDWARE_AND_NO_B_ALL_DECODER`**.
- Live HF SHA verified: `6212145e0131d3744171739ea5232afc6aaa7c76` (`apache-2.0`, `gated: false`, `51` files, `13` decoders, **`0` B-ALL decoders**).
- Local blocker: `RTX 3050 6GB Laptop GPU` (`6.0 GiB` VRAM < `9.071 GiB` static / ~`12.2 GiB` peak 4-bit NF4), `torch 2.14.1+cpu`, missing `transformers`/`accelerate`/`bitsandbytes`/`safetensors`/`huggingface_hub`.
- `AZACITIDINE` synonym-matched to `5-Azacytidine` in Tahoe-100M (`NOT EXECUTED`); `IBRUTINIB` and `PEVONEDISTAT` genuinely absent (`UNSUPPORTED`).

## 9. Updated Six-Pillar Regulator Rankings (0.70 Surface-Proof Ceiling)
1. `PAX5`: **`0.6926`** (95% CI `0.5257–0.7000`, `FAVORABLE_PRECLINICAL_SELECTIVITY`, `GTEx 0/51`)
2. `EBF1`: **`0.6251`** (95% CI `0.4496–0.7000`, `FAVORABLE_PRECLINICAL_SELECTIVITY`, `GTEx 21/51`)
3. `BTK`: **`0.5788`** (95% CI `0.3416–0.7000`, `FAVORABLE_PRECLINICAL_SELECTIVITY`, `GTEx 1/51`)
4. `ZNF143`: **`0.5494`** (95% CI `0.3967–0.7000`, `LOW_SAFETY_ESSENTIAL`, `GTEx 25/51`, Chronos `-0.5511`)
5. `PRDX1`: **`0.5058`** (95% CI `0.3536–0.6947`, `MODERATE_CAUTION`, **`GTEx 51/51` max `790.598 TPM`**)
6. `IKZF1`: **`0.5043`** (95% CI `0.3643–0.6729`, `MODERATE_CAUTION`, `GTEx 2/51`)

Seed stability Spearman `rho`: `seed_42 = 0.9844`, `seed_123 = 1.0000`, `seed_2026 = 0.9935`.

## 10. Two-Route Drug Ranking & Direction-of-Effect (`85` Compounds)
- `REGULATOR_ROUTE_ONLY_HYPOTHESIS`: `44` | `INSUFFICIENT_EVIDENCE`: `41` | `HIGH_CONFIDENCE_TWO_ROUTE`: **`0`** (Route 1 CellGemma `NOT EXECUTED`).
- Top hypotheses (max `0.3825`): `TIRABRUTINIB` (`0.3825`), `Tirabrutinib (hydrochloride)` (`0.3825`), `IBRUTINIB` (`0.3450`), `PEVONEDISTAT` (`0.3350`), `5-Azacytidine` (`0.3325`), `Belinostat` (`0.3325`), `Bortezomib` (`0.3325`), `Lenalidomide (hemihydrate)` (`0.3325`), `Fostamatinib` (`0.3075`), `Decitabine` (`0.2875`), `INGENOL MEBUTATE` (`0.2800`).

## 11. Dual-Atlas Normal-Tissue Safety (`GTEx v8` vs `HPA v24+`)
Major Phase 14 catch: `PRDX1` (#5) is expressed at `>= 10 TPM` in **`51/51`** healthy non-lymphoid tissues (`Esophagus_Mucosa 790.598 TPM`, `Whole Blood 52.979 TPM`), elevating systemic off-target caution where earlier HPA summary values were missing. `PAX5` (`0/51`), `BTK` (`1/51`), and `IKZF1` (`2/51`) show the most lineage-restricted healthy RNA profiles among the Top 6.

## 12. Secondary Antigen Escape Risks (`10` Cohorts)
- `GSE221273 (MI-2, n=12)`: **`1.00 UNACCEPTABLE_COLLATERAL_LOSS`** (`CD22`, `MS4A1`, `CD79A`, `CD72` all suppressed).
- `GSE225754 (shIKZF1, n=3)`: `0.30 NOMINAL_DOWNREGULATION_WATCH`.
- `GSE34880 (Vorinostat, n=6 patients)`: `0.20 NOMINAL_DOWNREGULATION_WATCH` (`CD22 -1.3703`).
- `GSE212591 (Decitabine, n=6)`: `0.15 CHECKPOINT_INDUCTION_RISK` (`CD276 +1.3024`).
- `GSE78234 (Panobinostat, n=3)`: `0.10 NOMINAL_DOWNREGULATION_WATCH` (`CD72 -0.4886`).
- `GSE153697`: `DESCRIPTIVE_SINGLE_PATIENT_NOT_SCORED` (`n=1`).

## 13. AntigenBench & Independent Validation Metrics
- `6` records separated into Grade A (`NUDT21`, `ZNF143`), Grade B (`CD81`), Grade C (`CUL1`/`PEVONEDISTAT`, `BTK`/`IBRUTINIB`, `PRKCD`/`INGENOL MEBUTATE`).
- Top-5 regulator recovery: **`2/5`** (`ZNF143 #4`, `BTK #3`); Top-10: **`3/5`** (`+CD81 #7`); `NUDT21 #17`, `CUL1 #20`.
- Top-5 drug recovery: **`2/3`** (`IBRUTINIB #3`, `PEVONEDISTAT #4`; `INGENOL MEBUTATE #11`); shortlist reduction ratio: **`0.1176`**; two-route improvement: `NOT EXECUTED`.

## 14. Leakage Audit Summary
`25` rows audited (`reports/phase14/phase14_leakage_audit.csv`). Five pretraining-overlapping sources (`TAHOE_100M`, `FIGSHARE_29498366`, `GSE92742`, `GSE139944`, `GSE133344`) flagged `cellgemma_pretraining_overlap = True` (`eligible_for_independent_claim = False`). Blocked/corrupted datasets (`CYTOBANK_121064/121078/121091`, `GSE169152`) also barred from independent claims.

## 15. Dashboard & Visualization Upgrade
- Four new zero-emoji Streamlit pages registered in `app.py`: `phase14_overview_and_datasets_page.py`, `phase14_multimodal_explorer_page.py`, `phase14_cellgemma_and_ranking_page.py`, `phase14_safety_validation_exports_page.py` (all Phases 0–13 pages preserved) + live CSV/MD export buttons.
- Five 300 DPI publication-ready figures generated under `reports/phase14/figures/` (`p14_fig1`–`p14_fig5`) and visually inspected after fixing clipping, label collision, and legend placement.

## 16. Automated Testing & Smoke Verification
- `pytest tests/test_phase14_platform.py -v`: **`7 passed in 18.53s`**
- Full `pytest -v` (Phases 0–14): **`93 passed, 1 warning, 0 failed, 0 skipped in 125.41s`** (single SciPy `RuntimeWarning` in pre-existing `tests/test_phase6_validation.py`).
- Headless Streamlit smoke check (`app.py --server.port 8515 --server.headless true`): **`HTTP_STATUS=200`**.

## 17. Key Artifacts & Root Reports
- Root reports: `PHASE14_PLAN.md`, `PHASE14_PROGRESS.md`, `PHASE14_FINAL_REPORT.md`, `DATASET_INTEGRATION_REPORT.md`, `CELLGEMMA_INFERENCE_REPORT.md`, `SCIENTIFIC_VALIDATION_REPORT.md`, `DATA_PROVENANCE.md`, `LIMITATIONS.md`, `REPRODUCIBILITY.md`.
- Code: `config/phase14_config.yaml`, `src/data/phase14_downloader.py`, `src/data/phase14_dataset_registry.py`, `src/preprocessing/phase14_multimodal.py`, `src/cellgemma/phase14_inference_audit.py`, `src/pillars/phase14_scoring_and_validation.py`, `src/visualization/phase14_plots.py`, `src/visualization/phase14_views.py`, `notebooks/phase14_cellgemma_pilot.ipynb`, `tests/test_phase14_platform.py`.
- Data/Reports: `data/dataset_registry.yaml`, `data/registry/phase14_dataset_registry.{csv,json}`, `reports/phase14/*.{csv,json}`, `reports/phase14/figures/p14_fig{1..5}_*.png`.

## 18. Data Provenance & Budget Verification
27/27 Phase 14 download SHA-256 checksums programmatically verified against `data/raw/phase14/phase14_download_manifest.json`. Raw downloads (`~2.2 GB` in `data/raw/`) and processed files (`data/processed/phase14/`) are excluded from Git tracking. Total spend: **INR 0**.

## 19. Scientific Limitations
See `LIMITATIONS.md` (14 explicit limitations covering unexecuted GPU inference, absent B-ALL decoder, `n=1` `GSE153697`, `0` ctrl ATAC cells in `GSE176418`, RNA-vs-surface decoupling, zero `CD22` AbSeq in Mendeley, missing intron-retention features, auth-gated Cytobank/DrugBank, `PRDX1` ubiquitous GTEx expression, zero wet-lab confirmation, and absent Phase 11).

## 20. Exact Next Steps for Free Cloud CellGemma Execution (INR 0)
1. Upload/open `notebooks/phase14_cellgemma_pilot.ipynb` in Google Colab Free (`T4 16 GB`) or Kaggle Notebooks Free (`GPU T4 x2`).
2. Run zero-download preflight cell (`mem_get_info` free VRAM + tiny NF4 test).
3. If passed, cache pinned `6212145e0131d3744171739ea5232afc6aaa7c76` in ephemeral VM storage and run Pilot A (`ZNF143`/`jurkat`) + Pilot B (`PANOBINOSTAT`/`tahoe`), separating Stage 1 emitted residual tokens from `mean_global` fallback.
4. Keep all outputs labeled out-of-context (`jurkat`/`tahoe` != B-ALL) until validated in prospective B-ALL flow-cytometry (`CD19`/`CD22`) + CAR-T co-culture assays.

## 21. Final Status Labels Summary
- **Platform, Registry, Multi-Modal Pipeline, Safety, AntigenBench, Dashboard, Tests:** `PUBLIC-DATASET SUPPORTED` / locally tested (`93/93` passed, `HTTP_STATUS=200`).
- **Paired Surface `CD19` Collapse (`MENDELEY_X6KKJP7XYV`):** `SURFACE-PROTEIN SUPPORTED` (`n=3` matched pairs).
- **CellGemma Two-Stage Inference:** `NOT EXECUTED` (`0/12` perturbations, `NaN` preserved).
- **Two-Route High-Confidence Drug Hits:** `INSUFFICIENT EVIDENCE` (`0/85`).
- **Wet-Lab / Clinical Antigen Restoration:** `NOT EXECUTED` (`0` `EXPERIMENTALLY VALIDATED` claims).
