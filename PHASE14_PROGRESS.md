# Phase 14 Progress Log

**Base Commit (Phase 13):** `e20e5c1` (`feat: implement phase13 scientific evidence integration and research finalization`)  
**Budget:** INR 0  
**Phase 11 Status:** Confirmed absent (never implemented; zero commits or artifacts)

| Stage | Scope | Status | Verified Output |
| --- | --- | --- | --- |
| Stage 1 | Repository, Phase 13, and local hardware audit | `COMPLETED` | Verified `285` ledger rows, `82` drugs, `6` Phase 13 figures, `18` manuscript sections, `RTX 3050 6.0 GiB` / `torch 2.14.1+cpu` |
| Stage 2 | Central dataset registry & public downloads | `COMPLETED` | `27` datasets (`22 ANALYSED`, `4 BLOCKED`, `1 ACCESS_VERIFIED`); `27/27` SHA-256 digests logged in `data/raw/phase14/phase14_download_manifest.json` |
| Stage 3 | Multi-modal bioinformatics pipeline | `COMPLETED` | `GSE153697`, `GSE176418`, `GSE225755`/`GSE225752`/`GSE225754`, `MENDELEY_X6KKJP7XYV` (`32,973` singlets), `GSE235760` (`52,499` T cells), `GTEx v8` (`22` genes × `54` tissues), `ChEMBL` (`16` drugs) |
| Stage 4 | CellGemma two-stage inference audit & cloud notebook | `COMPLETED` (`NOT EXECUTED` GPU) | Live HF SHA verified (`6212145e0131d3744171739ea5232afc6aaa7c76`), `13` decoders (`0` B-ALL), `0/12` executed, `notebooks/phase14_cellgemma_pilot.ipynb` created |
| Stage 5 | Six-pillar upgrade, two-route scoring, AntigenBench & leakage audit | `COMPLETED` | `21` regulators (Top 6 preserved, `<=0.70` cap), `85` drugs (`0` high-confidence two-route), `10` secondary-antigen cohorts, `6` AntigenBench records, `25` leakage-audit rows |
| Stage 6 | Streamlit dashboard upgrade | `COMPLETED` | 4 new Phase 14 pages + CSV/MD exports registered in `app.py` (Phases 0–13 intact) |
| Stage 7 | Figures, 9 root Markdown reports & verification tests | `COMPLETED` | `5` 300 DPI PNGs visually inspected (`p14_fig1`–`p14_fig5`), `9` root Markdown docs, `93 passed, 1 warning, 0 failed, 0 skipped`, Streamlit `HTTP_STATUS=200` |
| Stage 8 | Final Git diff audit, commit & push | `PENDING_FINAL_PUSH` | Zero raw data/weights/secrets to be staged; push cleanly to `origin/main` |

## Notable Issues Encountered & Resolved

1. **Mendeley API endpoint:** `api/datasets/x6kkjp7xyv?version=1` returned empty files -> switched to `https://data.mendeley.com/public-api/datasets/x6kkjp7xyv` (all 6 files downloaded and SHA-256 verified).
2. **GTEx v2 gene ID resolution:** Direct unversioned/wrong-version ENSG lookup returned 0 rows -> resolved GENCODE v26 IDs via `/api/v2/reference/gene?geneId={sym}&gencodeVersion=v26` + `datasetId=gtex_v8` (`22/22` genes, `1,188` rows).
3. **Tahoe-100M synonym gap:** `AZACITIDINE` initially flagged `UNSUPPORTED` -> matched verified Tahoe-100M entry `5-Azacytidine` (`NOT EXECUTED`). `IBRUTINIB` and `PEVONEDISTAT` remain genuinely absent (`UNSUPPORTED`).
4. **Plot polish:** Fixed negative bar clipping in `p14_fig2` (`ylim(-0.30, 0.78)`), label offsets for `ZNF143`/`CUL1`/`SYK`/`EZH2` in `p14_fig3`, and moved legend below the x-axis in `p14_fig4`; re-rendered and visually inspected all three updated PNGs.
5. **Phase 14 registry test path helper:** Fixed `cfg.data_dir` -> `cfg.project_root / "data"` in `src/data/phase14_dataset_registry.py` and `tests/test_phase14_platform.py`.
