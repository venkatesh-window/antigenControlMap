# Phase 36 — Reproducibility, Provenance & Limitations

**Status:** **`PROPOSED — NOT PERFORMED`** (`execution_status = NOT_YET_PERFORMED`)

---

## 1. Frozen Historical Provenance Preserved

Phase 36 modifies **zero** Phase 0–35 scientific outputs, ranking scores, CSVs, or historical manifests:

- Base repository commit: `98a5b8b37ebce20b7f7450fa3fd2ce7d22e22ac9` (`main`)
- Phase 29 invariants preserved verbatim: `296` total hypotheses (`285` queue + `11` watchlist, `0` overlap), `HIGH = 0`, `MODERATE = 2`, `LOW = 224`, `INSUFFICIENT_EVIDENCE = 70`, `Panobinostat -> CD22 = 0.355`, `Panobinostat -> MS4A1 = 0.355`, `Dexamethasone -> CD33 = 0.120`, `cellgemma_weight = 0.0`.
- Supplemental dashboard additions (`src/visualization/phase29_views.py`, `dashboard/pages/phase29_drug_prioritization_page.py`) read `reports/phase35/*` and `reports/phase34/gse302493_*` strictly **read-only** via repository-relative paths (`config.settings.get_settings().reports_dir`) with zero mutation of `Phase29Bundle` or scoring columns.

---

## 2. Key Scientific & Methodological Limitations

1. **Zero wet-lab validation performed:** All Phase 36 documents specify prospective protocols (`NOT_YET_PERFORMED`). No post-treatment surface-protein restoration or CAR-T cytotoxicity data exist in this repository.
2. **Primary hypotheses remain single-line RNA signals (`KOPN-8` only):**
   - `Panobinostat -> CD22` (`0.355`, `MODERATE`): `GSE78234` `KOPN-8` `n=4` pairs (`5 nM / 24 h`), RMA `log2FC = +0.7361`, paired BH `padj = 0.0300`, **yet unpaired Welch BH FDR = `0.1760`** (`REH` and `SEM` not significant).
   - `Panobinostat -> MS4A1` (`0.355`, `MODERATE`): `GSE78234` `KOPN-8` `n=4` pairs, RMA `log2FC = +2.7958`, paired BH `padj = 0.0073`, Welch BH `0.0247`, **yet `REH` and `SEM` not significant** and baseline `PXD016800` surface `MS4A1` is `ND (0/3)` across `KOPN-8`, `REH`, and `SEM`.
3. **Baseline `CD19`-positive cell-line limitation:** `KOPN-8`, `NALM6`, `REH`, and `SEM` all express baseline `CD19` (and `CD22` in `PXD016800` for `KOPN-8/REH/SEM`). Testing true *restoration after CAR-T relapse* requires Stage 3 antigen-low clones or authenticated relapsed patient blasts.
4. **Collateral-loss sentinel:** `Panobinostat` in `SEM` reduced `CD33` RNA (`-0.6273`, paired BH `padj = 0.0127`, Welch BH `0.1760`) — must be monitored experimentally.
5. **CellGemma non-scoring status:** `0/13` official `google/cellgemma-e4b` `ExpressionDecoder` checkpoints match B-ALL (`cellgemma_weight = 0.0`); Phase 27 Stage 1 outputs are out-of-context technical token emissions (`11/17` potentially truncated, `6/17` zero-DOWN early stops, `113` dropped signed tokens, `CD19 = 0/17`).
6. **Supplemental safety & baseline evidence caveats (Phase 34–35):**
   - **GTEx v8** (`TPM`, `gtex_v8 / GENCODE v26 / GRCh38.p12`) bulk organ RNA understates hematopoietic cell-subset exposure (e.g., `CD33` myeloid monocytes/DCs captured in HPA).
   - **Human Protein Atlas** (`nTPM`, live JSON API fetched `2026-12-25`) does not embed a release version tag in per-gene JSON responses. `GPNMB` has `MISSING_NOT_REPORTED` IHC reliability and subcellular location, plus empty `RNA tissue specific nTPM` dict (`Low tissue specificity` — NOT zero RNA).
   - **DepMap 24Q4 CN** (`33` B-ALL lines) reflects unperturbed tumor cell-line genomics (`combined_with_normal_tissue_expression = False`), not post-CAR-T selective pressure or clinical toxicity.
   - **`GSE302493` AbSeq/RNA** (`42,999` cells, `PDLTC-CR`, `M72`/`M73`, `n=1` human donor) is strictly `UNPERTURBED_BASELINE_PDX` (`is_post_treatment_restoration_assay = False`); `MS4A1`, `CD276`, `CD79A`, `CD72`, and `GPNMB` are absent from the `51`-tag `pAbO` AbSeq panel; cells are NOT independent biological replicates.
   - **Normal-tissue RNA/IHC does NOT prove clinical toxicity** (`clinical_toxicity_proven = False` for all rows).
7. **ChEMBL potency scope:** `CHEMBL483254` (`Panobinostat`) bioactivity reflects primary HDAC target inhibition, **not** direct `CD22` or `MS4A1` binding.
8. **External Stage 1 archive still unpublished:** `phase27_kaggle_cellgemma_outputs.zip` (`29,457` B, SHA-256 `b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561`) remains prepared locally (not published to GitHub Releases; awaiting explicit user approval).
9. **Local environment portability:** Interactive Streamlit dashboard verification in Phase 36 uses headless `streamlit.testing.v1.AppTest` because Chrome remote debugging (`DevToolsActivePort`) was unavailable in this environment; human visual browser inspection before external publication/demo is recommended.

---

## 3. Reproducibility Controls Implemented

- Zero hardcoded Windows user paths in dashboard or Phase 36 test code.
- Graceful missing-file handling in `load_phase35_supplemental_bundle()` (missing optional files display explicit warnings without crashing Phase 29 exploration).
- Complete SHA-256 provenance recorded in `reports/phase36/phase36_manifest.json` alongside intact historical manifests (`P29`, `P30`, `P33`, `P34`, `P35`).
- Zero GPU, zero paid APIs, and zero external network calls required to run the dashboard or Phase 36 test suite.
