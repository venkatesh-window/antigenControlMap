# Phase 33 — Reproducibility & Portability Audit

---

## 1. Reproducibility Matrix

| Dimension | Classification | Evidence & Exact Details |
| --- | :---: | --- |
| **Fresh-clone report / UI browsing** | **PASS** | All `743` tracked files include Phases 2–30 CSVs/manifests, 18 authoritative Phase 27–29 PNGs, `docs/phase30_*`, and `app.py` + Phase 32 Explorer. Launching `streamlit run app.py` requires **no** raw dataset downloads. |
| **Dataset availability (local workstation)** | **PASS WITH LIMITATIONS** | `476` files under `data/` present locally (`7` tracked registries + `469` gitignored totaling **`6.75 GB`**); `40/40` Phase 29 hashed inputs verified live unchanged. |
| **Gitignored input dependencies (fresh clone)** | **WARNING** | Re-executing Phase 29 requires `8 / 40` gitignored `data/` inputs (`49,612,873` B / `49.6 MB`). Rebuilding Phases 0–27 requires all `469` gitignored `data/` files (`6.75 GB`, including `cropseq_nalm6.rds` `909.2 MB`, `DepMap` CSVs `1.23 GB`, `GSE309375` `.h5` `140 MB`). |
| **External CellGemma ZIP dependency** | **WARNING** | `phase27_kaggle_cellgemma_outputs.zip` (`29,457` B, SHA-256 `b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561`) sits outside Git at `C:\Users\gsven\Downloads\phase27_kaggle_cellgemma_outputs.zip`. Required to re-run Phases 28–29 on a fresh clone. |
| **Dependency declarations** | **PASS** | `requirements.txt` declares all CPU packages (including `pydeseq2>=0.7.0,<1.0.0`); `torch` is documented as optional; cloud GPU packages (`transformers`, `bitsandbytes`, `accelerate`, `safetensors`, `huggingface_hub`, `psutil`, `nbformat`) live separately in `requirements-cloud.txt`. |
| **Repository-relative paths** | **PASS WITH LIMITATIONS** | Phase 32 (`phase29_views.py`, `phase29_drug_prioritization_page.py`) uses strictly repository-relative paths (`0` hardcoded Windows paths). Legacy Phase 28 (`qc_analysis.py`) and Phase 29 (`inventory.py`) CLI scripts default to `C:\Users\gsven\Downloads\...` (override via `--input-zip` / `--downloads-zip`). |
| **CPU-only execution** | **PASS** | Phases 0–29 analysis, Phase 32 dashboard, and all `156` pytest tests execute 100% on CPU (`budget = INR 0`). GPU is only needed if re-running `google/cellgemma-e4b` Stage 1 on Kaggle/Colab (`notebooks/phase27_kaggle_cellgemma_end_to_end.ipynb`). |
| **Dashboard startup** | **PASS** | Verified via `streamlit run app.py --server.port 8532 --server.headless true` (clean Uvicorn startup) and headless `AppTest` over both `app.py` and `phase29_drug_prioritization_page.py` (`0` exceptions). |
| **Automated test coverage** | **PASS** | **`35`** test modules across `tests/` (`156 passed, 1 warning in 139.77s` verified at Phase 32 commit `78f0cc5`; covers config, registry, preprocessing, baseline, Phases 4–10, 12–15, 18–19, 24–30, and 32). *Note:* Historical Phase 11 is intentionally absent; `1` benign SciPy `RuntimeWarning` remains in `tests/test_phase6_validation.py`. |
| **Live remote Git check (this turn)** | **WARNING** | `git ls-remote origin refs/heads/main` could not reach GitHub port 443 during Phase 33 (`Failed to connect`); local `HEAD` and tracking `origin/main` both equal `78f0cc5ac3d86d5ac8eee60ce2e87fa868ec87f4`. |

---

## 2. Explicit Scientific & Data Limitations Verified

| Limitation | Verified Status | Exact Evidence |
| --- | :---: | --- |
| Post-treatment surface-protein restoration assays | **ABSENT (`0` assays)** | `296/296` hypotheses = `NOT_EXPERIMENTALLY_MEASURED`. |
| CAR-T cytolysis / functional killing validation | **ABSENT (`0` assays)** | `car_t_efficacy_claimed = False` (`296/296`). |
| B-ALL-matched CellGemma `ExpressionDecoder` | **ABSENT (`0 / 13`)** | `b_all_decoder_matched = False` everywhere; `cellgemma_weight = 0.0`. |
| `CD33` / `CD38` local safety-panel coverage | **MISSING** | Absent from `gtex_v8_safety_summary.csv` (`22` genes), `hpa_20gene_expanded_evidence.csv` (`20`), and `phase5_copy_number_summary.csv` (`20`). |
| `GSE302493` adult BCP-ALL PDX AbSeq archive | **UNPROCESSED in P14–P29** | Raw `GSE302493_Matrix_all_samples.csv.gz` (`12.3 MB`) + 2 RSEC files present locally; no standalone Phase 14–29 concordance CSV. |
| `GSE190841` `CD19` APA events CSV | **EMPTY (`0` data rows)** | `GSE190841_cd19_apa_events.csv` (`613` B, `0` rows); `target_panel_apa_events.csv` (`36` rows) and `pau_processed.parquet` (`41,860` rows) are populated. |
| Auth-blocked / quarantined / direction-only datasets | **INCOMPLETE / BLOCKED** | `CYTOBANK_121064/121078/121091` & `DRUGBANK_PUBLIC` login-gated; `GSE169152` quarantined (corrupted decimals); `GSE212591`/`GSE34880`/`GSE221273` direction-only in Phase 29 (`n_bio_rep = 0`); `14/28` Stage C targets lack human ChEMBL target IDs. |
