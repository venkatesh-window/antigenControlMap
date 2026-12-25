# Phase 34 — Reproducibility Guide & GitHub Release Readiness

---

## 1. External Phase 27 CellGemma ZIP — GitHub Release Audit (NOT Published Automatically)

- **Path:** `C:\Users\gsven\Downloads\phase27_kaggle_cellgemma_outputs.zip`
- **Size:** `29,457` bytes (**`28.8 KiB`**, well under GitHub Release's `2 GiB` per-asset limit)
- **SHA-256:** `b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561`
- **Internal entries (`5` files, zero model weights):**
  - `phase27_input_prompts_sha256.json` (`9,485` B)
  - `phase27_kaggle_execution.log` (`3,715` B)
  - `phase27_kaggle_run_status.json` (`9,547` B)
  - `phase27_outputs_manifest.json` (`915` B)
  - `phase27_stage1_outputs.jsonl` (`70,393` B)
- **Secret scan result:** **SAFE TO PUBLISH.** Only `hf_` substrings matched are `/kaggle/tmp/hf_models_cache` and `hf_device_map_present` — **zero** Hugging Face tokens, API keys, passwords, or private patient data.
- **Recommended manual publish command (run only when ready):**
  ```powershell
  gh release create v1.0-phase27-stage1 "C:\Users\gsven\Downloads\phase27_kaggle_cellgemma_outputs.zip" --title "Phase 27 CellGemma Stage 1 Outputs (Immutable)" --notes "SHA-256: b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561 (0/13 B-ALL decoders; technical outputs only)"
  ```

---

## 2. Eight Gitignored Phase 29 Local Inputs (`49,612,873` B / `49.6 MB`)

Re-running `src.pipeline.phase29.run_phase29` on a fresh clone requires these `8` public-source files (all others — `31/40` — are tracked in Git, and `1/40` is the external ZIP above):

1. `data/processed/phase27/gse214319_gene_mapping.csv` (`3,034,408` B — rebuilt via `src.pipeline.phase27_pipeline` Stage A)
2. `data/processed/protein/PXD016800/pxd016800_surfaceome_log2.parquet` (`705,772` B — PRIDE `PXD016800`, Phase 2)
3. `data/processed/protein/PXD016800/pxd016800_sample_metadata.csv` (`3,061` B — Phase 2)
4. `data/raw/geo/phase6/GSE302493_Matrix_all_samples.csv.gz` (`12,260,336` B — NCBI GEO `GSE302493`)
5. `data/processed/protein/CCLE_PROTEOMICS_2020/ccle_total_protein_normalized.parquet` (`33,579,505` B — Gygi Lab / DepMap CCLE)
6. `data/processed/protein/CCLE_PROTEOMICS_2020/ccle_protein_sample_metadata.csv` (`23,436` B — Phase 2)
7. `data/processed/protein/HPA_ANTIGEN_PANEL_P5/hpa_20gene_expanded_evidence.csv` (`5,742` B — HPA v24+ public API, Phase 5)
8. `data/processed/perturbation/GSE190841/GSE190841_cd19_apa_events.csv` (`613` B — `0` data rows, NCBI GEO `GSE190841`)

---

## 3. Fresh-Clone CPU-Only Quick Start (Zero Extra Downloads Needed for Dashboard)

```powershell
git clone https://github.com/venkatesh-window/antigenControlMap.git
cd antigenControlMap
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
pytest tests/phase30/ tests/phase32/ tests/phase34/ -v --tb=short
streamlit run app.py
```

Open **Phase 29: Unified Drug Prioritization -> Phase 29 Drug Prioritization Explorer** in the sidebar.

To re-run Phases 28–29 once the external ZIP is placed locally (never relying on hardcoded Windows paths):
```powershell
python -m src.pipeline.phase28.qc_analysis --input-zip <path>/phase27_kaggle_cellgemma_outputs.zip
python -m src.pipeline.phase29.run_phase29 --downloads-zip <path>/phase27_kaggle_cellgemma_outputs.zip
```
Verify SHA-256 on Windows PowerShell:
```powershell
Get-FileHash <path>\phase27_kaggle_cellgemma_outputs.zip -Algorithm SHA256
```
Expected: `B14C8B9AC3D90DE498984187E21407A135690AC0F2CB9E33A26F1E57EF5D4561`.
