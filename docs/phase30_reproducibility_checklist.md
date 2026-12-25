# Phase 30 — Reproducibility Checklist

**Verified Authoritative Commit:** `68b8609441917a87f35a4b432dcf8568217f80ca` (`main` == `origin/main`)  
**Submission Manifest:** [reports/phase30/phase30_submission_manifest.json](../reports/phase30/phase30_submission_manifest.json)

---

## 1. Python Environment & Dependencies

- **Verified local environment:** Windows 11 (`10.0.26300`), PowerShell 5.1, Python `3.12.10`, CPU-only.
- **Core versions verified:** `pydeseq2 0.7.0`, `pandas 3.0.5`, `numpy 2.5.2`, `scipy 1.18.1`, `matplotlib 3.11.2`, `streamlit 1.68.0`, `pytest 9.1.1`.
- **Base dependency file:** `requirements.txt` (includes `pydeseq2>=0.7.0,<1.0.0`).
- **Optional PyTorch note:** `torch` (`2.14.1` locally) is intentionally commented as optional in `requirements.txt` — required only for the Phase 25 Stage 2 PyTorch POC or cloud GPU notebooks (`requirements-cloud.txt`).
- **Cloud execution environment recorded inside Phase 27 ZIP:** Kaggle `GPU T4 x2`, `torch 2.11.0+cu130`, `transformers 5.24.1`, `bitsandbytes 0.51.0`, `accelerate 1.15.0`, `safetensors 0.8.0`, `huggingface_hub 1.33.0`.

## 2. Phase 27–29 Input Breakdown (`40` Hashed Phase 29 Inputs)

| Category | Count | Details |
| --- | ---: | --- |
| **Tracked in Git** | **`31 / 40`** | Phase 21/26/27/28 reports, Phase 14/18/19 CSVs, Phase 5 CN summary, registries |
| **Gitignored inside `data/`** | **`8 / 40`** | `~49.6 MB` total (listed verbatim below) |
| **External (outside repository)** | **`1 / 40`** | `phase27_kaggle_cellgemma_outputs.zip` (`29,457` B; NOT copied or moved into repo) |

### External Phase 27 Kaggle Output ZIP (Immutable, Not Copied)
- **Original local path:** `C:\Users\gsven\Downloads\phase27_kaggle_cellgemma_outputs.zip`
- **Size:** `29,457` bytes
- **SHA-256:** `b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561`
- **Internal manifest:** `4/4` entries verified (`outputs_jsonl_sha256 = a8e10fc01df982afc6307f0501506688046cb00eb7423566e18000ac26e1afb0`).
- **Recommendation for reviewers:** Attach this tiny `29.5 KB` archive to a GitHub Release so fresh clones can supply it via `--input-zip` / `--downloads-zip`.

### Eight Gitignored `data/` Inputs Required to Re-Execute Phase 29
1. `data/processed/phase27/gse214319_gene_mapping.csv` (`3,034,408` B)
2. `data/processed/protein/PXD016800/pxd016800_surfaceome_log2.parquet` (`705,772` B)
3. `data/processed/protein/PXD016800/pxd016800_sample_metadata.csv` (`3,061` B)
4. `data/raw/geo/phase6/GSE302493_Matrix_all_samples.csv.gz` (`12,260,336` B — existence/hash check only; unprocessed in Phase 29)
5. `data/processed/protein/CCLE_PROTEOMICS_2020/ccle_total_protein_normalized.parquet` (`33,579,505` B — total lysate only, NOT surface protein)
6. `data/processed/protein/CCLE_PROTEOMICS_2020/ccle_protein_sample_metadata.csv` (`23,436` B)
7. `data/processed/protein/HPA_ANTIGEN_PANEL_P5/hpa_20gene_expanded_evidence.csv` (`5,742` B)
8. `data/processed/perturbation/GSE190841/GSE190841_cd19_apa_events.csv` (`613` B — `0` data rows)

## 3. Exact CLI Commands & Input Options

```powershell
# Phase 27 full pipeline (requires downloaded raw data & cached/public APIs)
python -m src.pipeline.phase27_pipeline

# Phase 28 read-only QC on Stage 1 Kaggle outputs
python -m src.pipeline.phase28.qc_analysis `
  --input-zip "C:\path\to\phase27_kaggle_cellgemma_outputs.zip" `
  --reports-dir "reports/phase28"

# Phase 29 CPU-only evidence integration
python -m src.pipeline.phase29.run_phase29 `
  --downloads-zip "C:\path\to\phase27_kaggle_cellgemma_outputs.zip" `
  --reports-dir "reports/phase29"

# Verification tests
pytest tests/phase30/ -v --tb=short
pytest -q
```

- **Phase 28 CLI flags (`src/pipeline/phase28/qc_analysis.py`):** `--input-zip`, `--reports-dir`.
- **Phase 29 CLI flags (`src/pipeline/phase29/run_phase29.py`):** `--downloads-zip`, `--reports-dir`.

## 4. Windows Path & Fresh-Clone Limitations

- **Hardcoded Windows default paths:** `src/pipeline/phase28/qc_analysis.py` (`DEFAULT_INPUT_ZIP`) and `src/pipeline/phase29/inventory.py` (`DEFAULT_DOWNLOADS_ZIP`) default to `C:\Users\gsven\Downloads\phase27_kaggle_cellgemma_outputs.zip`. On Linux/macOS or another user account, always pass `--input-zip` / `--downloads-zip` explicitly.
- **Provenance JSON paths:** `reports/phase28/phase28_provenance_report.json` and `reports/phase29/phase29_provenance_report.json` store the originating Windows absolute paths for exact historical traceability (preserved untouched).
- **What works on a fresh Git clone with zero extra downloads:** Inspecting all committed reports, CSVs, JSON manifests, 18 authoritative figures (Phases 27–29), `kaggle_stage1_bundle.zip`, and running read-only deliverable verification tests (provided optional external-ZIP checks handle absence gracefully).
- **What requires extra local inputs on a fresh clone:**
  - Re-running **Phase 28** requires `phase27_kaggle_cellgemma_outputs.zip` (plus optional local `nalm6_noNK_pseudobulk_cache.npz`, `tokenizer.json`, `kg_sentences.json` for full vocabulary drop classification; Phase 28 reports missing vocabs explicitly rather than fabricating).
  - Re-running **Phase 29** requires both `phase27_kaggle_cellgemma_outputs.zip` and the `8` gitignored `data/` inputs listed above.
  - Re-running **Phases 24–26** requires `data/raw/cropseq_nalm6.rds` (`867.07 MiB`, free Synapse `syn53165493`; `*.rds` is explicitly gitignored).
  - Re-running **Phase 27 Stage 1 GPU inference** requires free Kaggle/Colab GPU (`notebooks/phase27_kaggle_cellgemma_end_to_end.ipynb` + tracked `kaggle_stage1_bundle.zip`).
