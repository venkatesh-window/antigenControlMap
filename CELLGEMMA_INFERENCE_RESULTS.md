# CellGemma Inference Results — Phase 15

**Execution Status:** **`NOT EXECUTED`**  
**Local Preflight Verdict:** **`BLOCKED_LOCAL_CPU_TORCH_AND_LOW_VRAM_GPU`**  
**Weights Downloaded:** **`false` (0 bytes)**  
**Model Loaded:** **`false`**  
**Pilots Executed:** **`0 / 2`** (`14` perturbation-antigen rows, **`0` non-null predictions**, all numeric fields `NaN`)  
**Total Budget:** INR 0

## 1. Local Preflight Audit Log (Actual Executed Output)

Source: `reports/phase15/phase15_local_preflight_log.json`, `reports/phase15/phase15_environment_info.json`.

- **Host OS / Python:** `Windows-11-10.0.26300-SP0` | Python `3.12.10` | `12` CPUs | `15.64 GiB` RAM (`~196 GB` free disk).
- **Physical GPU (`nvidia-smi`):** `NVIDIA GeForce RTX 3050 6GB Laptop GPU` (`6.0 GiB` total / `5.86 GiB` free VRAM, `compute_cap = 8.6`).
- **Exact Blockers Triggering Safe Abort:**
  1. PyTorch CUDA unavailable (`torch = 2.14.1+cpu`).
  2. Physical GPU VRAM (`6.0 GiB`) < `9.071 GiB` static / `~12.2 GiB` peak 4-bit NF4 requirement.
  3. `transformers` (`>= 5.18.0` required for `gemma4_text`) is not installed locally.
  4. Missing ML packages: `accelerate`, `bitsandbytes`, `safetensors`, `huggingface_hub`.
- **Why Cloud Was Not Run Automatically Here:** This agent session runs on the local Windows workstation and has no access to the user's Google Colab or Kaggle accounts. Zero fake, random, or simulated outputs were substituted.

## 2. Planned Pilot Matrix (Preserved as `NOT EXECUTED` / `NaN`)

Source: `reports/phase15/phase15_pilot_predictions.csv`, `reports/phase15/phase15_inference_manifest.json`.

| Pilot | Perturbation ID | Type | Target | Decoder | Context Match | B-ALL Valid? | Rows | Non-Null | Status |
| --- | --- | --- | --- | --- | --- | --- | ---: | ---: | --- |
| **Pilot A** | `CRISPR_KD_ZNF143_jurkat` | `crispr_genetic` | `ZNF143` | `jurkat` (T-ALL) | `OUT_OF_CONTEXT_T_ALL_VS_B_ALL` | **`False`** | 7 | 0 | `NOT EXECUTED` |
| **Pilot B** | `DRUG_Panobinostat_tahoe` | `small_molecule` | `PANOBINOSTAT` (`CHEMBL483254`) | `tahoe` (solid tumors) | `OUT_OF_CONTEXT_SOLID_VS_B_ALL` | **`False`** | 7 | 0 | `NOT EXECUTED` |

Each pilot evaluates `CD19`, `CD22`, `MS4A1`, `CD79A`, `CD72`, `CD276`, and `GPNMB` against `GSE153670_PreCART19_BM_RAW` (where `CD19` naturally ranks `#325` `jurkat` / `#356` `tahoe`).

## 3. Reproducible Free-Cloud Notebooks & Turnkey Ingestion

Both notebooks fix the defects identified in `notebooks/phase14_cellgemma_pilot.ipynb` (`dtype=torch.float16`, proper `kg_sentences.json` + `decoders/{jurkat,tahoe}` loading, zero-download preflight abort log, genuine `run_phase9_cellgemma_inference` execution across seeds `[42, 123, 2026]`, Stage 1 vs `mean_global` fallback tracking, ZIP export):

- **Google Colab Free (`T4 15 GiB`):** `notebooks/phase15_colab_cellgemma_pilot.ipynb`
- **Kaggle Notebooks Free (`GPU T4 x2`, `/tmp` cache):** `notebooks/phase15_kaggle_cellgemma_pilot.ipynb`

After downloading `phase15_cloud_bundle.zip` from Colab/Kaggle, validate and ingest locally with:

```powershell
python -m src.cellgemma.phase15_preflight --ingest-bundle phase15_cloud_bundle.zip
```

The ingestion validator (`ingest_phase15_cloud_bundle`) rejects wrong model revisions, non-finite values, duplicate records, `mean_global_fallback_used=True` mislabeled as `genuine_stage1_residual_prediction`, and forces `b_all_decoder_match = False` for all 13 out-of-context decoders.
