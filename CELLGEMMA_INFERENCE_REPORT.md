# CellGemma Inference Report — Phase 14

**Model:** `google/cellgemma-e4b`  
**Pinned Revision:** `6212145e0131d3744171739ea5232afc6aaa7c76`  
**Execution Status:** **`NOT EXECUTED`**  
**Outcome Label:** **`BLOCKED_LOCAL_HARDWARE_AND_NO_B_ALL_DECODER`**  
**Executed Perturbations:** `0 / 12` (70 rows `NOT EXECUTED`, 14 rows `UNSUPPORTED`; total 84 perturbation-antigen rows, all numeric predictions `NaN`)  
**Total Budget:** INR 0 (no paid GPUs or APIs used)

## 1. Live Hugging Face Verification

Direct metadata inspection via the public Hugging Face API (`reports/phase14/phase14_cellgemma_audit.json`, audited `2026-12-19T06:19:17Z`) confirmed:

- Reachable: `true`
- Live SHA matches pinned revision: `true` (`6212145e0131d3744171739ea5232afc6aaa7c76`)
- Access: `gated: false`, `private: false`, `license: apache-2.0`
- Repository files (`sibling_count`): `51`
- Live decoders (`13`): `dong`, `emeraldbay`, `hepg2`, `jurkat`, `k562`, `l1000`, `norman`, `parse`, `rpe1`, `sciplex`, `tahoe`, `tisch`, `vcc`
- **B-ALL-specific decoder available: `false` (0 of 13)**

## 2. Two-Stage Architecture & Memory Requirements

- **Stage 1:** `Gemma4ForCausalLM` predicts ranked residual differential-expression tokens (`+GENE` / `-GENE`) from the official `top_k=1000` Source prompt.
- **Stage 2:** Matched pretrained `ExpressionDecoder` converts ranked tokens into continuous log-scale deltas (mean-global fallback if a target gene is not emitted in Stage 1 — **never** to be conflated with a genuine perturbation-specific residual prediction).
- **Quantization caveat (verified in Phases 10–12):** Full BF16 weights total ~15.46 GB (`15,461,062,740` bytes). Even with 4-bit NF4 quantization, **`6.999 GiB` of `embed_tokens` + per-layer embedding (PLE) tables remain unquantized**, requiring `>= 9.071 GiB` static VRAM and ~`12.2 GiB` peak VRAM with KV cache. Google has not formally benchmarked 4-bit quantized CellGemma accuracy.

## 3. Local Hardware Audit (Why Local Inference Was Safely Blocked)

- **OS:** `Windows-11-10.0.26300-SP0`
- **GPU (via `nvidia-smi`):** `NVIDIA GeForce RTX 3050 6GB Laptop GPU` (`6.0 GiB` total / `5.86 GiB` free VRAM; driver `610.91`)
- **PyTorch:** `2.14.1+cpu` (`torch_cuda_available: false`)
- **Free Disk:** `195.97 GB`
- **Missing ML packages locally:** `transformers`, `accelerate`, `bitsandbytes`, `safetensors`, `huggingface_hub` (`NOT_INSTALLED`)
- **Hardware verdict:** `hardware_ready_for_inference = false` (6.0 GiB VRAM < 9.071 GiB static / ~12.2 GiB peak NF4 requirement, plus CPU-only PyTorch and missing packages). Per strict Phase 14 safety rules, the 15.46 GB model weights were **NOT** downloaded locally.

## 4. Decoder Compatibility Summary

Full table: `reports/phase14/phase14_decoder_compatibility.csv` (13 rows).

| Decoder | Modality | Assay | Training Context | Genes | B-ALL Matched | Note |
| --- | --- | --- | --- | ---: | --- | --- |
| `jurkat` | `crispr_genetic` | `single_cell_perturb_seq` | Jurkat (T-ALL leukemic cell line) | 18,238 | `False` | Closest acute lymphoid CRISPRi decoder, but T-ALL != B-ALL |
| `tahoe` | `small_molecule` | `single_cell_pseudobulk` | Tahoe-100M (102 solid tumor lines; 0 B-ALL) | 19,720 | `False` | Primary drug scRNA decoder; out-of-context for B-ALL |
| `l1000` | `small_molecule` | `bulk_l1000` | LINCS L1000 bulk panel | 11,923 | `False` | Missing `CD276` and `SPPL3`; never mix with scRNA decoders |
| `k562`, `norman`, `hepg2`, `rpe1`, `vcc`, `sciplex`, `emeraldbay`, `parse`, `dong`, `tisch` | various | scRNA | CML, hepatoma, RPE1, hESC, PBMC, solid TME | 14,985–19,860 | `False` | All out-of-context for B-ALL tumor blasts |

## 5. Planned 12-Perturbation Pilot Matrix (84 Rows)

Every planned perturbation spans 7 target antigens (`CD19`, `CD22`, `MS4A1`, `CD79A`, `CD72`, `CD276`, `GPNMB`). File: `reports/phase14/phase14_cellgemma_pilot_predictions.csv`.

| Perturbation ID | Type | Target | Assigned Decoder | ChEMBL ID | Tahoe Catalog | Status |
| --- | --- | --- | --- | --- | --- | --- |
| `CRISPR_KD_NUDT21_jurkat` | `crispr_genetic` | `NUDT21` | `jurkat` (out-of-context) | N/A | N/A | `NOT EXECUTED` |
| `CRISPR_KD_ZNF143_jurkat` | `crispr_genetic` | `ZNF143` | `jurkat` (out-of-context) | N/A | N/A | `NOT EXECUTED` |
| `CRISPR_KD_CUL1_jurkat` | `crispr_genetic` | `CUL1` | `jurkat` (out-of-context) | N/A | N/A | `NOT EXECUTED` |
| `CRISPR_KD_CD81_jurkat` | `crispr_genetic` | `CD81` | `jurkat` (out-of-context) | N/A | N/A | `NOT EXECUTED` |
| `CRISPR_KD_BTK_jurkat` | `crispr_genetic` | `BTK` | `jurkat` (out-of-context) | N/A | N/A | `NOT EXECUTED` |
| `CRISPR_KD_PAX5_jurkat` | `crispr_genetic` | `PAX5` | `jurkat` (out-of-context) | N/A | N/A | `NOT EXECUTED` |
| `CRISPR_KD_EBF1_jurkat` | `crispr_genetic` | `EBF1` | `jurkat` (out-of-context) | N/A | N/A | `NOT EXECUTED` |
| `DRUG_PANOBINOSTAT_tahoe` | `small_molecule` | `PANOBINOSTAT` | `tahoe` (out-of-context) | `CHEMBL483254` | `True` | `NOT EXECUTED` |
| `DRUG_DECITABINE_tahoe` | `small_molecule` | `DECITABINE` | `tahoe` (out-of-context) | `CHEMBL1201129` | `True` | `NOT EXECUTED` |
| `DRUG_AZACITIDINE_tahoe` | `small_molecule` | `AZACITIDINE` | `tahoe` (out-of-context) | `CHEMBL1489` | `True` (`5-Azacytidine` synonym matched) | `NOT EXECUTED` |
| `DRUG_IBRUTINIB_tahoe` | `small_molecule` | `IBRUTINIB` | `NONE_MATCHED` | `CHEMBL1873475` | `False` | `UNSUPPORTED` |
| `DRUG_PEVONEDISTAT_tahoe` | `small_molecule` | `PEVONEDISTAT` | `NONE_MATCHED` | `CHEMBL1231160` | `False` | `UNSUPPORTED` |

*Note:* Synonym auditing in Phase 14 caught and fixed `AZACITIDINE` -> `5-Azacytidine` against Tahoe-100M's 379-drug catalog. `IBRUTINIB` (`PCI-32765`) and `PEVONEDISTAT` (`MLN4924`) are genuinely absent from Tahoe-100M and therefore remain `UNSUPPORTED` rather than forced into an unrelated decoder.

## 6. Continuity With Prior Phases & Exact Free-Cloud Next Steps

- Phase 12 outcome `OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE` (`0/13` prior perturbations executed, `78` NaN rows in `reports/phase12/phase12_predictions.csv`) is preserved unchanged.
- To execute the Phase 14 pilot at **INR 0** without local hardware limits:
  1. Open `notebooks/phase14_cellgemma_pilot.ipynb` in **Google Colab Free (T4 16 GB GPU)** or **Kaggle Notebooks Free (GPU T4 x2)**.
  2. Run the zero-download preflight cell first (checks `mem_get_info` free VRAM, `torch`, `transformers`, tiny NF4 test).
  3. Only if preflight passes, pull pinned revision `6212145e0131d3744171739ea5232afc6aaa7c76` into ephemeral VM storage (never Google Drive quota).
  4. Run Pilot A (`ZNF143` / `jurkat`) and Pilot B (`PANOBINOSTAT` / `tahoe`) first, recording Stage 1 emitted residual tokens vs `mean_global` fallback explicitly.
  5. Export the resulting CSV/JSON bundle and validate against `reports/phase14/phase14_cellgemma_pilot_predictions.csv` before upgrading any Route 1 drug score. Even if cloud inference succeeds, outputs remain **out-of-context** (`jurkat`/`tahoe` != B-ALL) until independently validated in B-ALL assays.
