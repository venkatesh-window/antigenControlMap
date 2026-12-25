# CellGemma Inference Results — Authoritative Status (Phases 27–29)

**Latest Authoritative Commit:** `68b8609441917a87f35a4b432dcf8568217f80ca`  
**Stage 1 Cloud Execution Status:** **`EXECUTED_STAGE1_VERIFIED_OUT_OF_CONTEXT_DECODER` (`17/17` `CROPseq_NALM6_noNK` targets)**  
**B-ALL Decoder Match:** **`0 / 13` official/community checkpoints**  
**Phase 29 Scoring Weight:** **`cellgemma_weight = 0.0`**  
**Biological Validation Status:** **`NOT VALIDATED` (technical token emissions only)**

## 1. Current Authoritative Execution Summary (Phase 27 Kaggle Run + Phase 28 QC)

Genuine CellGemma Stage 1 GPU inference **was executed** in Phase 27 on Kaggle Notebooks Free (`GPU T4 x2`, `single_best_gpu`, all `623` modules on GPU `1`, `0.0 GiB` on GPU `0`, peak VRAM `10.41–10.42 GiB`, `4-bit NF4 FP16`, model `google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76`).

- **Source artifact (external, immutable):** `phase27_kaggle_cellgemma_outputs.zip` (`29,457` B, SHA-256 `b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561`, `4/4` internal manifest entries verified, `17/17` prompt hashes matched).
- **Safeguards verified:** `condition_used = 'CROPseq_NALM6_noNK'`, `nk_coculture_cells_included = 0`, `b_all_decoder_matched = False`, `0` NaN/Inf logits across `17/17` targets.
- **Phase 28 QC results ([reports/phase28/phase28_qc_report.md](reports/phase28/phase28_qc_report.md)):**
  - Overall QC tier: **`17/17` `PASS_WITH_QC_FLAGS`** (`0` `FAIL_INTEGRITY`).
  - Potentially truncated (`generated_token_count == max_new_tokens`): **`11/17`** (`1` Gate 1 `JAK1` at `256/256`; `10` Gate 2 targets at `512/512`).
  - Early stops with `0` DOWN tokens: **`6/17`** (`CASP8`, `CHD7`, `CMIP`, `HMG20A`, `RAPGEF6`, `STAT1`).
  - Raw-vs-parsed vocabulary discrepancies: **`113` dropped signed tokens** (`112` valid in `tokenizer.json` and `kg_sentences.json` but outside the `21,501`-gene NALM6 matrix; `1` token `-Y` in `KIAA0922` absent from all checked local vocabularies).
  - Duplicate symbols preserved verbatim: **`39` rows** (`39` excess UP, `2` excess DOWN).
  - Within-target UP/DOWN self-overlaps: **`2`** (`KLF16:TCL1A`, `ZC3H11A:HLA-DRA`).
  - **`CD19` technical emissions: `0/17`** (ranks `#1767` tok-matched / `#1833` all-21,501, outside official `top_k=1000`).
- **Phase 29 integration ([reports/phase29/phase29_integration_report.md](reports/phase29/phase29_integration_report.md)):** Because `0/13` official `ExpressionDecoder` checkpoints match B-ALL, Stage 1 tokens are strictly non-scoring technical annotations (`cellgemma_weight = 0.0`). They are **not** biological predictions and **not** evidence of surface-antigen restoration.

*(Note: `reports/phase27/stage_e_cellgemma_status.json` intentionally retains its pre-Kaggle historical value `NOT_EXECUTED` as an immutable Phase 27 Stage E record.)*

---

## 2. Historical Snapshot — Phase 15 (Superseded by Phase 27–28 Stage 1 Execution)

> **Historical note:** The Phase 15 local-workstation status below predates the Kaggle `GPU T4 x2` Phase 27 run and is preserved strictly for audit traceability.

- **Phase 15 Local Status:** `NOT EXECUTED` (`BLOCKED_LOCAL_CPU_TORCH_AND_LOW_VRAM_GPU`; local `NVIDIA GeForce RTX 3050 6GB Laptop GPU`, `torch 2.14.1+cpu`, `< 9.071 GiB` 4-bit NF4 static requirement).
- **Phase 15 Planned Out-of-Context Pilots (never executed under Phase 15):**
  - Pilot A: `CRISPR_KD_ZNF143_jurkat` (`jurkat`, T-ALL, `b_all_decoder_match = False`)
  - Pilot B: `DRUG_Panobinostat_tahoe` (`tahoe`, solid tumors, `b_all_decoder_match = False`)
- Archived notebooks remain intact under `notebooks/phase15_colab_cellgemma_pilot.ipynb` and `notebooks/phase15_kaggle_cellgemma_pilot.ipynb`. The executed end-to-end Stage 1 workflow uses `notebooks/phase27_kaggle_cellgemma_end_to_end.ipynb` and `kaggle_stage1_bundle.zip`.
