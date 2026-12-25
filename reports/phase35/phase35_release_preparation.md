# Phase 35 — CellGemma Stage 1 GitHub Release Preparation

**Status:** **PREPARED — NOT PUBLISHED** (explicit user approval required before running `gh release create`).

---

## 1. Archive Integrity Verification (Re-Verified Live in Phase 35)

| Property | Verified Value |
| --- | --- |
| Local archive path | `C:\Users\gsven\Downloads\phase27_kaggle_cellgemma_outputs.zip` |
| Exact file size | **`29,457` bytes** (`28.8 KiB`) |
| Archive SHA-256 | `b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561` |
| ZIP CRC check (`ZipFile.testzip()`) | **`None` (`0` corrupted members)** |
| Internal manifest verification | **`4 / 4` verified** (`EXECUTED_STAGE1_ALL_17_OUT_OF_CONTEXT_DECODER`, `google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76`) |
| Model weights included | **NO** (`0` `.safetensors`/`.bin`/`.pt` files) |
| Credentials / secrets / private data | **NONE** (`hf_` matches are strictly `/kaggle/tmp/hf_models_cache` and `hf_device_map_present`) |

### Internal File Hashes (`5` Members)

| Member | Bytes | CRC-32 | SHA-256 |
| --- | ---: | --- | --- |
| `phase27_input_prompts_sha256.json` | `9,485` | `0x3f85edd8` | `844efdbe0bbe44d26b4c7ab7ca64aa4bc29caa6afd31b8f1a51ef2c5cac6a787` |
| `phase27_kaggle_execution.log` | `3,715` | `0x000eb224` | `a76d5a66b793ede50dd0859fb828b511f1c2272792c7043002ce1b647e3cbb7a` |
| `phase27_kaggle_run_status.json` | `9,547` | `0x278a86c8` | `05dad156518968a87830e23f0a486a8fcde9eefd630abd20c5479d1c0e233343` |
| `phase27_outputs_manifest.json` | `915` | `0xf2ac1df2` | `079b1d0b411d13cdfd7dbefc38b5d18387ad6fbc623b7d74438d1b400a2626eb` |
| `phase27_stage1_outputs.jsonl` | `70,393` | `0x4913dca7` | `a8e10fc01df982afc6307f0501506688046cb00eb7423566e18000ac26e1afb0` |

---

## 2. Draft Release Notes (Copy-Ready)

> **Title:** `Phase 27 CellGemma Stage 1 Outputs (Immutable Technical Archive)`  
> **Tag:** `v1.0-phase27-stage1`  
> **Asset:** `phase27_kaggle_cellgemma_outputs.zip` (`29,457` B, SHA-256 `b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561`)
>
> Immutable Kaggle `GPU T4 x2` (`single_best_gpu`, GPU `1`, `4-bit NF4 FP16`) Stage 1 technical execution outputs for all `17` `CROPseq_NALM6_noNK` targets (`google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76`).
>
> **Important Scientific Boundary:** `0/13` official CellGemma `ExpressionDecoder` checkpoints match B-ALL. Phase 28 QC flagged all `17/17` outputs as `PASS_WITH_QC_FLAGS` (`11/17` potentially truncated, `6/17` zero-DOWN early stops, `113` dropped signed tokens, `CD19 = 0/17`). These are **out-of-context technical token emissions** (`cellgemma_weight = 0.0` in Phase 29) — **NOT** biological predictions, **NOT** proof of antigen restoration, and contain **zero** model weights or credentials.

---

## 3. Manual Upload Instructions (Do NOT Run Automatically)

```powershell
# Authenticate once if needed: gh auth login
gh release create v1.0-phase27-stage1 `
  "C:\Users\gsven\Downloads\phase27_kaggle_cellgemma_outputs.zip" `
  --repo venkatesh-window/antigenControlMap `
  --title "Phase 27 CellGemma Stage 1 Outputs (Immutable Technical Archive)" `
  --notes "Immutable technical Stage 1 archive (SHA-256: b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561). 0/13 B-ALL decoders; cellgemma_weight=0.0; no weights or secrets."
```

Or via GitHub web UI: **Releases -> Draft a new release -> Tag `v1.0-phase27-stage1` -> Attach `phase27_kaggle_cellgemma_outputs.zip` -> Publish release**.
