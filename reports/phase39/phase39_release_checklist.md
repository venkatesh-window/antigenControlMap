# Phase 39 — Release Checklist: Phase 27 Stage 1 Archive (`v1.0-phase27-stage1`)

**Release Status:** **`PREPARED — NOT PUBLISHED`** (explicit user approval required before publishing).

## Verified Archive Integrity (Re-Checked Live in Phase 39)

| Check | Expected | Verified Value | Status |
| --- | --- | --- | :---: |
| File path | External archive (outside Git) | `C:\Users\gsven\Downloads\phase27_kaggle_cellgemma_outputs.zip` | **PASS** |
| Exact size | `29,457` bytes | **`29,457` bytes** | **PASS** |
| Archive SHA-256 | `b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561` | **`b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561`** | **PASS** |
| ZIP CRC integrity | `None` | **`None`** | **PASS** |
| Internal manifest | `4` files (`google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76`) | **`4/4` files listed & present** (`EXECUTED_STAGE1_ALL_17_OUT_OF_CONTEXT_DECODER`) | **PASS** |
| Model weights | `0` `.safetensors`/`.bin`/`.pt`/`.pth` | **`0`** | **PASS** |
| Scientific disclaimer | Explicitly states `0/13` B-ALL decoders, `cellgemma_weight = 0.0` | Ready in release notes | **PASS** |
| Publication gate | Explicit user approval | **PENDING (do NOT run `gh release create` automatically)** | **HELD** |

## Pre-Publication Checklist for Maintainer
- [x] Verify archive bytes, SHA-256, CRC, and `0` weights/secrets.
- [x] Verify all `11` historical repository manifests (`193/193` entries OK).
- [x] Verify Phase 29 counts (`296/285/11/0/2/224/70`) and scores (`0.355`, `0.355`, `0.120`, `w=0.0`).
- [ ] Optional: manual visual check in local Chrome (`streamlit run app.py`) if presenting live.
- [ ] Obtain explicit user approval, then run the `gh release create v1.0-phase27-stage1 ...` command documented in [phase35_release_preparation.md](../phase35/phase35_release_preparation.md).
