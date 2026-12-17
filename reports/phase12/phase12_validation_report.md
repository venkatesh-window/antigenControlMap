# Phase 12 Prediction Integrity & Context-Compatibility Validation Report

- **Generated UTC:** 2026-12-17T09:04:15Z
- **Model & Pinned Revision Checked:** `google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76`
- **Executed Perturbations Found:** `0 / 13`

## 1. Structural & Data-Integrity Audit

| Check | Passed | Note |
| --- | --- | --- |
| Model & decoder revision verification | `True` | Pinned revision `6212145e0131d3744171739ea5232afc6aaa7c76` |
| Perturbation & 6-antigen identity verification | `True` | 13 planned tasks x 6 target antigens |
| Valid execution statuses | `True` | Strict Phase 6-12 enum |
| Zero duplicate `(perturbation_id, target_antigen)` | `True` | Verified priority deduplication |
| All executed predictions finite | `True` | Zero NaN/Inf allowed inside `executed` rows |
| Unavailable outputs kept strictly `NaN` | `True` | Never coerced to zero |

## 2. Scientific Context-Comparability & Independent B-ALL Validation Boundary

- **B-ALL Decoder Availability:** `False`. Nearest upstream decoders are `jurkat` (T-ALL CRISPRi) and `tahoe` (solid-tumor small molecules).
- **Cross-Context Rule:** Direction agreement in unrelated cell types (T-ALL or solid tumor lines) does **NOT** establish independent B-ALL validation, nor does RNA expression establish cell-surface CD19 restoration.
- **Current Cloud Validation Status:** `not_executed` (`0` genuine cloud predictions exist; all paired validation correlation/error metrics remain `NaN`).
