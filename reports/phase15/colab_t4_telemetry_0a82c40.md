# Archived Colab T4 Telemetry (Commit `0a82c40`)

- **Source commit:** `0a82c40` (`notebooks/phase15_colab_cellgemma_pilot.ipynb`, 193 cells, 66 with outputs)
- **Origin head at sync:** `c0b7b450b4fab73f146fae00b9ff42bb9b124652` (fast-forwarded `aad7e78..c0b7b45`; commits `97e9adf`, `87fdd19`, `0a82c40`, `c0b7b45` preserved in Git history)
- **Machine-readable archive:** `reports/phase15/colab_t4_telemetry_0a82c40.json` (27 selected cells verbatim)

## Scientific Scope Notice

This telemetry documents **technical hardware loading and numerical compatibility** on Google Colab Free Tesla T4 (`SM 7.5`) only. The smoke generation used a generic non-official prompt (`"Explain gene expression in a cell."`) and **does not** constitute official CellGemma perturbation prompt execution, B-ALL validation, CD19 restoration, or clinical evidence.

## Verified Metrics Extracted Verbatim

| Field | Recorded Value | Source Cell in `0a82c40` |
|---|---|---|
| Model ID | `google/cellgemma-e4b` | Cell 138 |
| Model revision | `6212145e0131d3744171739ea5232afc6aaa7c76` | Cell 134, 138 |
| Architecture | `gemma4_text` / `Gemma4ForCausalLM` (42 layers, hidden 2560, vocab 282240) | Cell 150 |
| Hardware | `Tesla T4` (`SM 7.5`, `14.56` GB total VRAM) | Cell 132, 138 |
| Software stack | `PyTorch 2.14.1+cu130`, `Transformers 5.24.1`, `BitsAndBytes 0.51.0` | Cell 132 |
| Precision / device map | `4bit_nf4_fp16`, `{'': 0}` | Cell 138 |
| Pre-load free VRAM | `14.46` GB | Cell 132, 138 |
| Post-load free VRAM | `5.43` GB | Cell 138 |
| VRAM consumed | `9.03` GB (`allocated=8.91` GB, `reserved=9.02` GB) | Cell 138 |
| Model load duration | `289.06` s (`download_duration_seconds: None` — unsplit download+load) | Cell 138 |
| Unpatched forward pass | Shape `(1, 7, 282240)`, `torch.float16`, `All values finite: False`, `NaN count: 1975680`, `Inf count: 0` | Cell 140 |
| Layer dtype inspection | `Gemma4TextMLP` gate/down/per-layer projections all `torch.float16` | Cell 141 |
| Hardware workaround step 1 | FP32 `gate * up` and `down_proj` across 42 `mlp` layers | Cell 142 |
| Hardware workaround step 2 | `per_layer_projection.compute_dtype = torch.float32` across 42 layers | Cell 143 |
| Intermediate crash before cast | `RuntimeError: expected mat1 and mat2 to have the same dtype, but got: float != c10::Half` | Cell 144 |
| Hardware workaround step 3 | Cast `lm_head` input to `self.weight.dtype` (`torch.float16`) | Cell 146 |
| Patched forward pass | Shape `(1, 7, 282240)`, `torch.float16`, `All values finite: True`, `NaN count: 0`, `Inf count: 0` | Cell 147 |
| Generic smoke generation | 18 tokens: `Explain gene expression in a cell. -MT-CYB -MT-ND5 -MT-ND4 -MT-CO1 -MT-ATP6` | Cell 148 |
| Session 2 missing artifacts | `decoders/jurkat` and `decoders/tahoe` absent in `/content/hf_models_cache` | Cell 185, 186 |
| Session 2 residual VRAM note | After `del`, `Allocated: 8.92 GiB`, `Reserved: 8.96 GiB`, `Free: 5.47 GiB` (lingering reference) | Cell 162 |

## Note on Commit `c0b7b45`

Commit `c0b7b45` (204 cells, 0 outputs) was saved after clearing outputs in Colab; `0a82c40` remains permanently accessible in Git history and is archived verbatim alongside this summary.
