# Phase 12 CellGemma Cloud Execution & Recovery Report

- **Generated UTC:** 2026-12-17T09:04:16Z
- **Detected Platform:** `local_cpu_or_workstation` (`GPU=None` | `Total VRAM=None` | `Free VRAM=None`)
- **Phase 11 Status Found in Git/Files:** `False` (Phase 11 (evidence ledger / reproducibility report) is NOT present in Git history or repository files; verified baseline is Phase 10 commit HEAD.)
- **Model & Pinned Revision:** `google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76`
- **Preflight Verdict (Zero Weight Download):** `BLOCKED_LOCAL_CPU_NO_GPU` (`preflight_feasible=False`)
- **Weights Downloaded / Loaded:** `False` / `False`
- **Download / Load Timings (s):** `download=None` | `load=None`
- **Pilot A (`CRISPR_KD_ZNF143_jurkat`, out-of-context T-ALL):** `CD19=skipped_hardware` (Source rank `#325`)
- **Pilot B (`DRUG_Panobinostat_tahoe`, out-of-context solid tumor):** `CD19=skipped_hardware` (Source rank `#356`)
- **7-Criterion Pilot GO/NO-GO Gate:** `NO_GO_STOP_AT_PILOT` (`passed=False`)
- **Executed Perturbations:** `0 / 13` (`genuine_residual=0`, `mean_global_fallback=0`)
- **Final Phase 12 Decision:** `OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE`
- **Decision Evidence:** No compatible free cloud GPU attached on this runtime (BLOCKED_LOCAL_CPU_NO_GPU): No CUDA GPU detected.; transformers package is not installed (requires >=5.18.0 for gemma4_text).. Preserving existing offline results at INR 0.
