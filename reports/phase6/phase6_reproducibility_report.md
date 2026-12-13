# Phase 6 Reproducibility & Provenance Report

- **Generated UTC:** 2026-12-13T17:00:29Z
- **Git Commit (pre-commit HEAD):** `873f5ec23fbea9c0c128ccf042510687a98bf5a0`
- **Python / OS:** `3.12.10` / `Windows-11-10.0.26300-SP0`
- **Platform / CUDA / RAM:** `local_cpu_or_workstation` / `False` (None) / `15.64 GB`
- **Random Seed:** `42`
- **Model & Pinned Hub Revision:** `google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76`
- **Required Transformers for Gemma 4:** `>= 5.18.0` (compatible locally: `False`)
- **Zero-Budget Audit:** All datasets and APIs used public free endpoints (NCBI GEO, Figshare DepMap 24Q4, HPA, PubChem, Hugging Face public metadata).
- **Checkpoint Verification:** All Phase 6 stages recorded with SHA-256 checksums under `CheckpointManager` (`phase6`).
- **Rejected / Excluded Raw Data:** `GSE169152` rejected (`11853/12000` malformed locale decimals); `GSE229617` (`722 MB`) excluded under `550 MB` limit.
