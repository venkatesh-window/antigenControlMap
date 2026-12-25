# Phase 35 — Executive Summary

**Repository:** `antigenControlMap` (`main`, base commit `78f0cc5ac3d86d5ac8eee60ce2e87fa868ec87f4`)  
**Date (UTC):** `2026-12-25`  
**Scope:** Official normal-tissue safety expansion (`CD33`, `CD38`, `GPNMB`), isolated DepMap 24Q4 copy-number table, `GSE302493` `np.fromstring` reproducibility validation, GitHub Release preparation (NOT published automatically), fresh-clone guide, and Git finalization of Phases 33–35. **Zero Phase 29 scores modified; zero GitHub Release assets published.**

---

## Key Completed Tasks

1. **Phase 33 & 34 Audit Review:** Verified `reports/phase33/phase33_audit_manifest.json` (`6/6`), `reports/phase34/phase34_manifest.json` (`9/9`), `reports/phase29/phase29_provenance_report.json` (`19/19`), and `reports/phase30/phase30_submission_manifest.json` (`63/63`). Preserved all historical audit reports untouched.
2. **Official Safety Evidence (`GTEx v8` & `HPA`, live HTTP 200):**
   - `GTEx v8` (`gtex_v8` / `GENCODE v26` / `GRCh38.p12`): `162` rows (`54` tissues x `3` genes). `CD33`: `1/51` non-lymphoid `>= 10 TPM` (`Lung=12.390`, `Whole_Blood=20.319`); `CD38`: `0/51 >= 10 TPM` (`max=7.286`, `Whole_Blood=3.199`); `GPNMB`: **`36/51 >= 10 TPM`** (`max=316.157` in `Cervix_Ectocervix`, matching Phase 14 identically).
   - `Human Protein Atlas` JSON API: `10` tissue/blood-specific `nTPM` rows. **`CD33` highlights myeloid lineage exposure** (`myeloid DC=213.7`, `classical monocyte=166.7`, `bone marrow=30.6`, `IHC Enhanced`, `Plasma membrane; Cytosol`); `CD38` (`lymphoid tissue=58.9`, `NK-cell=18.3`, `IHC Enhanced`, `Plasma membrane`); `GPNMB` (`Low tissue specificity`, `IHC=MISSING_NOT_REPORTED`, `Subcell=MISSING_NOT_REPORTED`).
3. **Isolated DepMap 24Q4 CN Table (`33` B-ALL lines, `220` lymphoid, `1,607` all):** `CD33` (median `2.0`, `0` del, `0` het, `4` gain), `CD38` (`2.0`, `0` del, `3` het, `7` gain), `GPNMB` (`2.0`, `0` del, `6` het, `8` gain), all `0` damaging mutations. Kept strictly separate from normal-tissue expression.
4. **`GSE302493` Optimization Reproducibility Verified:** Re-ran `src/pipeline/phase34/gse302493_abseq_prep.py` (`np.fromstring`, `4m29s` vs `pandas` C-engine `3m21s`) from raw archives -> exact **`42,999` cells**, `14` rows, `51` `pAbO` tags, `max_diff = 0.0` across all metrics and Spearman `rho` (solely 2 last-digit float32 p-value shifts `1.0e-35` and `1.0e-45`). Strictly `UNPERTURBED_BASELINE_PDX`.
5. **Release Preparation (NOT Published):** Verified `phase27_kaggle_cellgemma_outputs.zip` (`29,457` B, `CRC_BAD=None`, `4/4` internal manifest hashes verified, `0` weights, `0` secrets). Draft release notes and exact `gh release create` command saved in [phase35_release_preparation.md](phase35_release_preparation.md).
6. **Regression Validation:** `tests/phase35/` (`3 passed in 0.52s`); full suite (`163 passed`, `1` sleep-interrupted `AppTest` timeout in `tests/test_phase14_platform.py`, subsequently passed `1 passed in 10.44s` -> all **`164/164`** tests verified passing). Phase 29 scores/counts completely unchanged.

See [phase35_manifest.json](phase35_manifest.json) for SHA-256 digests.
