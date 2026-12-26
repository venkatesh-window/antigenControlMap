# Phase 42 — Scientific Limitations & Qualifications

1. **No prospective wet-lab validation:** `Panobinostat -> CD22` (`0.355`) and `Panobinostat -> MS4A1` (`0.355`) are computational RNA-anchored hypotheses (`NOT_EXPERIMENTALLY_MEASURED` at the cell surface; `CAR-T` efficacy `NOT_PERFORMED`).
2. **No `HIGH`-confidence candidates:** `HIGH = 0` intentionally reflects the absence of post-treatment surface-protein and functional proof.
3. **Single-line signal & Welch sensitivity:** `GSE78234` `Panobinostat` effects occur in `KOPN-8` only (`REH`/`SEM` non-significant); `CD22` paired BH `0.0300` vs **Welch BH `0.1760`**.
4. **RNA != surface protein != CAR-T killing:** `MENDELEY_X6KKJP7XYV` and `GSE302493` illustrate RNA-surface decoupling; `CCLE_PROTEOMICS_2020` measures total lysate, not cell surface.
5. **CellGemma out-of-context technical status:** `0/13` official `google/cellgemma-e4b` decoders match B-ALL; Phase 27 Stage 1 outputs carry `17/17` Phase 28 QC flags (`11/17` truncated, `6/17` early stops, `113` dropped signed tokens, `CD19 = 0/17`) and retain `cellgemma_weight = 0.0`.
6. **Baseline-positive models:** `KOPN-8`, `NALM6`, `REH`, and `SEM` express baseline `CD19`; true *restoration* from antigen-negative relapse requires engineered antigen-low clones or relapsed patient blasts.
7. **Safety-atlas boundaries:** Normal-tissue `GTEx v8` (`TPM`) / `HPA` (`nTPM`) / IHC do **not** prove clinical toxicity (`clinical_toxicity_proven = False`). `GPNMB` HPA IHC/subcellular fields are `MISSING_NOT_REPORTED` (not zero). `DepMap 24Q4 CN` reflects unperturbed cell lines (`combined_with_normal_tissue_expression = False`).
8. **ChEMBL scope:** Biochemical potency reflects primary drug targets (e.g., HDAC), not direct binding to `CD22` or `MS4A1`.
9. **`GSE214319` scope:** Public `dexamethasone` (`n=2 vs 2`, dispersion-limited) exploratory reproduction validates the Phase 38 PyDESeq2 software only — **not** `Panobinostat`.
10. **Automated QA scope:** Streamlit verification used headless `AppTest` (plus clean venv install check); live Chrome visual screenshots remain pending local remote-debugging enablement.
