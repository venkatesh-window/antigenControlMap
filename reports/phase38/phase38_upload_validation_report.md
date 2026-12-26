# Phase 38 — Interactive Upload Validation Report

Implementation: [upload_workflow.py](file:///c:/Users/gsven/antigenControlMap/src/pipeline/phase38/upload_workflow.py).

## 8-Step Controlled Workflow
1. **Upload:** Accepts `.csv`, `.tsv`, `.txt` matching the `8` exact allowed basenames (`st.file_uploader`).
2. **Stage & Preview:** Copies uploaded bytes to an isolated temporary folder (`antigen_p38_stage_*`); previews top 5 rows per table. Never touches raw repository datasets.
3. **Validate Schema:** Runs Phase 37 schema/FK/PK/range validation (if Phase 37 files present) and Phase 38 raw-count/metadata/design validation (if bulk RNA-seq pair present).
4. **Verify Checksums:** Verifies SHA-256 digests against `sha256sums.txt` when supplied; rejects mismatches immediately.
5. **Display Errors & Warnings:** Lists blocking validation errors and non-blocking warnings before allowing progression.
6. **Confirm Provenance:** Defaults to **`UNSELECTED`** (`provenance_auto_assigned = False`); requires explicit selection of `REAL_EXPERIMENTAL_DATA` or `SYNTHETIC_TEST_FIXTURE` **plus** an explicit confirmation checkbox.
7. **Execute After Confirmation Only:** `execute_confirmed_upload_analysis()` refuses to run unless `valid_for_analysis == True`, `explicit_user_confirmation == True`, and `provenance_class` is valid.
8. **Generate Reports & Unpooled Comparison:** Writes Phase 37 and/or Phase 38 outputs into separate subdirectories plus `independent_evidence_comparison.csv` keeping all 5 modalities (`A_BULK_RNASEQ_DESEQ2`, `B_RTQPCR`, `C_SURFACE_FLOW`, `D_CELL_HEALTH`, `E_CART_FUNCTIONAL`) strictly unpooled.

## Security Safeguards Verified
- Rejects executable extensions (e.g., `.py`) and path-traversal filenames (e.g., `../escape.csv`).
- Never executes any uploaded file as code.
- Never auto-promotes uploaded data to `REAL_EXPERIMENTAL_DATA`.
- Blocks writing `SYNTHETIC_TEST_FIXTURE` outputs into non-test `experimental/` directories.
