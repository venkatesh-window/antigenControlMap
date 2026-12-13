# Phase 5 Methodology: Cloud Inference Readiness, B-ALL Validation, Copy Number & Candidate Refinement

## 1. Purpose

Phase 5 directly addresses the key gaps surfaced in Phase 4 under a strict INR 0 budget:
1. Resource-gated Hugging Face architecture verification, Stage 1/2 output dimensionality/finiteness validation, resumable perturbation checkpointing, and out-of-context decoder disclosure for `google/cellgemma-e4b`.
2. Independent B-ALL transcriptomic validation across newly discovered GEO cohorts (`GSE225754`, `GSE78234`, `GSE34880`, `GSE304223`, while documenting `GSE229617` 722 MB size exclusion cleanly).
3. Expanding Human Protein Atlas (HPA) healthy-tissue, B/T/NK immune RNA, and normal IHC coverage from 11 genes to all **20 panel genes**.
4. Adding DepMap 24Q4 copy-number genetics (`OmicsAbsoluteCNGene.csv`, 227.75 MB <= 550 MB threshold, chunk-streamed without loading the 1.33 GB `OmicsCNGene.csv` file).
5. Refining drug-candidate prioritisation without inflating unproven scores or concealing negative/neutral B-ALL drug RNA measurements.

## 2. Scientific Guardrails

- Out-of-context CellGemma predictions (`jurkat` T-ALL, `tahoe` pan-cancer solid tumors) are never labeled B-ALL predictions.
- Missing IHC or autosome-omitted `BTK` absolute CN values remain explicit `NaN` / `MISSING`, never coerced to zero.
- Drug candidates lacking experimental surface CD19 CAR-T flow restoration cannot claim surface restoration (`surface_cd19_restoration_proven = False`).
- Phase 4 deliverables in `reports/phase4/` are preserved untouched for side-by-side comparison.
