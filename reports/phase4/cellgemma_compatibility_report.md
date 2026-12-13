# Phase 4: CellGemma Compatibility and Hardware Feasibility Report

- **Audited UTC:** 2026-12-13T14:24:52Z
- **Model:** `google/cellgemma-e4b` (License: `Apache-2.0`, Gated: `False`)
- **Architecture:** Gemma4ForCausalLM (gemma4_text, 42 layers, 16,384 context, 282,240 vocab)
- **Weight Footprint:** 15,461,140,028 bytes (~15.46 GB decimal in `bfloat16` across 3 shards)
- **Platform Detected:** `local_cpu_or_workstation` (Windows-11-10.0.26300-SP0)
- **GPU / CUDA:** `cuda_available=False`, GPU=`None`, VRAM=`None` GB
- **System RAM / Free Disk:** `15.64` GB total (`4.88` GB avail) | `189.41` GB free disk
- **Recommended Execution Mode:** `conventional_pillars_and_drug_discovery_only`
- **Feasibility Rationale:** CUDA GPU unavailable; transformers not installed

## Critical B-ALL Context Audit
- **B-ALL-Specific Decoder Present:** `False`
- **Finding:** google/cellgemma-e4b has NO B-ALL-specific ExpressionDecoder. Closest hematologic decoders are jurkat (T-ALL CRISPRi) and k562 (CML CRISPRi/CRISPRa); all predictions on B-ALL must be labeled out-of-context.

## Verified Pretrained ExpressionDecoders (13 Total)

| Decoder | Modality | Training Cell Context | Genes | B-ALL Direct Match | Missing Priority Targets |
| --- | --- | --- | ---: | --- | --- |
| `tahoe` | small_molecule | Tahoe-100M cancer cell lines (0 B-ALL lines) | 19,720 | No | None |
| `emeraldbay` | small_molecule | EmeraldBay cancer pharmacology cell lines | 19,860 | No | None |
| `sciplex` | small_molecule | SciPlex 3 (A549, K562, MCF7) | 18,947 | No | None |
| `l1000` | small_molecule | LINCS L1000 bulk cancer panel | 11,923 | No | CD276, SPPL3 |
| `jurkat` | crispr_genetic | Jurkat (T-ALL leukemic cell line) | 18,238 | No | None |
| `k562` | crispr_genetic | K562 (Chronic Myelogenous Leukemia) | 18,238 | No | None |
| `hepg2` | crispr_genetic | HepG2 (Hepatocellular carcinoma) | 18,238 | No | None |
| `rpe1` | crispr_genetic | RPE1 (Retinal pigment epithelium) | 18,238 | No | None |
| `norman` | crispr_activation | K562 combinatorial CRISPRa | 18,149 | No | None |
| `vcc` | crispr_knockdown | Human embryonic stem cells (Virtual Cell Challenge) | 18,080 | No | None |
| `parse` | cytokine | Parse 10M primary human PBMCs (includes normal B cells) | 18,330 | No | None |
| `dong` | cytokine | Dong PBMC cytokine stimulation cohorts | 14,985 | No | None |
| `tisch` | clinical_tme | TISCH2 patient tumor microenvironment single-cell cohorts | 18,542 | No | None |
