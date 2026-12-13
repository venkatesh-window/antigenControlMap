# Pillar 1: Antigen-Loss Mechanism Discovery Report

- **Generated UTC:** 2026-12-13T14:24:58Z
- **Objective:** Classify biological mechanisms underlying CD19 antigen loss without claiming copy-number coverage when `OmicsCNGene.csv` is absent.

| Mechanism Layer | Classification | Score (0-1) | Key Genes | Major Limitation |
| --- | --- | ---: | --- | --- |
| `transcriptional_regulation` | Strongly Supported (RNA + KO) | 0.85 | ZNF143, PAX5, EBF1, TCF3 | ZNF143 exhibits DepMap essentiality concerns; PAX5/EBF1 lack direct B-ALL overexpression rescue data in Phase 3. |
| `rna_processing_apa_splicing` | Supported (Context-Dependent) | 0.72 | NUDT21, SRSF3 | CD19 lacks multi-PAS APA rows in GSE190841; exon-level splicing quantification of CD19 delta-exon2 was not performed locally. |
| `protein_trafficking` | Supported (Co-expression + Screen + Pathways) | 0.62 | CD81, SEC24A | Co-expression and CRISPR sensitization do not substitute for surface flow cytometry rescue. |
| `genetic_alterations` | Supported (Incomplete: CN missing) | 0.55 | CD19, PAX5, IKZF1, CD22 | OmicsCNGene.csv (1.33 GB) skipped under 550 MB free-tier download limit; copy-number loss NOT evaluated. |
| `protein_degradation` | Partially Supported (Pathways + Screen) | 0.55 | CUL1, UBR1, ITCH | CUL1 is pan-essential; no direct CD19 protein ubiquitination assay in current cohorts. |
| `rna_stability` | Partially Supported (Indirect) | 0.50 | NUDT21 | No direct RNA half-life / nascent transcription measurements in Phase 2-3 matrices. |
| `protein_processing` | Insufficient Direct Perturbation (RNA-Blind Mechanism) | 0.45 | SPPL3 | No paired pre/post-SPPL3-KO surface proteomics dataset in Phase 2-3. |

## Copy-Number Verification Status
- OmicsCNGene.csv (1.33 GB) skipped under 550 MB free-tier download limit; copy-number loss NOT evaluated.
