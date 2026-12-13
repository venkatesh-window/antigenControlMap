# Phase 5 Refined Drug Candidate Prioritisation Report

- **Generated UTC:** 2026-12-13T16:21:19Z
- **Total Audited Entries:** `82` (inheriting all 82 Phase 4 records + enriched with 20-gene HPA normal/immune safety, DepMap CN context, and independent B-ALL GEO perturbation checks).
- **Surface Restoration Status:** `surface_cd19_restoration_proven = False` across every candidate. Zero candidates receive scores implying clinical efficacy or proven surface CAR-T resensitization.

## Phase 5 Priority Compound Evaluation (9 Named Candidates)

| Compound | Target | SMILES Valid | Phase 5 Score | Safety | Evidence Category | B-ALL Experimental CD19 LFC | Contradiction / Caveat |
| --- | --- | --- | ---: | ---: | --- | ---: | --- |
| `TIRABRUTINIB` | `BTK` | True | 0.418 | 0.650 | Mechanistic hypothesis | Not measured | No B-ALL surface CD19 restoration experiment available |
| `Tirabrutinib (hydrochloride)` | `BTK` | True | 0.358 | 0.650 | Mechanistic hypothesis | Not measured | No B-ALL surface CD19 restoration experiment available |
| `Tucidinostat` | `HDAC1` | True | 0.333 | 0.450 | Mechanistic hypothesis | Not measured | No B-ALL surface CD19 restoration experiment available |
| `Belinostat` | `HDAC6` | True | 0.333 | 0.450 | Mechanistic hypothesis | Not measured | No B-ALL surface CD19 restoration experiment available |
| `5-Azacytidine` | `DNMT1` | True | 0.333 | 0.450 | Mechanistic hypothesis | Not measured | No B-ALL surface CD19 restoration experiment available |
| `Decitabine` | `DNMT1` | True | 0.333 | 0.450 | Mechanistic hypothesis | Not measured | No B-ALL surface CD19 restoration experiment available |
| `FLUDARABINE` | `IKZF1` | True | 0.324 | 0.550 | Mechanistic hypothesis | Not measured | No B-ALL surface CD19 restoration experiment available |
| `IMATINIB` | `IKZF1` | True | 0.324 | 0.550 | Mechanistic hypothesis | Not measured | No B-ALL surface CD19 restoration experiment available |
| `Panobinostat` | `HDAC1` | True | 0.318 | 0.450 | Experimental antigen-expression change (RNA only; surface protein unproven) | -0.097 (FDR=0.890) | Negative/neutral CD19 RNA shift in GSE78234 (SEM/KOPN8/REH B-ALL) (LFC=-0.097, FDR=0.89) |
| `Fostamatinib (disodium hexahydrate)` | `SYK` | True | 0.276 | 0.350 | Mechanistic hypothesis | Not measured | No B-ALL surface CD19 restoration experiment available |
