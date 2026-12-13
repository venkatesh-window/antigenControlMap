# Phase 4 Drug Candidate Discovery & Prioritisation Report

- **Generated UTC:** 2026-12-13T14:24:59Z
- **Free Public Sources:** DGIdb GraphQL v5 (status `200`), PubChem PUG-REST, ChEMBL REST API (UniProt mapping), Tahoe-100M cached drug metadata (`379` compounds).
- **Total Compound-Target Records Audited:** 82

## Critical Scientific Findings & Evidence Gaps

1. **Priority Regulators Currently Lacking Documented DGIdb Small-Molecule Interactions (Count = 0):** `NUDT21, SRSF3, SPPL3, EBF1, CUL1`.
2. **ZNF143 & PAX5 Target Hazards / Conflicts:** `ZNF143` maps only to `PF-477736` (CHK1/cell-cycle inhibitor), whose inhibitory direction conflicts with GSE191007 ZNF143 KO *decreasing* CD19; `PAX5` maps in DGIdb only to `TCDD` (dioxin toxicant), which is **disqualified on safety grounds**.
3. **No Proven CD19 Restoration Small Molecules in Current Public B-ALL Matrices:** All prioritized small molecules (`BTK`/`SYK`/`EZH2`/epigenetic/HMGCR/Tahoe chromatin modifiers) carry a strict cap (`<= 0.45`) and are explicitly labelled **`MECHANISTIC_HYPOTHESIS_ONLY`** until experimental B-ALL surface CD19 assays are performed.
4. **Direct Anti-CD19/CD22/CD20 Biologics Separated:** Antibodies and ADCs (`Rituximab`, `Blinatumomab`, `Inotuzumab`, `Loncastuximab`) bind surface antigens directly rather than transcriptionally restoring CD19 and are scored separately from small-molecule restoration hypotheses.

## Top Pathway & Epigenetic Mechanistic Hypotheses (Non-Biologic, Non-Disqualified)

| Compound | Target | Approved | Priority Score (<=0.45 cap) | Safety Score | ChEMBL Target | PubChem CID | Classification | Caveat |
| --- | --- | --- | ---: | ---: | --- | --- | --- | --- |
| `Bortezomib` | `PSMB5` | True | 0.362 | 0.450 | NA | 387447 | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Pathway-level chromatin/proteostasis modulator from Tahoe-100M; B-ALL CD19 antigen restoration requires experimental validation |
| `Ixazomib` | `PSMB5` | True | 0.362 | 0.450 | NA | 25183872 | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Pathway-level chromatin/proteostasis modulator from Tahoe-100M; B-ALL CD19 antigen restoration requires experimental validation |
| `Ixazomib citrate` | `PSMB1` | True | 0.362 | 0.450 | NA | 56844015 | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Pathway-level chromatin/proteostasis modulator from Tahoe-100M; B-ALL CD19 antigen restoration requires experimental validation |
| `Tucidinostat` | `HDAC1` | True | 0.362 | 0.450 | NA | 12136798 | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Mechanistic hypothesis supported by target pathway annotation & ChEMBL/DGIdb binding; experimental B-ALL surface CD19 restoration remains UNTESTED here |
| `Belinostat` | `HDAC6` | True | 0.362 | 0.450 | NA | 6918638 | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Mechanistic hypothesis supported by target pathway annotation & ChEMBL/DGIdb binding; experimental B-ALL surface CD19 restoration remains UNTESTED here |
| `5-Azacytidine` | `DNMT1` | True | 0.362 | 0.450 | NA | 9444 | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Target interaction documented in public DB; knockout phenotype != small-molecule pharmacology; requires wet-lab testing |
| `Decitabine` | `DNMT1` | True | 0.362 | 0.450 | NA | 451668 | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Target interaction documented in public DB; knockout phenotype != small-molecule pharmacology; requires wet-lab testing |
| `Lenalidomide (hemihydrate)` | `CRBN` | True | 0.362 | 0.450 | NA | 46220375 | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Target interaction documented in public DB; knockout phenotype != small-molecule pharmacology; requires wet-lab testing |
| `Panobinostat` | `HDAC1` | True | 0.362 | 0.450 | NA | 6918837 | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Mechanistic hypothesis supported by target pathway annotation & ChEMBL/DGIdb binding; experimental B-ALL surface CD19 restoration remains UNTESTED here |
| `Procainamide (hydrochloride)` | `DNMT1` | True | 0.362 | 0.450 | NA | 66068 | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Target interaction documented in public DB; knockout phenotype != small-molecule pharmacology; requires wet-lab testing |
| `TIRABRUTINIB` | `BTK` | True | 0.357 | 0.450 | NA | 54755438 | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Mechanistic hypothesis supported by target pathway annotation & ChEMBL/DGIdb binding; experimental B-ALL surface CD19 restoration remains UNTESTED here |
| `REMIBRUTINIB` | `BTK` | True | 0.357 | 0.450 | NA | 118107483 | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Mechanistic hypothesis supported by target pathway annotation & ChEMBL/DGIdb binding; experimental B-ALL surface CD19 restoration remains UNTESTED here |
| `Fostamatinib (disodium hexahydrate)` | `SYK` | True | 0.349 | 0.450 | NA | 146673142 | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Mechanistic hypothesis supported by target pathway annotation & ChEMBL/DGIdb binding; experimental B-ALL surface CD19 restoration remains UNTESTED here |
| `NIRAPARIB` | `TCF3` | True | 0.338 | 0.450 | NA | NA | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Target interaction documented in public DB; knockout phenotype != small-molecule pharmacology; requires wet-lab testing |
| `PRAVASTATIN SODIUM` | `RHOA` | True | 0.312 | 0.450 | NA | NA | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Target interaction documented in public DB; knockout phenotype != small-molecule pharmacology; requires wet-lab testing |
| `SIMVASTATIN` | `RHOA` | True | 0.312 | 0.450 | NA | NA | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Target interaction documented in public DB; knockout phenotype != small-molecule pharmacology; requires wet-lab testing |
| `FLUDARABINE` | `IKZF1` | True | 0.301 | 0.450 | NA | NA | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Target interaction documented in public DB; knockout phenotype != small-molecule pharmacology; requires wet-lab testing |
| `IMATINIB` | `IKZF1` | True | 0.301 | 0.450 | NA | NA | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Target interaction documented in public DB; knockout phenotype != small-molecule pharmacology; requires wet-lab testing |
| `CYTARABINE` | `IKZF1` | True | 0.301 | 0.450 | NA | NA | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Target interaction documented in public DB; knockout phenotype != small-molecule pharmacology; requires wet-lab testing |
| `DAUNORUBICIN LIPOSOMAL` | `IKZF1` | True | 0.301 | 0.450 | NA | NA | MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof) | Target interaction documented in public DB; knockout phenotype != small-molecule pharmacology; requires wet-lab testing |
