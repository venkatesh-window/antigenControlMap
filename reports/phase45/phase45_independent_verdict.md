# Phase 45 — Independent Scientific Verdict

**Audit Question:** *Do the current `antigenControlMap` computational findings scientifically justify prospective experimental investigation for restoring or increasing CAR-T target antigen expression in resistant B-cell ALL?*

**Short Answer:** **QUALIFIED `YES` — FOR *ONE* NARROW, LOW-COST DISCOVERY ASSAY (`Panobinostat -> MS4A1` in `KOPN-8`, with `CD22` as secondary exploratory readout), `NO` FOR `Dexamethasone -> CD33`, AND `NO` FOR ANY CLAIM THAT `CellGemma` OR THIS FRAMEWORK HAS DISCOVERED OR VALIDATED AN ANTIGEN-RESTORATION THERAPY.**

---

## 1. Per-Candidate Independent Go / No-Go Verdict

| Candidate | Independent Verdict | Justification |
| --- | --- | --- |
| **`Panobinostat -> MS4A1` (`CD20`)** | **QUALIFIED `GO` FOR TARGETED *IN VITRO* SCREEN (`KOPN-8` FIRST)** | Strongest signal in the entire repository: `+2.796` RMA `log2` (`99.8%` `|delta|` percentile), concordant across `4/4` probesets under **both** paired (`q <= 0.0173`) and Welch (`q <= 0.0240`) genome-wide FDR in `GSE78234` (`n=4` paired). Still **strictly hypothesis-generating** (`1` study, `1` cell line, `PXD016800` baseline ND in `KOPN-8/REH/SEM`, zero post-treatment surface-protein data, `SEM CD33` watch). A small, cheap `G1`–`G4` flow-cytometry + viability + RT-qPCR assay in `KOPN-8` (`+ REH/SEM/NALM6` comparators) can decisively falsify or confirm it. |
| **`Panobinostat -> CD22`** | **SECONDARY / CO-MEASURED ONLY (NOT STANDALONE `#1` JUSTIFICATION)** | Fails unpaired Welch FDR (`0.1760`; `3/4` probesets fail gw Welch), sits at `91.3%` `|delta|` percentile inside a `17.8%`-DE pan-HDAC response, and highest-expressed probeset (`38521_at`) is `+0.562` (`< 0.585`). Should **not** sit at Rank `#1` above `MS4A1`. Because `CD22` is free to multiplex alongside `MS4A1` in the same Panobinostat flow panel (`G4`), co-measuring it adds zero incremental experimental cost — but it does **not** independently justify a campaign. |
| **`Dexamethasone -> CD33`** | **`NO-GO` FOR ANTIGEN-RESTORATION PRIORITIZATION** | Built on `n=2 vs 2` RNA-seq (`REH-GCR veh = 16.2` reads), fails VST significance in `NALM6` and across all `3` lines under paired BH, emerges inside a **`61.9%`-DE apoptosis/lineage-collapse storm** (`BCL2L11`, `PAX5`/`EBF1`/`IKZF1` down), directly accompanies massive **`CD19` (`-2.425`) and `CD22` (`-2.494`) RNA loss**, and carries unpenalized normal myeloid `CD33` expression (`myeloid DC = 213.7 nTPM`, `classical monocyte = 166.7 nTPM`). Do **not** prioritize as a B-ALL CAR-T restoration lead. |

---

## 2. Independent Verdict on the Framework as a Whole

1. **Software engineering & provenance integrity: `STRONG`.**
   - Arithmetic replay of all `296` hypotheses matches authoritative Phase 29 CSVs identically; `validate_phase29_scientific_invariants()` passes; `17/17` hash-bearing manifests (`P27`–`P44`) verify `285/285 OK` (`0` mismatches, `0` missing); `cellgemma_weight = 0.0` and `HIGH = 0` are enforced fail-closed; adverse findings are preserved in a quarantined watchlist rather than deleted.
2. **Current biological evidence strength: `WEAK` (exploratory hypothesis-generation only).**
   - Effective independent drug-perturbation dataset count across all `296` hypotheses is just **`2` publications** (`GSE78234`, `GSE214319`) — only **`1` responsive B-ALL cell line (`KOPN-8`)** drives both `MODERATE` candidates, with **`0`** primary patient drug cohorts, **`0`** post-treatment surface-protein assays, and **`0`** CAR-T co-culture experiments.
3. **Current `CellGemma` contribution: `NONE (0%)`.**
   - Keeping `cellgemma_weight = 0.0` is scientifically responsible (`0/13` B-ALL decoders; `CD22` `#3311`, `CD33` `#9321`, `MS4A1` `#9807` outside `top_k=1000`; `11/17` truncated). However, external reviewers should recognize that the **title's foundation model currently contributes zero ranking signal**; the framework today is a conservative RNA + ChEMBL + safety triage tool.
4. **Scoring methodology defensibility: `NEEDS RECALIBRATION` (before any future v2 release; do NOT alter frozen Phase 29).**
   - Fix in a *future* version (never retroactively mutate Phase 29):
     1. Apply an **uncertainty penalty** for `MISSING_FROM_LOCAL_SAFETY_PANEL` and `NOT_IN_PHASE14_RISK_TABLE` (fail-closed, not `0.0`).
     2. Stop awarding full `0.12` primary-target ChEMBL potency identically across every antigen without MoA or antigen-pathway evidence.
     3. Incorporate **Welch vs paired robustness**, **effect size**, and **genome-wide background percentile** into scoring and tie-breaking so weaker hits (`CD22`) cannot alphabetically outrank stronger hits (`MS4A1`).
     4. Remove hardcoded `"CD19"` default routing for the `165` non-Core-5 indirect ChEMBL rows (or label them `UNMAPPED_INDIRECT_PATHWAY`) and deduplicate the `2` repeated ChEMBL IDs (`3` extra rows).
     5. Display effective `0.0` contribution or explicit override notes on the `12` zeroed rows where `chembl_bioactivity_component` remains non-zero.
     6. Add **spike-in normalization awareness** and global-DE-fraction warnings when `>= 25%` of genes shift (`REH-GCR = 61.9%`, `NALM6 = 38.7%`).

---

## 3. Bottom Line for External Reviewers

The project's greatest scientific asset is its **refusal to overclaim**—it cleanly catches and discloses the very limitations that undermine naive drug-repurposing claims. That discipline earns a **qualified `GO` strictly for testing `Panobinostat -> MS4A1` (with multiplexed `CD22`/`CD19`/`CD33`/`CD276` monitoring) in an authenticated *in vitro* `G1`–`G4` viability-controlled flow-cytometry panel**, and a clear **`NO-GO`** for `Dexamethasone -> CD33`, for treating `CellGemma` emissions as biological evidence, or for claiming validated CAR-T antigen restoration.
