# Phase 20: Experimental Validation Blueprint for CAR-T Antigen Restoration

> [!IMPORTANT]
> **EXECUTION STATUS: `NOT_YET_PERFORMED`.** Every experiment, dose range, timepoint, construct, flow-cytometry panel, and statistical threshold in this document is a **proposed validation design**, NOT an executed experiment or established result. Zero wet-lab antigen restoration has been proven, and this blueprint makes **zero clinical treatment recommendations**.

- **Generated UTC:** `2026-12-20T04:07:48Z`
- **Project:** *The Antigen Control Map* (Phases 0–19 read-only synthesis → Phase 20 validation design)
- **Model Status:** `google/cellgemma-e4b` has **`0 / 13` B-ALL-matched decoders** (`NOT_ELIGIBLE_FOR_BALL_PREDICTION`); no training, GPU inference, or raw dataset downloads occurred.
- **Prior Protocol Continuity:** Builds directly upon [phase5_validation_protocol.md](file:///c:/Users/gsven/antigenControlMap/docs/phase5_validation_protocol.md) (`NALM-6`, `REH`, `697`, `SUP-B15`) without modifying it, expanding the core panel to **`KOPN-8`, `NALM-6`, `REH`, and `SEM`** to match Phases 16–19 evidence directly.
- **Zero-Budget Boundary:** Blueprint design only (INR 0 computational stage); actual wet-lab execution requires a partner leukemia laboratory with institutional biosafety/ethics approval.

---

## 1. Evidence-Based Candidate Selection (Strict Drug vs Genetic Separation)

Phase 19 evaluated `19` candidates × `5` antigens (`95` pairs) and found **`0 / 95` `HIGH`-confidence candidates**, **`6 / 95` `MODERATE` RNA-only signals (`2` `RNA_UP` + `4` `RNA_DOWN`)**, `62` `LOW`, and `27` `INSUFFICIENT_EVIDENCE`.

### Track A — Small-Molecule Drug Perturbations (Pharmacologic Candidates & Benchmarks)

| Priority | Drug (Target) | Target Antigen Focus | Phase 18/19 Evidence (RNA-Only) | Phase 19 Confidence | Role in Phase 20 |
| --- | --- | --- | --- | --- | --- |
| **1 (Primary)** | **`Panobinostat`** (`LBH589`, pan-HDACi) | **`CD22`**, **`CD20/MS4A1`** (plus `CD19`, `CD33`, `CD276`) | `GSE78234` (`GPL570` RMA `log2`, `n=4` paired): `KOPN8` **`CD22 +0.7361`** (`FDR=0.0300`), **`MS4A1 +2.7958`** (`FDR=0.00732`), `CD19 +0.0330` (n.s.); `SEM` **`CD33 -0.6273`** (`FDR=0.0127`); `REH` flat | `MODERATE` (`CD22`/`MS4A1` UP in `KOPN8`; `CD33` DOWN in `SEM`); `LOW` (`CD19`) | **Lead drug experiment:** test whether subtype-specific `KOPN8` RNA increases translate to live-gated **cell-surface protein**, check dose/time kinetics, and verify `CD19`/`CD33` trade-offs |
| **2 (Exploratory)** | **`5-Azacytidine`** (DNMTi) | `CD19` | `GSE212591` (`KMT2A`-r, `n=6`): `CD19 +0.0820` `l2fc` (`BH_FDR=0.6392`, minimal n.s. trend); `MS4A1 +0.5589` | `LOW` (Phase 19 rank `7`, score `0.4300`) | Secondary epigenetic comparator checking whether chronic low-dose hypomethylation produces surface `CD19` or `MS4A1` changes |
| **3 (Exploratory)** | **`Decitabine`** (DNMTi) | `CD19`, `MS4A1` (watch `CD276`) | `GSE212591` (`KMT2A`-r, `n=6`): `CD19 +0.2193` `l2fc` (`BH_FDR=0.2470`), `MS4A1 +1.7600`, **`CD276 +1.3024` checkpoint warning** | `LOW` (`CHECKPOINT_INDUCTION_RISK`) | Secondary epigenetic comparator explicitly paired with **`CD276` surface checkpoint monitoring** |
| **Benchmark (Caution)** | **`Dexamethasone`** (`NR3C1` agonist) | `CD19`, `CD22` | `GSE214319` (VST-only, `n=2` vs `2`): `REH-GCR` `CD19 -2.1861` ΔVST, `CD22 -2.4791` ΔVST, `CD33 +0.9473` ΔVST; `NALM6` `CD22 -1.1704` ΔVST (test-sensitive FDRs!) | `INSUFFICIENT_EVIDENCE` | **Caution comparator (NOT a restoration hit):** resolve whether steroid exposure suppresses `CD19`/`CD22` surface protein in `REH-GCR`/`NALM-6` |
| **Benchmark (Adverse)** | **`MALT1-MI2`** (MALT1 inhibitor) | `CD22`, `MS4A1`, `CD79A`, `CD72` | `GSE221273` (`n=12` B-ALL lines): `UNACCEPTABLE_COLLATERAL_LOSS` across `CD22;MS4A1;CD79A;CD72` | `MODERATE` (`DOWN_COLLATERAL_LOSS`) | **Adverse positive-loss benchmark** verifying assay detects multi-antigen suppression; NOT a restoration candidate |

*Explicitly deprioritized drugs (not scheduled for Stage 1–2 wet-lab spend):* `Ibrutinib` (`GSE169152` excluded corrupted), `Tirabrutinib`, and `Tazemetostat` remain `INSUFFICIENT_EVIDENCE` (`NaN` score) due to zero usable B-ALL perturbation matrices.

### Track B — Genetic Perturbations (**NOT Drug Treatments!**)

> [!WARNING]
> **`ZNF217` knockout is a genetic CRISPR-Cas9 perturbation (`GEN-ZNF217-KO`), NOT a drug treatment**, and its Phase 18/19 evidence is **`MS4A1`/`CD20` downregulation** (`-2.1212`/`-2.4552` `l2fc`, `padj <= 1.67e-06`), **NOT** antigen restoration. Do not group it with pharmacologic candidates.

| Priority | Genetic Perturbation | Construct Type (Proposed) | Target Antigen Focus | Phase 13–19 Evidence | Key Caveat / Risk |
| --- | --- | --- | --- | --- | --- |
| **1 (Mechanism Control)** | **`ZNF217` KO** (`GEN-ZNF217-KO`) | CRISPR-Cas9 (`sgZNF217-1164`, `sgZNF217-833` vs `sgScramble`) | **`CD20/MS4A1`** (watch `CD19`, `CD33`, `CD22`) | `GSE272398` (`KOPN-8`, bulk RNA-seq `n=2` per sgRNA): **`MS4A1` DOWN both sgRNAs (`-2.1212`/`-2.4552`)**, `CD19` unchanged (`-0.0587`/`+0.0775`), `CD33` unchanged (`-0.1777`/`+0.0307`) | **Mandatory Western blot KO proof** (`ZNF217` mRNA persisted `+0.31`/`+0.06` `log2FC` in `GSE272398`); confirm `#1/#2` ↔ `1164/833` in `PMID:40093906` supplement |
| **2 (`CD19` Rescue Test)** | **`PAX5` GOF** (+ acute `PAX5` KD positive control) | Inducible `PAX5` cDNA / `CRISPRa` (vs empty/NT) | **`CD19`** | Phase 13 **#1** observational correlate (`idx=0.6926`, DepMap lymphoid `r=0.814`); zero direct B-ALL overexpression rescue assay in cache | Lineage-essential for LOF (`Chronos -0.711 to -0.979`); `2` B-ALL deep deletions & `4` het losses in DepMap; avoid toxic hyper-overexpression |
| **3 (`CD19` Rescue Test)** | **`EBF1` GOF** | Inducible `EBF1` cDNA / `CRISPRa` (vs empty/NT) | **`CD19`** | Phase 13 **#2** observational correlate (`idx=0.6251`, DepMap lymphoid `r=0.753`); non-causal prior evidence | `21/51` GTEx non-lymphoid tissues `>=10 TPM` (max `61.13` Adipose); LOF `Chronos -0.734 to -1.359` |
| **4 (High-Risk Exploratory)** | **`NUDT21` Inducible KD** | Acute inducible `CRISPRi`/`dTAG`/`shRNA` (**NO constitutive KO**) | `CD19`, `MS4A1`, `CD22` | `GSE191007` (`n=3`): `CD19 +0.6919` (`BH_FDR=0.2618`), `MS4A1 +3.1255`, `CD22 +0.7616`; `GSE190841` APA context | **CRITICAL pan-essential toxicity:** `Chronos -1.698 to -1.862`, GTEx `51/51` non-lymphoid `>=10 TPM` |
| **5 (High-Risk Exploratory)** | **`ZNF143` Inducible KD + OE** | Acute inducible KD (drop check) + separate cDNA OE (rescue check) | `CD19` | `GSE191007` (`n=3`): KO reduced `CD19 -1.6928` (`BH_FDR=0.2847`); Phase 13 `#4` (`idx=0.5494`) | **Pan-essential:** `Chronos -0.717 to -0.842`, GTEx `25/51` non-lymphoid `>=10 TPM` |
| **6 (Optional Mechanism Panel)** | `IKZF1` OE, `SRSF3` acute KD, `SPPL3` KO | Separate vectors matching each mechanism | `CD19` (glycoform/splicing) | Phase 13 `#6` (`IKZF1`, `SEM` CN=`1.0`, `REH` CN=`1.5`), `#13` (`SPPL3`, post-translational cleavage, RNA-blind), `#21` (`SRSF3`) | `SRSF3` extreme pan-essentiality (`Chronos -1.348 to -2.870`), `SPPL3` GTEx `47/51`, `IKZF1` HPA `T/NK=46.9 nTPM` |

---

## 2. Experimental Model Evaluation (`KOPN-8`, `NALM-6`, `REH`, `SEM`)

Do **not** assume antigen expression without evidence. The matrix below reports **verified baseline measurements strictly from existing project caches** (keeping RNA, copy number, whole-cell lysate TMT, and cell-surface biotinylation LC-MS/MS separate; `None`/`NaN` = missing/non-detected, never zero!):

| Cell Line (`DepMap ID`) | DepMap 24Q4 RNA `log2(TPM+1)` | DepMap 24Q4 Absolute CN | CCLE 2020 Lysate TMT `log2` | `PXD016800` Surface `log2 LFQ` (`n=3` reps) |
| --- | --- | --- | --- | --- |
| `KOPN-8` (`ACH-001106`) | `CD19=7.854`, `CD22=8.293`, `MS4A1=0.84`, `CD33=4.539`, `CD276=0.239` | `CD19=2.0`, `CD22=2.0`, `MS4A1=2.0`, `IKZF1=2.0`, `NUDT21=2.0` | `CD19=ABSENT_LINE`, `CD22=ABSENT_LINE`, `MS4A1=ABSENT_LINE`, `CD33=ABSENT_LINE`, `CD276=ABSENT_LINE` | `CD19=31.11 (3/3)`, `CD22=28.51 (3/3)`, `MS4A1=ND (0/3)`, `CD33=26.22 (3/3)`, `CD276=ND (0/3)` |
| `NALM-6` (`ACH-000938`) | `CD19=6.671`, `CD22=5.487`, `MS4A1=0.124`, `CD33=2.96`, `CD276=0.287` | `CD19=2.0`, `CD22=2.0`, `MS4A1=2.0`, `IKZF1=3.0`, `NUDT21=2.0` | `CD19=NaN`, `CD22=2.323`, `MS4A1=NaN`, `CD33=NaN`, `CD276=-2.591` | `CD19=LINE_ABSENT`, `CD22=LINE_ABSENT`, `MS4A1=LINE_ABSENT`, `CD33=LINE_ABSENT`, `CD276=LINE_ABSENT` |
| `REH` (`ACH-000960`) | `CD19=4.072`, `CD22=7.417`, `MS4A1=0.084`, `CD33=1.614`, `CD276=0.322` | `CD19=3.0`, `CD22=2.0`, `MS4A1=2.0`, `IKZF1=1.5`, `NUDT21=3.0` | `CD19=NaN`, `CD22=3.694`, `MS4A1=NaN`, `CD33=NaN`, `CD276=-2.31` | `CD19=29.73 (3/3)`, `CD22=30.04 (3/3)`, `MS4A1=ND (0/3)`, `CD33=23.76 (3/3)`, `CD276=ND (0/3)` |
| `SEM` (`ACH-000782`) | `CD19=7.781`, `CD22=7.311`, `MS4A1=0.903`, `CD33=4.07`, `CD276=0.411` | `CD19=2.0`, `CD22=2.0`, `MS4A1=2.0`, `IKZF1=1.0`, `NUDT21=2.0` | `CD19=6.69`, `CD22=3.339`, `MS4A1=NaN`, `CD33=0.323`, `CD276=-2.842` | `CD19=32.49 (3/3)`, `CD22=29.74 (3/3)`, `MS4A1=ND (0/3)`, `CD33=23.49 (3/3)`, `CD276=ND (0/3)` |

*Reference:* Healthy donor `Bcell` in `PXD016800` (`n=3` reps): `CD19=30.12 (3/3)`, `CD22=29.23 (3/3)`, `MS4A1=26.67 (3/3)`, `CD33=22.22 (2/3)`, `CD276=26.90 (3/3)`. All 4 cell lines have `cd19_damaging_mutation = 0.0` in DepMap (`cd19_hotspot_mutation` is `NaN`, so verify full `CD19` CDS/splice-junction gDNA & cDNA before assays!).

### Why Each Line Is Included (and What Remains Unverified)
1. **`KOPN-8` (`t(11;19)`, MLL-r BCP-ALL):** **Primary mechanistic anchor.** Only line overlapping both **`GSE78234`** (`Panobinostat -> CD22/MS4A1 UP`, `CD19` n.s.) and **`GSE272398`** (`ZNF217 KO -> MS4A1 DOWN`, `CD19`/`CD33` n.s.). High baseline `CD19` (`7.854` RNA; `31.11` surface LFQ), `CD22` (`8.293` RNA; `28.51` surface), and `CD33` (`4.539` RNA; `26.22` surface). *Gap:* **Absent from `CCLE_PROTEOMICS_2020` and DepMap CRISPR `24Q4` cache**; **`MS4A1` and `CD276` are `ND (0/3)` at surface in `PXD016800`**, requiring healthy B-cell / CD276+ flow controls and direct baseline flow confirmation!
2. **`NALM-6` (`IGH-DUX4`, GC-sensitive BCP-ALL):** **Primary CAR-T / `GSE176418` / `GSE214319` / `GSE191007` bridge.** Lower baseline `CD22` RNA (`5.487`) than the other 3 lines (good `CD22` dynamic range); moderate `CD19` (`6.671`); `IKZF1` CN=`3.0`. *Gap:* **Absent from `PXD016800` surfaceome** and `CD19` lysate is `NaN` in CCLE — **do not assume baseline surface levels; verify by flow in Stage 0**. Also note strong **`CD19` fitness dependency (`Chronos=-0.988`)**, making `NALM-6` suboptimal for stable `CD19-/-` negative controls!
3. **`REH` (`ETV6-RUNX1` `t(12;21)`, GC-resistant baseline; pair with `REH-GCR`):** **Widest `CD19` dynamic range** — lowest baseline `CD19` RNA (`4.072`) and surface `CD19` LFQ (`29.73`) among the 4 lines, `CD19` copy-number gain (`CN=3.0`), `IKZF1` `CN=1.5`, `NUDT21` `CN=3.0`, high `CD22` (`7.417` RNA; `30.04` surface), and tolerant of `CD19` KO (`Chronos=-0.134`, **preferred line for isogenic `CD19-/-` specificity control**). Tests non-MLL-r generalizability where `Panobinostat` was flat in `GSE78234`, and anchors `GSE214319` (`REH-WT` vs `REH-GCR`).
4. **`SEM` (`t(4;11)`, MLL-r BCP-ALL):** **MLL-r subtype comparator & `CD33` trade-off sentinel.** High `CD19` (`7.781` RNA; `6.690` CCLE lysate; `32.49` surface), `CD22` (`7.311` RNA; `29.74` surface), and `CD33` (`4.070` RNA; `0.323` lysate; `23.49` surface) — essential for verifying whether `Panobinostat` lowers **surface** `CD33` (`-0.6273` RNA in `GSE78234`). Hemizygous **`IKZF1` CN=`1.0`** makes `SEM` relevant for `IKZF1` dosage rescue, and `CD19` KO tolerant (`Chronos=-0.141`).
5. **Lineage exclusion rule:** **`Jurkat` (T-ALL)** may be included *only* as an isolated negative-lineage specificity check (`CD19`/`CD22`/`MS4A1` baseline RMA `3.4–4.5` in `GSE78234`); **never** pool or cite `Jurkat` as B-ALL validation.
6. **Optional Phase 5 bridge:** `697` and `SUP-B15` (listed in [phase5_validation_protocol.md](file:///c:/Users/gsven/antigenControlMap/docs/phase5_validation_protocol.md)) remain optional Stage 2/3 expansion lines (note `697` was in `GSE191007`).

---

## 3. Proposed Phased Experimental Design (`NOT_YET_PERFORMED`)

Full arm-by-arm specification (`20` structured rows, `is_drug_treatment` explicitly flagged for every row): [experimental_group_design.csv](file:///c:/Users/gsven/antigenControlMap/reports/phase20/experimental_group_design.csv).

```mermaid
flowchart LR
    S0["Stage 0: Auth and Baseline Flow QC"] --> S1["Stage 1: Optimization (n=3)"]
    S1 --> S2["Stage 2: Powered Orthogonal Panel (n>=4)"]
    S2 --> G{"Pre-Registered Gates G1-G5"}
    G -- "Pass" --> S3["Stage 3 (Optional): Washout and CAR-T Co-Culture"]
    G -- "RNA UP only" --> R1["RNA_ONLY_EFFECT_NOT_SURFACE_RESTORED"]
    G -- "Collateral loss / null / toxic" --> R2["Null / Adverse / Toxicity-Confounded"]
```

- **Mandatory Controls:** Untreated baseline (`CTRL-BASE-01`), solvent-matched vehicle (`CTRL-VEH-DMSO` `<=0.1% v/v` for `Panobinostat`/`5-Azacytidine`/`Decitabine`/`MALT1-MI2`; `CTRL-VEH-ETOH` for `Dexamethasone`), matched genetic vector/non-targeting `sgScramble`/`NT` (`GEN-CTRL-SCR` — never compare KO to untreated WT alone!), antibody positive controls (`Healthy B-cells` for `CD19`/`CD22`/`MS4A1`, myeloid line for `CD33`, `CD276+` control, staurosporine apoptosis control), and isogenic antigen KO specificity controls (`REH`/`SEM` preferred over `NALM-6`).
- **Dose & Time-Course Optimization (Proposed, NOT Established):** For `Panobinostat`, propose `0.5, 1, 2.5, 5, 10, 25 nM` × `6, 12, 24, 48 h` anchored around `GSE78234`'s `5 nM / 24 h` reference. Pick top `1–2` sub-cytotoxic doses (`>=70%` live fraction) for Stage 2 (`n >= 4` paired replicates) plus a `48 h` post-washout persistence check. Similarly optimize low-dose `5-Azacytidine`/`Decitabine` and short-window inducible KD (`24–72 h`) for `NUDT21`/`ZNF143`/`SRSF3` strictly as proposed experiments.

---

## 4. Orthogonal Measurement Strategy (RNA vs Total Protein vs Surface vs Cell Health)

Full matrix (`21` structured rows): [antigen_measurement_matrix.csv](file:///c:/Users/gsven/antigenControlMap/reports/phase20/antigen_measurement_matrix.csv).

- **Tier A — RNA (`RT-qPCR` + bulk `RNA-seq` integer counts):** Quantifies `CD19`, `CD22`, `MS4A1`, `CD33`, `CD276` (plus `CD79A`/`CD72` and optional `CD19` exon-2 / intron-2 isoform checks). Normalize RT-qPCR to `>= 2` drug-stable housekeeping genes; analyze RNA-seq with `DESeq2` on integer counts (avoiding `GSE214319`'s VST-only limitation!). **RNA never proves surface restoration.**
- **Tier B — Total-Cell Protein (Mechanistic Bridge):** Western blot (or capillary immunoassay) normalized to total-protein stain to capture ER-trapped/internalized antigen and apparent molecular-weight/glycosylation shifts (essential for `SPPL3` and **mandatory `ZNF217` KO verification**).
- **Tier C — Live-Gated Cell-Surface Protein (**PRIMARY RESTORATION ENDPOINT**):** Multi-color flow cytometry with `Quantibrite PE` / `MESF` calibration beads on **live singlets** (`>=10,000` live events/tube), reporting **background-subtracted `gMFI`**, **`MESF` (molecules/cell)**, **`% antigen-positive`**, and **`FSC-A` cell-size-normalized density**. Use `FMC63` antibody for CAR-accessible `CD19` epitope; confirm `CD20/MS4A1`, `CD33`, and `CD276` reactivity on positive controls.
- **Tier D — Cell Health & Target Engagement:** `CellTiter-Glo` ATP + `Annexin V / 7-AAD` (or fixable viability dye) **mandatory `>=70%` live gate**, live cell counts / `FSC-A` swelling factor, and PD checks (`H3K27ac` for `Panobinostat`, `DNMT1`/`5-mC` for DNMTis, `GILZ` for `Dexamethasone`, `BCL10` for `MALT1-MI2`, protein Western + indels for genetic arms).

*Empirical justification for strict separation:* In paired `MENDELEY_X6KKJP7XYV` patient B-ALL samples (`n=3` pairs), surface `CD19` AbSeq collapsed **`-2.3822` to `-2.9292` CLR** while mRNA stayed nearly flat (**`+0.0305` to `-0.1293` log1p**).

---

## 5. Multi-Antigen Secondary Escape Monitoring

Every drug and genetic arm monitors the **full 5-antigen core panel (`CD19`, `CD22`, `MS4A1`, `CD33`, `CD276`) plus `CD79A` and `CD72`** (when fluorophore channels permit and always in RNA) to detect antigen trade-offs:
- **Known historical trade-offs Phase 20 specifically tests at the surface:**
  1. `Panobinostat`: `KOPN-8` `CD22`/`MS4A1` RNA UP vs **`SEM` `CD33` RNA DOWN (`-0.6273`, `FDR=0.0127`)** and flat `CD19`.
  2. `ZNF217` KO: `KOPN-8` **`MS4A1`/`CD20` RNA DOWN (`-2.1212`/`-2.4552`)** with flat `CD19`/`CD33`.
  3. `Decitabine`: `CD19 +0.2193` / `MS4A1 +1.7600` paired with **`CD276 +1.3024` checkpoint induction**.
  4. `MALT1-MI2`: **`CD22;MS4A1;CD79A;CD72` collateral loss** (included as adverse benchmark!).
  5. `Dexamethasone`: `REH-GCR` `CD19`/`CD22` ΔVST drops (caution signal at `n=2`).
- **Pre-defined trade-off threshold (Gate G4):** Any `>=25%` live-surface decrease (`q < 0.05`) in another expressed B-cell CAR-T target (`CD19`, `CD22`, `MS4A1`, `CD79A`, `CD72`) OR `>=2.0x` (`q < 0.05`) surface increase of `CD276` flags `ANTIGEN_TRADEOFF_OR_ESCAPE_RISK`.

---

## 6. Statistical Analysis & Pre-Registered Success Criteria

Complete specification (including `GSE78234`-anchored exploratory *in silico* power calculations, normalization, tests, BH-FDR families, effect-size reporting, Gates G1–G6, outlier/missingness handling, and stopping rules): [statistical_analysis_plan.md](file:///c:/Users/gsven/antigenControlMap/reports/phase20/statistical_analysis_plan.md).

Key anchors:
- **Independent biological replicates (`n >= 4` paired for Stage 2; `n = 3` Stage 1 optimization)** — zero pseudoreplication from wells or single cells.
- **BH-FDR `q < 0.05`** per 5-antigen (or 7-antigen) panel per cell line × perturbation × modality (plus separate genome-wide BH-FDR for RNA-seq).
- **Restoration success requires surface proof (Gate G3):** live-gated `>=1.5x` `MESF` (`log2FC >= +0.585`) or `>= +20` percentage-point `% positive` gain at `q < 0.05`, `>=70%` viability, confirmed target engagement, no unacceptable secondary escape, and reproducibility across `>=2` B-ALL models.

---

## 7. Safety Profile, Normal-Tissue Risks & Scientific Limitations

### DepMap CRISPR Chronos (B-ALL Lines) & Normal-Tissue Expression (`GTEx v8` / `HPA`)

| Gene | `NALM-6` Chronos | `REH` Chronos | `SEM` Chronos | `KOPN-8` Chronos | GTEx `>=10 TPM` (non-lymph) | HPA `>=10 nTPM` (non-lymph) | HPA T/NK Max (`nTPM`) |
| --- | ---: | ---: | ---: | --- | --- | --- | --- |
| `PAX5` | `-0.806` | `-0.979` | `-0.711` | `ABSENT` | `0/51` | `0/51` | `0.2` |
| `EBF1` | `-0.734` | `-1.359` | `-0.889` | `ABSENT` | `21/51` | `6/51` | `0.1` |
| `ZNF217` | `-0.342` | `-0.16` | `-0.583` | `ABSENT` | `not_cached` | `not_cached` | `not_cached` |
| `NUDT21` | `-1.862` | `-1.801` | `-1.698` | `ABSENT` | `51/51` | `46/51` | `27.7` |
| `ZNF143` | `-0.842` | `-0.722` | `-0.717` | `ABSENT` | `25/51` | `10/51` | `28.1` |
| `SRSF3` | `-1.348` | `-2.155` | `-2.87` | `ABSENT` | `51/51` | `46/51` | `191.0` |
| `SPPL3` | `0.023` | `-0.095` | `-0.208` | `ABSENT` | `47/51` | `46/51` | `1.8` |
| `BTK` | `-0.014` | `0.013` | `0.103` | `ABSENT` | `1/51` | `2/51` | `0.3` |
| `IKZF1` | `-0.311` | `-0.586` | `-0.428` | `ABSENT` | `2/51` | `4/51` | `46.9` |
| `PRDX1` | `-0.118` | `-0.024` | `-0.024` | `ABSENT` | `51/51` | `not_cached` | `not_cached` |
| `CD19` | `-0.988` | `-0.134` | `-0.141` | `ABSENT` | `2/51` | `1/51` | `0.4` |
| `CD22` | `-0.063` | `-0.002` | `-0.06` | `ABSENT` | `10/51` | `11/51` | `0.2` |
| `MS4A1` | `-0.035` | `-0.003` | `-0.071` | `ABSENT` | `1/51` | `4/51` | `6.5` |

*Note on `CD33` (antigen):* **`CD33` is absent from cached `GTEx v8` and `HPA` tables** — myeloid-lineage on-target/off-tumor hematopoietic risk requires external literature/database audit prior to any translational targeting (never imputed!). **`CD276`** shows broad normal-tissue expression (`GTEx 33/51 >=10 TPM`; `HPA 23/51 >=10 nTPM`, `45` non-lymphoid High/Med IHC entries). **`CD19`**, **`CD22`**, and **`MS4A1`** remain relatively lymphoid-restricted (`GTEx 2/51, 10/51, 1/51 >=10 TPM`; `HPA 1/51, 11/51, 4/51`).

### Key Limitations & Off-Target Risks
1. **Cell-line limitations:** Established BCP-ALL cell lines (`KOPN-8`, `NALM-6`, `REH`, `SEM`) lack bone-marrow stromal niches, cytokines, hypoxia, and immune selective pressure; **all four are baseline `CD19`-positive** (`29.73–32.49` surface LFQ in `KOPN-8`/`REH`/`SEM`), so true antigen-low/relapsed post-CAR-T patient blasts (or engineered `CD19`-low clones) are needed in Stage 3 to test true *restoration* vs *upregulation*.
2. **Epigenetic pleiotropy & cytotoxicity:** `Panobinostat` (pan-HDACi) and DNMTis (`5-Azacytidine`, `Decitabine`) alter thousands of genes, cause cell-cycle arrest/cell swelling, carry myelosuppressive/hematologic toxicities in patients, and can impair CAR-T viability if not thoroughly washed out.
3. **Pan-essential regulators:** `NUDT21`, `SRSF3`, and `ZNF143` show severe essentiality and broad normal-tissue expression; genetic depletion is strongly confounded by cell death, making them high-risk mechanistic probes rather than safe drug targets.
4. **Post-transcriptional & genetic escape blind spots:** Splicing (`CD19` exon-2 skipping / intron retention), `CD19` point mutations/deletions, `SPPL3` glycosylation cleavage, and membrane trafficking defects cannot be resolved by bulk RNA alone (note `GSE153697` gene matrices have `0` intron-retention features).
5. **Missing cached evidence:** `KOPN-8` is absent from `CCLE_PROTEOMICS_2020` and DepMap CRISPR `24Q4`; `NALM-6` is absent from `PXD016800`; `CD33` is absent from cached GTEx/HPA; `CellGemma` remains unavailable for B-ALL (`0 / 13` decoders).
6. **Non-clinical scope:** Nothing in Phase 20 recommends off-label drug dosing, patient administration, or clinical trial eligibility.

---

## 8. Deliverables & Traceability

- [phase20_experimental_validation_blueprint.md](file:///c:/Users/gsven/antigenControlMap/reports/phase20/phase20_experimental_validation_blueprint.md) — this document
- [experimental_group_design.csv](file:///c:/Users/gsven/antigenControlMap/reports/phase20/experimental_group_design.csv) — `20` control, drug, genetic (`is_drug_treatment=False`), and gated functional arms
- [antigen_measurement_matrix.csv](file:///c:/Users/gsven/antigenControlMap/reports/phase20/antigen_measurement_matrix.csv) — `21` modality-separated rows across Tiers A–D
- [statistical_analysis_plan.md](file:///c:/Users/gsven/antigenControlMap/reports/phase20/statistical_analysis_plan.md) — pre-registered SAP, `GSE78234`-anchored planning power estimates, BH-FDR, and Gates G1–G6
- [phase20_evidence_traceability.json](file:///c:/Users/gsven/antigenControlMap/reports/phase20/phase20_evidence_traceability.json) — SHA-256 hashes for all `19` upstream inputs, verified baseline matrices, power estimates, and output checksums
