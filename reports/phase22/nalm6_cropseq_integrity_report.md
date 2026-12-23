# Phase 22: Verification Report — `E-MTAB-13204` / Synapse `syn53165493` (`cropseq_nalm6.rds`)

> [!IMPORTANT]
> **FINAL VERDICT: `USABLE_AFTER_VERIFIED_REPAIR`**
>
> `syn53165493` (`cropseq_nalm6.rds`) **could not be downloaded or internally inspected in this session** because anonymous download returned **`HTTP 403`** (requires a free Synapse login; neither `SYNAPSE_AUTH_TOKEN` nor `~/.synapseConfig` exists locally). Meanwhile, **open ArrayExpress `E-MTAB-13204` contains verified corruption in the `NALM6` `noNK` monoculture files** (missing `sgRNA.txt`, `barcodes.tsv.gz` overwritten by `features.tsv.gz`, and SDRF cross-swap with `MM1S_noNK_matrix.mtx.gz`), while **both `NALM6` NK co-culture lanes (`NK1_1_16`, `NK1_1_4`) are intact**. No model was trained, no GPU inference was run, no code/registry/gate was modified, and **no internal cell counts or sgRNA assignments were fabricated**.

- **Audit Date (UTC):** `2026-12-20T04:25:42Z`
- **Parent Synapse Project:** `syn52600685` (`nk-bloodcancer`, alias `nk_bloodcancer`, modified `2024-01-13`)
- **Target Synapse Object:** `syn53165493` (`cropseq_nalm6.rds`, parent folder `syn53163870` `seurat_objects`, `versionNumber=1`, `dataFileHandleId=131592962`, created `2023-12-15`)
- **Companion Public Repository:** `E-MTAB-13204` (`https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13204`, `DOI: 10.1016/j.immuni.2023.11.008`, `231` files)
- **Companion Author Code:** `https://github.com/odufva/nk-bloodcancer` (`cropseq/makeobject_nalm6.R`, `cropseq/deg.R`, `cropseq/degcounts_dotplot_fig6e_s6a.R`, `cropseq/sgrna_differential_abundance_figs6f.R`)
- **Companion Controlled Raw Data:** `EGAS00001007272` (EGA DAC approval required — not accessed)

---

## 1. Synapse Metadata & Download Requirements (Verified Live)

| Check | Endpoint / Evidence | Verified Result |
| --- | --- | --- |
| Local credentials present | Env `SYNAPSE_AUTH_TOKEN` & `~/.synapseConfig` | **`False` / `False`** (no local free Synapse token configured) |
| Parent `syn52600685` metadata | `GET /repo/v1/entity/syn52600685` | **`HTTP 200`**: Project `nk-bloodcancer`, `0` access requirements |
| Object `syn53165493` metadata | `GET /repo/v1/entity/syn53165493` | **`HTTP 200`**: FileEntity `cropseq_nalm6.rds`, `v1`, `dataFileHandleId=131592962` |
| Object `syn53165493` `bundle2` | `POST /repo/v1/entity/syn53165493/bundle2` | **`HTTP 200`**: `restrictionLevel="OPEN"`, `hasUnmetAccessRequirement=false`, `annotations={}`, `fileHandles=[]` (hidden for anonymous requests) |
| Access requirements | `GET /repo/v1/entity/syn53165493/accessRequirement` | **`HTTP 200`**: `totalNumberOfResults=0` (**no DAC approval required!**) |
| User permissions (anonymous) | `restrictionInformation.userEntityPermissions` | `canPublicRead=true`, **`canDownload=false`**, `isCertificationRequired=true`, `isEntityOpenData=false` |
| Anonymous file download | `GET /repo/v1/entity/syn53165493/file` | **`HTTP 403`**: `"Anonymous users have only READ access permission."` |
| Exact `cropseq_nalm6.rds` size & MD5 | Not returned in anonymous `fileHandles` | **`UNVERIFIED_REQUIRES_SYNAPSE_LOGIN`** |

**Conclusion on access:** Download is **zero-cost** (no paid tier, no EGA DAC approval) but requires **a free Synapse account login** (and completing Synapse's free Certified User check if prompted by `isCertificationRequired=true`). Authentication was NOT bypassed.

---

## 2. Step-by-Step Verification Matrix (Verified vs Unverified)

| Verification Item | Status | Exact Verified Value (or Unverified Reason) | Source |
| --- | --- | --- | --- |
| **Number of `NALM6` cells** | **PARTIAL (unverified inside `.rds`)** | ArrayExpress raw 10x barcodes: `NK1_1_16` = **`16,516`**, `NK1_1_4` = **`16,149`** (`32,665` pre-QC NK-coculture barcodes). `noNK` barcode count = **CORRUPTED** (file holds `33,538` feature rows). Post-QC singlet cell count inside `syn53165493` = **`UNVERIFIED_HTTP_403`**. | ArrayExpress FTP + Synapse API |
| **Number of genes** | **VERIFIED (ArrayExpress) / UNVERIFIED (`.rds`)** | **`33,538` genes** (`GRCh38`, Ensembl ID + HGNC symbol) in `CROPseq_NALM6_noNK_features.tsv.gz`; **`17 / 17` priority genes present** (`CD19`, `CD22`, `MS4A1`, `CD79A`, `CD72`, `CD33`, `CD276`, `PAX5`, `EBF1`, `ZNF143`, `NUDT21`, `SRSF3`, `SPPL3`, `CD81`, `ZNF217`, `BTK`, `IKZF1`). Exact post-`min.cells=3` gene count inside `syn53165493` = **`UNVERIFIED_HTTP_403`**. | ArrayExpress FTP `features.tsv.gz` + `makeobject_nalm6.R` |
| **Perturbation targets & control sgRNAs** | **VERIFIED (library file) / per-target cell counts UNVERIFIED** | **`17` target genes** × `3` sgRNAs each (`51`) + **`6` non-targeting control sgRNAs** = **`57` sgRNAs total** (`CASP8`, `CHD7`, `CMIP`, `FADD`, `HMG20A`, `IFNGR2`, `JAK1`, `JAK2`, `KIAA0922`, `KLF16`, `PRKCQ`, `RAPGEF6`, `RFXAP`, `SPN`, **`SPPL3`**, `STAT1`, `ZC3H11A`). Exact cell counts per target and NT control = **`UNVERIFIED_HTTP_403`**. | `CROPseq_NALM6_sgRNA_library.txt` (`6,161` B) |
| **Valid barcode & assigned sgRNA per cell** | **PARTIAL** | `NK1_1_16` (`16,516` valid `AAACCCA...-1` barcodes, `74.9 MB` `sgRNA.txt`) & `NK1_1_4` (`16,149` barcodes, `59.4 MB` `sgRNA.txt`) intact on ArrayExpress. **`noNK` INVALID on ArrayExpress** (`barcodes.tsv.gz` holds `features.tsv.gz`; `sgRNA.txt` missing). Internal `.rds` status (`cell_doublet=="singlet" & status=="single"`) = **`UNVERIFIED_HTTP_403`**. | ArrayExpress FTP + `makeobject_nalm6.R` |
| **Perturbation labels match expression matrix** | **UNVERIFIED (script risk noted!)** | Cannot verify inside `.rds` (`HTTP 403`). **Script audit flag:** `makeobject_nalm6.R` lines `129–131` concatenate `paste0("CROPseq_NALM6_noNK", barcode)` without an explicit `"_"` separator, whereas `Seurat::merge(..., add.cell.ids=...)` inserts `"_"` by default — must verify exact barcode-prefix alignment inside `cropseq_nalm6.rds`! (Also note typo `label_df3` on line `190` in plotting block.) | `cropseq/makeobject_nalm6.R` |
| **`noNK` monoculture condition included?** | **YES (in author code) / BROKEN (ArrayExpress) / UNVERIFIED (`.rds`)** | `makeobject_nalm6.R` & `deg.R` explicitly merge & subset `orig.ident == "CROPseq_NALM6_noNK"`, so **`syn53165493` likely includes `noNK`**, **but unverified until downloaded!** On open ArrayExpress FTP, `noNK` is broken/cross-swapped (see Section 3). | `makeobject_nalm6.R`, `deg.R`, BioStudies API |
| **Convertible to CellGemma format (`10k + log1p`, HGNC)?** | **YES (in principle, once intact counts confirmed)** | Raw `10x` integer UMI counts (`GRCh38`, HGNC symbols, `17/17` priority genes) convert cleanly via `counts / library_size * 10,000` → `log1p` per cell/pseudobulk — **matching CellGemma's primary scRNA Perturb-seq format!** Must confirm `syn53165493` retains the unscaled `RNA@counts` slot (not only Seurat `scale.data`). | `features.tsv.gz` + `google/cellgemma-e4b` README |

---

## 3. Forensic Audit of ArrayExpress `E-MTAB-13204` (`231` Files via BioStudies REST API)

Comparing ALL `*_noNK_*` and `CROPseq_NALM6_*` files directly via `GET /biostudies/api/v1/studies/E-MTAB-13204/files?offset=0&limit=250` revealed a **specific, asymmetric upload corruption affecting `NALM6_noNK` and `MM1S_noNK` ONLY**:

| Lane | `barcodes.tsv.gz` | `features.tsv.gz` | `matrix.mtx.gz` | `sgRNA.txt` | Status |
| --- | ---: | ---: | ---: | ---: | --- |
| `CROPseq_K562_noNK` | `116,719` B | `304,728` B | `361,100,909` B | `52,156,119` B | **Complete (4/4)** |
| `CROPseq_LP1_noNK` | `76,025` B | `333,437` B | `209,415,705` B | `89,916,376` B | **Complete (4/4)** |
| `CROPseq_MM1S_activ_noNK` | `41,868` B | `333,437` B | `153,155,353` B | `52,048,486` B | **Complete (4/4)** |
| `CROPseq_SUDHL4_noNK` | `88,030` B | `304,728` B | `284,337,158` B | `87,791,442` B | **Complete (4/4)** |
| **`CROPseq_MM1S_noNK`** | `69,006` B | `304,728` B | **`MISSING`** | `71,767,501` B | **Missing matrix (3/4)** |
| **`CROPseq_NALM6_noNK`** | **`304,728` B (== `features`!)** | `304,728` B | `296,993,411` B *(SDRF cross-linked to MM1S!)* | **`MISSING` (`HTTP 404`)** | **Corrupted/swapped (2 valid / 1 dup / 1 missing)** |
| **`CROPseq_NALM6_NK1_1_16`** | `81,223` B (`16,516` bc) | `304,728` B | `257,251,667` B | `74,948,170` B | **Complete (4/4)** |
| **`CROPseq_NALM6_NK1_1_4`** | `79,470` B (`16,149` bc) | `304,728` B | `209,945,746` B | `59,388,794` B | **Complete (4/4)** |

**Critical cross-swap warning:** The ArrayExpress SDRF (`E-MTAB-13204.sdrf.txt`) lists `CROPseq_NALM6_noNK_matrix.mtx.gz` under `CROPseq_MM1S_noNK`, and `CROPseq_MM1S_noNK_sgRNA.txt` under `CROPseq_NALM6_noNK` (plus Excel autofill typos `NALM6 -> NALM7 -> NALM8`, `LP1 -> LP2 -> LP3`, `SUDHL4 -> SUDHL5 -> SUDHL6`). Therefore, **never blindly assume `CROPseq_NALM6_noNK_matrix.mtx.gz` belongs to `NALM6` without marker-gene verification** (`CD19`/`PAX5`/`CD79A`/`VPREB1` vs myeloma `SDC1`/`XBP1`/`MZB1`/`PRDM1`).

---

## 4. Replicate Sufficiency & Held-Out Perturbation Validation Assessment

1. **Biological replicates (LOW / SINGLE-LANE):**
   - Only **`1` pooled 10x lane per condition** (`noNK`, `NK 1:16`, `NK 1:4`) — zero independent biological replicate lanes per condition!
   - Within each lane, every target gene has **`3` independent sgRNAs** and **`6` non-targeting control sgRNAs**, enabling **guide-level consistency checks** (and cell-level variability checks), **NOT** true multi-batch/multi-donor biological replication.
   - `NK 1:16` and `NK 1:4` reflect **NK-cell immune-pressure co-cultures** (NOT unperturbed B-ALL monoculture!).
2. **Can held-out perturbation validation be performed for a limited Stage 2 PoC?**
   - **Technically YES (narrow, heavily caveated!) — Scientifically NO for general B-ALL antigen-restoration claims:**
     - With **`17` unique KO genes** (`~11–13` train / `~4–6` held-out test, or leave-one-gene-out `17`-fold CV — strictly holding out *all 3 sgRNAs* of a gene together AND excluding held-out genes from `mean_delta_global.json`!), you can technically measure whether a regularized Stage 2 MLP beats the `mean_delta_global` baseline on unseen NK-evasion KOs **inside `NALM6`**.
     - **Severe biological limitation discovered in `cropseq/degcounts_dotplot_fig6e_s6a.R`:** Only **`5 / 17` `NALM6` perturbations** (`KLF16`, `RFXAP`, `KIAA0922`, `CMIP`, `CHD7`) even passed the authors' **`>=5 DEG`** threshold! That means most held-out genes may show minimal transcriptional signal, making held-out Pearson `delta` noisy and dominated by the handful of active genes (interferon/MHC/NK-response pathways, NOT `PAX5`/`EBF1`/`ZNF143`/`NUDT21`/`SRSF3`/`ZNF217` — though **`SPPL3` IS present**).
     - **Crucial reminder:** Training a Stage 2 MLP (`2,699` params/buffers) on `17` `NALM6` genes **does NOT fix Stage 1 (`Gemma4ForCausalLM`)** domain shift, and **does NOT authorize setting `is_b_all_matched=True` in `decoder_registry.py`**!

---

## 5. Required Non-Silent Verification & Repair Plan (Before Any Limited PoC)

No silent repair was performed. Before classifying `E-MTAB-13204` / `syn53165493` as usable for even a limited Stage 2 PoC, execute and log all 6 steps below:

1. **Free Synapse download (user action, INR 0):** Create/use a free Synapse account, complete Certified User step if required by `isCertificationRequired=true`, download `syn53165493` (`cropseq_nalm6.rds`) to gitignored `data/raw/`, and record exact byte size and MD5/SHA-256.
2. **Inspect `.rds` internals (R/`rpy2`):** Extract and log:
   - Total cell count and cell count per `orig.ident` (`CROPseq_NALM6_noNK`, `CROPseq_NALM6_NK1_1_16`, `CROPseq_NALM6_NK1_1_4`).
   - Total genes and presence of `17 / 17` priority genes (confirm raw integer `RNA@counts` slot exists and is non-zero).
   - Cell count per `gene` (`17` targets + `Control`) and per `sgrna_name` (`57` sgRNAs), separately inside `noNK`, `NK1_1_16`, and `NK1_1_4`.
   - Verify `0` unassigned/NA barcodes, `0` duplicate barcodes, and exact prefix/ID match between `colnames(seurat)` and `meta.data$barcode` / `sgrna_name`.
3. **Lineage authenticity check on `noNK`:** Verify `noNK` cells express B-ALL markers (`CD19`, `PAX5`, `CD79A`, `VPREB1`, `DNTT`) and **do NOT** express myeloma markers (`SDC1`, `XBP1`, `MZB1`, `PRDM1`) — ruling out an `MM1S` cross-swap inside the compiled `.rds`!
4. **If `syn53165493` fails or lacks clean `noNK`:** Either (a) request the missing `CROPseq_NALM6_noNK_{barcodes,sgRNA}` files directly from the corresponding authors (`Dufva/Mustjoki`, Helsinki) and report the ArrayExpress upload defect, OR (b) restrict any exploratory PoC explicitly to **`NK1_1_16` / `NK1_1_4` co-culture only** (clearly flagged as NK-confounded!).
5. **Convert strictly via `10k + log1p`:** Compute pseudobulk control (`Control` NT sgRNAs) and per-gene KO `log1p(10,000 * counts / total_counts)` matrices, keeping `noNK`, `NK1_1_16`, and `NK1_1_4` strictly separate.
6. **Strict held-out CV & honesty gate:** Use gene-grouped leave-one-out (`17`-fold) or `k`-fold CV (recomputing `mean_delta_global` inside each training fold only — zero leakage!), compare against `mean_delta_global` and `0`-delta baselines, and **keep `decoder_registry.py` and `evaluate_phase9_ball_prediction_eligibility_gate()` untouched** unless a full multi-hundred-perturbation B-ALL dataset passes independent validation later.

---

## 6. Verified Facts vs Assumptions

- **Directly verified live (`2026-12-20`):** `SYNAPSE_AUTH_TOKEN` absent, `.synapseConfig` absent; `syn52600685` & `syn53165493` metadata (`restrictionLevel="OPEN"`, `0` access requirements, `canPublicRead=true`, `canDownload=false`, `isCertificationRequired=true`, `HTTP 403` anonymous download); all `231` BioStudies `E-MTAB-13204` file sizes (confirming `MM1S_noNK_matrix.mtx.gz` absent, `NALM6_noNK_sgRNA.txt` absent, `NALM6_noNK_barcodes.tsv.gz` duplicate of `features.tsv.gz`, `NK1_1_16`/`NK1_1_4` complete); `CROPseq_NALM6_sgRNA_library.txt` (`17` genes, `57` sgRNAs, `6` NT); `features.tsv.gz` (`33,538` genes, `17/17` priority genes); `odufva/nk-bloodcancer` R scripts (`makeobject_nalm6.R`, `deg.R`, `degcounts_dotplot_fig6e_s6a.R`, `sgrna_differential_abundance_figs6f.R`).
- **Explicitly unverified (no fabrication):** Byte size/MD5 of `syn53165493`, exact cell/gene counts inside `cropseq_nalm6.rds`, exact per-sgRNA and NT control cell counts, whether `syn53165493` contains clean non-swapped `noNK` monoculture cells, exact barcode-prefix integrity inside `syn53165493`, and whether `RNA@counts` raw UMI counts remain intact.
