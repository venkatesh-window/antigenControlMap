# Phase 21: B-ALL CellGemma Decoder Compatibility Discovery (Read-Only Feasibility Audit)

- **Audit Date (UTC):** `2026-12-20T04:18:24Z`
- **Model Audited:** `google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76` (`apache-2.0`, `gated: False`, `lastModified: 2026-12-01`)
- **Scope:** Read-only metadata & repository API audit (`GEO`, `BioStudies/ArrayExpress`, `Synapse`, `Single Cell Portal`, `CELLxGENE`, `LINCS/clue.io`, `Hugging Face`, `Zenodo`, `scPerturb`, `Tahoe-100M`). Zero code/registry changes, zero decoder training, zero GPU inference, zero large dataset downloads, zero commits/pushes.
- **Verdict Summary (`31` datasets evaluated):** `COMPATIBLE=0`, `POTENTIALLY_COMPATIBLE=1`, `INSUFFICIENT_DATA=14`, `INCOMPATIBLE=14`, `ACCESS_BLOCKED=2`.

---

## Clear Bottom-Line Answer

> **Is a genuine, scientifically validated B-ALL-compatible CellGemma `ExpressionDecoder` feasible right now using openly accessible public data?**
>
> **NO for a generalizable, publication-grade B-ALL decoder (`0` `COMPATIBLE` datasets, `0 / 13` existing decoders, `0` community decoders).**
> **MARGINALLY / PARTIALLY (`1` `POTENTIALLY_COMPATIBLE` dataset — `E-MTAB-13204` `NALM6` CROP-seq) for a narrow, caveated proof-of-concept Stage 2 MLP *only*, NOT general B-ALL antigen-restoration discovery.**

**Exact evidence supporting this conclusion:**
1. **Zero existing compatible decoders (`0 / 13` official + `0` community):** Live Hugging Face API checks confirmed `google/cellgemma-e4b` still ships the exact same `13` decoders on both `main` and pinned revision `6212145e0131d3744171739ea5232afc6aaa7c76`, with zero B-ALL decoders and zero community `ExpressionDecoder` models on Hugging Face. `Tahoe-100M` (`102` unique `cell_name` values verified from `cell_line_metadata.parquet`) is 100% solid tumors (`0` blood/lymphoid/B-ALL), `GSE92742`/`GSE70138` (`LINCS` Phase I/II, `98` lines each) have `0` B-ALL lines, `jurkat` is T-ALL, and `parse` contains healthy PBMC B cells rather than malignant B-ALL blasts.
2. **One genuine human B-ALL single-cell CRISPR screen exists — `E-MTAB-13204` (`NALM6` CROP-seq, Dufva/Gandolfi et al., *Immunity* 2023) — but it has three critical limitations:**
   - **Small perturbation breadth:** `CROPseq_NALM6_sgRNA_library.txt` (`6,161` B, directly verified) contains **`17` unique target genes** (`CASP8`, `CHD7`, `CMIP`, `FADD`, `HMG20A`, `IFNGR2`, `JAK1`, `JAK2`, `KIAA0922`, `KLF16`, `PRKCQ`, `RAPGEF6`, `RFXAP`, `SPN`, **`SPPL3`**, `STAT1`, `ZC3H11A`; `3` sgRNAs each = `51`) plus **`6` non-targeting control sgRNAs** (`57` total). It omits `PAX5`, `EBF1`, `ZNF143`, `NUDT21`, `SRSF3`, and `ZNF217` perturbations (though **`SPPL3` IS present**, and **`17 / 17` priority genes are in `features.tsv.gz`**, `33,538` genes `GRCh38`!).
   - **Data-integrity defect in the ArrayExpress `noNK` monoculture control:** Live FTP inspection proved `CROPseq_NALM6_noNK_sgRNA.txt` is **HTTP 404** (SDRF erroneously points to `CROPseq_MM1S_noNK_sgRNA.txt`) AND `CROPseq_NALM6_noNK_barcodes.tsv.gz` (`304,728` B, `33,538` lines) **erroneously contains `features.tsv.gz` (`ENSG00000243485 MIR1302-2HG Gene Expression`) instead of cell barcodes!** Only the **NK-cell co-culture lanes** (`NK1_1_16`: `16,516` valid barcodes; `NK1_1_4`: `16,149` valid barcodes) are intact on open ArrayExpress FTP. The compiled `cropseq_nalm6.rds` (`syn53165493`) exists on **Synapse** (`syn52600685`, metadata public, **file download requires free login**), and raw FASTQs (`EGAS00001007272`) are **EGA controlled-access (`ACCESS_BLOCKED`)**.
   - **Stage 1 bias & calibration risk:** Even with `17` gene knockouts, estimating `mean_delta_global.json` collapses toward interferon/NK-evasion response genes, held-out unseen-perturbation testing only spans a handful of genes, **and Stage 1 (`Gemma4ForCausalLM`) itself remains un-trained on B-ALL**!
3. **`LINCS2020` (`clue.io`, `240` lines) DOES list `NALM6` (`CVCL_0092`) — unlike `GSE92742`/`GSE70138` — but is blocked and assay-mismatched:** Direct unauthenticated S3 `HEAD` requests to `level5_beta_trt_cp`, `level5_beta_trt_xpr`, and `level5_beta_trt_sh` `.gctx` files returned **`HTTP 403`**, and `clue.io` itself has been retired. Moreover, `geneinfo_beta.txt` (`12,328` genes, directly inspected) proves **`CD276`, `EBF1`, and `SPPL3` are ABSENT**, while `CD19`, `CD22`, `MS4A1`, `PAX5`, `ZNF143`, `SRSF3`, and `ZNF217` are **computationally inferred** (only `BTK` and `IKZF1` are among the `978` measured landmarks!). Bulk L1000 Z-scores also mismatch CellGemma's single-cell `10k-log1p` decoders.
4. **All other B-ALL transcriptomic datasets are `INSUFFICIENT_DATA` (`1–5` perturbations each) or `INCOMPATIBLE` (microarray, fitness-only, mouse, T-ALL, AML, epithelial, or observational).** Notably, `GSE315547` (`Nalm-6`, `n=486`, `310` drugs) is a **genome-wide CRISPR fitness/viability matrix**, NOT gene expression!

---

## 1. Existing CellGemma `ExpressionDecoder` Architecture & Code Audit

Directly verified from [decoder_registry.py](file:///c:/Users/gsven/antigenControlMap/src/cellgemma/decoder_registry.py), [inference_engine.py](file:///c:/Users/gsven/antigenControlMap/src/cellgemma/inference_engine.py), `google/cellgemma-e4b` `README.md`, and cached `data/raw/reference/cellgemma/decoders/{jurkat,tahoe}/{config.json,model.safetensors}` (headers parsed directly):

- **Exact Stage 2 MLP architecture (`jurkat` & `tahoe`):**
  - `config.json`: `{"input_dim": 12, "hidden_dims": [32, 32, 32]}`
  - Input vector per gene: **`12` Stage 1 residual-DEG features + `1` baseline control expression scalar = `13` inputs**
  - Layers: `bn0 (BatchNorm1d(13))` + `mlp.0 (BatchNorm1d(13))` → `Linear(13, 32)` → `ReLU` → `Linear(32, 32)` → `ReLU` → `Linear(32, 32)` → `ReLU` → `Linear(32, 1)`
  - Total parameters + buffers: **`2,699`** (`F32` weights + `I64` `num_batches_tracked`)
- **Required artifact bundle (`decoders/<name>/`):**
  1. `config.json` (architecture dimensions)
  2. `model.safetensors` (trained shared-across-genes MLP weights)
  3. `mean_delta_global.json` (gene-symbol-keyed dataset-wide mean expression shift: `max(0, control + mean_delta_global)`)
- **Critical statistical insight on feasibility:** Although `2,699` shared MLP parameters can technically be trained with `~17` perturbations × `~18,000` genes of `(feature, ctrl) -> delta` pairs, **true CellGemma decoder feasibility requires:**
  1. **Unbiased `mean_delta_global.json`:** Requires dozens-to-hundreds of functionally diverse perturbations (not `1–5` drugs or `17` immune-evasion genes).
  2. **Rigorous unseen-perturbation held-out validation:** Requires reserving independent perturbations *and* matched controls never seen during training or `mean_delta_global` computation.
  3. **Assay & normalization alignment:** `10k` library-size + `log1p` HGNC-symbol pseudobulked scRNA-seq (Google's README explicitly warns decoders do not transfer across assays such as bulk L1000 vs scRNA-seq).
  4. **Stage 1 (`Gemma4ForCausalLM`) domain gap:** Training a Stage 2 MLP alone does **not** teach Stage 1 B-ALL regulatory priors; Stage 1 emits `+GENE`/`-GENE` tokens from its pre-training/fine-tuning distribution (zero B-ALL Perturb-seq screens).

### Existing Decoders Matrix (`13` Official + Community Check)

| Decoder | Modality | `n_genes` | Assay | B-ALL Matched | Verdict | Verified Detail |
| --- | --- | ---: | --- | --- | --- | --- |
| `dong` | `cytokine` | `14985` | `single_cell_cytokine` | `False` | `INCOMPATIBLE` | Healthy PBMC stimulation; not B-ALL. |
| `emeraldbay` | `small_molecule` | `19860` | `single_cell_pseudobulk` | `False` | `INCOMPATIBLE` | Pan-cancer solid/general pharmacology screen per CellGemma README (exact cell- |
| `hepg2` | `crispr_genetic` | `18238` | `single_cell_perturb_seq` | `False` | `INCOMPATIBLE` | Epithelial hepatoma context; out-of-context for B-ALL. |
| `jurkat` | `crispr_genetic` | `18238` | `single_cell_perturb_seq` | `False` | `INCOMPATIBLE` | Closest lymphoid acute leukemia (T-ALL), NOT B-ALL; verified safetensors 12->[ |
| `k562` | `crispr_genetic` | `18238` | `single_cell_perturb_seq` | `False` | `INCOMPATIBLE` | CML (myeloid/erythroid), 0 B-ALL. |
| `l1000` | `small_molecule` | `11923` | `bulk_l1000` | `False` | `INCOMPATIBLE` | Bulk L1000 bead assay; GSE92742/GSE70138 have 0 B-ALL lines; missing CD276 & S |
| `norman` | `crispr_activation` | `18149` | `single_cell_perturb_seq` | `False` | `INCOMPATIBLE` | K562 (CML) combinatorial CRISPRa, 0 B-ALL. |
| `parse` | `cytokine` | `18330` | `single_cell_cytokine` | `False` | `INCOMPATIBLE` | Healthy PBMC donors incl. normal B cells (NOT malignant B-ALL blasts); cytokin |
| `rpe1` | `crispr_genetic` | `18238` | `single_cell_perturb_seq` | `False` | `INCOMPATIBLE` | Non-malignant epithelial context; out-of-context for B-ALL. |
| `sciplex` | `small_molecule` | `18947` | `single_cell_pseudobulk` | `False` | `INCOMPATIBLE` | A549, K562 (CML), MCF7 — 0 B-ALL. |
| `tahoe` | `small_molecule` | `19720` | `single_cell_pseudobulk` | `False` | `INCOMPATIBLE` | Verified 102 unique cell names across 15 solid-tumor organs (0 blood/lymphoid/ |
| `tisch` | `clinical_tme` | `18542` | `single_cell_clinical` | `False` | `INCOMPATIBLE` | Heterogeneous TME cohorts; not dedicated B-ALL relapse cohort. |
| `vcc` | `crispr_knockdown` | `18080` | `single_cell_perturb_seq` | `False` | `INCOMPATIBLE` | Developmental hESC context; out-of-context for B-ALL. |
| `NONE_FOUND` | `N/A` | `0` | `N/A` | `False` | `INCOMPATIBLE` | Zero publicly hosted community CellGemma ExpressionDecoder models targeting B- |

Full CSV: [decoder_compatibility_matrix.csv](file:///c:/Users/gsven/antigenControlMap/reports/phase21/decoder_compatibility_matrix.csv).

---

## 2. Public B-ALL Dataset Discovery & Compatibility Matrix (`31` Verified Entries)

Full metadata, URLs, verification provenance (`verified` vs `assumption`), and limitations: [candidate_dataset_comparison.csv](file:///c:/Users/gsven/antigenControlMap/reports/phase21/candidate_dataset_comparison.csv).

| Accession | Verdict | Model / Lineage | Perturbation Count | Modality / Format | Access |
| --- | --- | --- | --- | --- | --- |
| `E-MTAB-13204 (NALM6 CROP-seq)` | `POTENTIALLY_COMPATIBLE` | B-ALL cell line (NALM6; also K562, SUDHL4, MM1S, LP1 | 17 target genes (51 targeting + 6 NT control sgR | 10x Chromium 3' v3.1 scRNA-seq (GRCh38,  | Open HTTP/FTP on ArrayExpress (no login);  |
| `EGAS00001007272` | `ACCESS_BLOCKED` | Hematologic malignancies incl. NALM6 (raw companion  | 17 target genes in NALM6 (companion to E-MTAB-13 | Raw scRNA-seq FASTQ (controlled access) | Controlled access (EGA Data Access Committ |
| `LINCS2020 (clue.io NALM6 subset)` | `ACCESS_BLOCKED` | B-ALL cell line NALM6 (CVCL_0092, DSMZ ACC 128) in 2 | UNVERIFIED (siginfo_beta.txt is 465.2 MB; not do | Bulk L1000 bead assay (978 landmark + 11 | Direct S3 Level 5 GCTX returns HTTP 403; c |
| `GSE229617` | `INSUFFICIENT_DATA` | B-ALL cell line (REH, ETV6::RUNX1, ACC 22) | 5 conditions total (4 drugs + ctrl / 3 assays co | scRNA-seq (10x Fixed RNA, Parse Evercode | Open public GEO FTP |
| `GSE263707` | `INSUFFICIENT_DATA` | Ph-like B-ALL PDX (ALL2128, ALL4364, JH331, NH011) | 3-4 drug/combo arms + Control (2 timepoints: Day | 10x scRNA-seq MTX (29 supp files; e.g. A | Open public GEO FTP |
| `GSE309451` | `INSUFFICIENT_DATA` | B-ALL PDX (HBALL10, HBALL12 Diag/Rel; CD20 glucocort | 1 regimen (CHEMO) vs Vehicle | Bulk RNA-seq (raw_counts.txt.gz = 767.7  | Open public GEO FTP |
| `GSE235787` | `INSUFFICIENT_DATA` | Primary B-ALL (4 baseline subtypes + 2 paired L-aspa | 1 drug (L-asparaginase) | 10x scMultiome (GEX + ATAC); RAW.tar = 2 | Open public GEO FTP |
| `GSE220476` | `INSUFFICIENT_DATA` | KMT2A-r B-ALL (MLL7 PDX + RS4;11 in vivo) | 2 drug/combo arms + Vehicle DMSO | scRNA-seq; RAW.tar = 628.9 MB | Open public GEO FTP |
| `GSE200039` | `INSUFFICIENT_DATA` | B-ALL (NALM-6) +/- primary BM-MSC co-culture | 1 microenvironmental condition (adh vs non-adh v | Bulk txt + scRNA Seurat RDS | Open public GEO FTP |
| `GSE291834` | `INSUFFICIENT_DATA` | B-ALL cell line (697, E2A::PBX1+) co-cultured with d | 4 genotypes x 2 immune arms (2 genes perturbed) | 10x scRNA-seq (cellranger_multi zip) | Open public GEO FTP |
| `GSE191007` | `INSUFFICIENT_DATA` | BCP-ALL (Reh, NALM6, 697) + CLL (HG3) + BCL (TMD8) | 2 target genes | Bulk RNA-seq integer counts (CSV.gz, 1.8 | Open public GEO FTP |
| `GSE247936` | `INSUFFICIENT_DATA` | B-ALL PDX (IAH8R), KOPN-8, DLBCL (SU-DHL-4) | 2 shRNA targets + 1 drug | Bulk RNA-seq (HTSeq counts) | Open public GEO FTP |
| `GSE316956` | `INSUFFICIENT_DATA` | B-ALL cell line (Nalm-6) | 4 gene KOs + 1 drug (+ AAVS1/Azami/WT/DMSO ctrls | Bulk RNA-seq counts + ERCC spike-ins | Open public GEO FTP |
| `GSE272398` | `INSUFFICIENT_DATA` | B-ALL cell line (KOPN-8, t(11;19)) | 1 gene target | Bulk RSEM counts + DESeq2 (3.05 MB) | Open public GEO FTP |
| `GSE214319` | `INSUFFICIENT_DATA` | B-ALL cell lines (NALM6, REH-WT, REH-GCR) + healthy  | 1 drug | Bulk RNA-seq DESeq2 VST-only (no integer | Open public GEO FTP |
| `GSE176418` | `INSUFFICIENT_DATA` | B-ALL cell line (NALM-6) | 1 exposure arm (0 patients) | scRNA-seq + scATAC-seq | Open public GEO FTP |
| `GSE270944` | `INSUFFICIENT_DATA` | ETV6::RUNX1 hiPSC & REH B-ALL (H1-0 linker histone) | Focused single-factor axis | Bulk RNA-seq CPM | Open public GEO FTP |
| `GSE78234` | `INCOMPATIBLE` | B-ALL (KOPN8, REH, SEM) + T-ALL (Jurkat) | 1 drug | Affymetrix GPL570 microarray RMA log2 | Open public GEO FTP |
| `GSE315547` | `INCOMPATIBLE` | B-ALL cell line (Nalm-6) | 310 drugs x genome-wide sgRNAs (486 GSMs) | sgRNA barcode read counts (fitness/viabi | Open public GEO FTP |
| `GSE196142` | `INCOMPATIBLE` | Mouse B-ALL in vivo CAR-T | 2 CAR-T arms | scRNA-seq (mouse genome) | Open public GEO FTP |
| `GSE222378` | `INCOMPATIBLE` | Murine pro-T ALL | T-ALL panel (mouse) | scRNA-seq (mouse genome) | Open public GEO FTP |
| `GSE305037` | `INCOMPATIBLE` | AML cell lines (MOLM-13, OCI-AML3) | 186 sgRNAs + 1 drug | Parse Evercode WT + CRISPR Detect scRNA- | Open public GEO FTP |
| `GSE292279` | `INCOMPATIBLE` | CAR-T cells co-cultured with WT/CD58KO Nalm6 | 1 tumor KO + 1 T-cell KO | Bulk RNA-seq FPKM xlsx | Open public GEO FTP |
| `GSE228298` | `INCOMPATIBLE` | KMT2A-AFF1 engineered BCP-ALL / HSPCs / SEM / patien | 0 acute drug/CRISPR-panel perturbations | Bulk unstranded RNA-seq + ATAC-seq | Open public GEO FTP |
| `GSE132509` | `INCOMPATIBLE` | Pediatric Pre-B ALL / Pre-T ALL / healthy BM | 0 | 10x 3' scRNA-seq | Open public GEO FTP |
| `GSE168620` | `INCOMPATIBLE` | Benchmark lines incl. NALM-6; CRISPR screen in prima | 0 perturbations in B-ALL | scifi-RNA-seq (RAW.tar) | Open public GEO FTP |
| `GSE92742 / GSE70138` | `INCOMPATIBLE` | 98 cancer lines (0 B-ALL; Jurkat=T-ALL, WSUDLCL2=DLB | 0 in B-ALL | Bulk L1000 (978 landmark) | Open public GEO FTP |
| `Tahoe-100M` | `INCOMPATIBLE` | 102 unique cell_name entries across 15 solid-tumor o | 0 in B-ALL | scRNA-seq (Parse/Mosaic) | Open Hugging Face dataset |
| `X-Atlas/Orion` | `INCOMPATIBLE` | HCT116 (colorectal) and HEK293T (embryonic kidney) | 0 in B-ALL | scRNA-seq Perturb-seq | Public HF (verify exact license if used fo |
| `scPerturb (core catalog)` | `INCOMPATIBLE` | 44+ datasets (K562, Jurkat, THP-1, RPE1, A549, MCF7, | 0 B-ALL datasets | h5ad / Seurat | Open Zenodo/scPerturb |
| `HTAN-CHOP (CELLxGENE)` | `INCOMPATIBLE` | Primary pediatric B-ALL patient multiomics atlas | 0 controlled CRISPR/drug-library perturbations | scRNA-seq / multiome (h5ad) | Open CELLxGENE |

### Verified Deep-Dive Notes on Top Candidates
- **`E-MTAB-13204` (`NALM6` CROP-seq) — `POTENTIALLY_COMPATIBLE`:**
  - Verified exact FTP files (`https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/204/E-MTAB-13204/Files/`):
    - `CROPseq_NALM6_sgRNA_library.txt` (`6,161` B): `17` target genes × `3` sgRNAs + `6` NT controls (`57` sgRNAs).
    - `CROPseq_NALM6_NK1_1_16`: `16,516` valid barcodes (`matrix.mtx.gz = 257.3 MB`, `sgRNA.txt = 74.9 MB`, `features.tsv.gz = 304.7 KB`).
    - `CROPseq_NALM6_NK1_1_4`: `16,149` valid barcodes (`matrix.mtx.gz = 209.9 MB`, `sgRNA.txt = 59.4 MB`).
    - `CROPseq_NALM6_noNK`: **BROKEN on ArrayExpress FTP** (`sgRNA.txt` = HTTP 404; `barcodes.tsv.gz` = duplicate of `features.tsv.gz`, `33,538` gene lines!).
  - Next feasible zero-cost check (not done in this read-only audit): inspect `cropseq_nalm6.rds` (`syn53165493`, free Synapse account required) to verify whether the authors' compiled Seurat object preserves clean monoculture `noNK` cells and cell counts per sgRNA.
- **`LINCS2020` (`clue.io` `NALM6`) — `ACCESS_BLOCKED`:**
  - Confirmed `NALM6` (`CVCL_0092`, DSMZ `ACC 128`) exists in `LINCS2020/cellinfo_beta.txt` (`240` lines). Note `clue.io` has been retired and direct S3 Level 5 `GCTX` downloads return `HTTP 403`. Community Zenodo record `20465969` (*CMap / L1000 LINCS 2020 — processed perturbation signatures for clue-mcp*) appeared in search but was **not** downloaded or audited. Even if accessed, bulk L1000 only measures `978` landmarks (`CD19`/`CD22`/`MS4A1` inferred; `CD276`/`EBF1`/`SPPL3` absent).
- **`GSE315547` + `GSE316956` (`Nalm-6`, `PMID: 41659671`):**
  - `GSE315547` (`n=486`, `310` drugs) is **CRISPR fitness/viability sgRNA readouts (`INCOMPATIBLE`)**, NOT gene expression; companion `GSE316956` (`n=31`) is bulk RNA-seq of only `4` KO genes (`PPP3CA`, `PPP3R1`, `TLE4`, `FAM122A`) + `FK-506` (`INSUFFICIENT_DATA`).
- **Best non-decoder external validation datasets discovered:** `GSE263707` (Ph-like ALL PDX scRNA-seq, Venetoclax/Ruxolitinib/Combo), `GSE229617` (`REH` scRNA-seq, `5-Azacytidine`/`Dexamethasone`/`XRP44X`), `GSE309451` (B-ALL PDX `CHEMO` bulk+scRNA, `CD20`/GC context), and `GSE220476` (`MLL7`/`RS4;11` `AZD1775`/`Dasatinib`).

---

## 3. Minimum Missing Requirements for a Genuine B-ALL CellGemma Decoder

To transition from `0` `COMPATIBLE` datasets to a scientifically defensible B-ALL `ExpressionDecoder` (`is_b_all_matched=True` in `decoder_registry.py`):
1. **Scale & Perturbation Diversity:** A human B-ALL (`NALM-6`, `REH`, `SEM`, `KOPN-8`, or primary blasts) single-cell RNA-seq screen (`10k` + `log1p`, HGNC symbols) with **dozens-to-hundreds+ of diverse CRISPRi/KO/CRISPRa or small-molecule perturbations** (including B-cell transcription factors, splicing/APA regulators, and epigenetic/kinase drugs — not solely `17` NK-evasion hits) plus matched vehicle/NT controls.
2. **Data Integrity & Open Access:** Complete cell barcodes, gene features, raw UMI counts, and guide/drug metadata without corrupted/missing control files or DAC blocks.
3. **Held-Out Validation Splits:** Reserved unseen perturbations (and ideally an unseen B-ALL cell line, e.g., train on `NALM-6`/`KOPN-8`, test on `REH`/`SEM`) evaluating Pearson delta, DEG directionality, and `mean_global` baseline superiority specifically for `CD19`, `CD22`, `MS4A1`, `CD33`, `CD276`, and `CD79A`/`CD72`.
4. **Stage 1 Domain Adaptation:** Benchmarking or fine-tuning `google/cellgemma-e4b` Stage 1 (`Gemma4ForCausalLM`) itself on B-ALL perturbation data so emitted `+GENE`/`-GENE` tokens reflect B-ALL biology rather than T-ALL (`jurkat`) or solid tumors (`tahoe`).

---

## 4. Verified Facts vs Unverified Assumptions

- **Directly verified via live APIs / small metadata reads (`2026-12-20`):** `google/cellgemma-e4b` live decoder tree (`13` decoders), Hugging Face model search (`0` B-ALL decoders), `jurkat`/`tahoe` `.safetensors` headers (`2,699` params/buffers, `12+1 -> [32,32,32] -> 1`), `Tahoe-100M` `102` cell names (`0` B-ALL), `GSE92742`/`GSE70138` `98` cell lines (`0` B-ALL), `LINCS2020` `cellinfo_beta.txt` (`NALM6` present) + `geneinfo_beta.txt` (`12,328` genes; `CD276`/`EBF1`/`SPPL3` absent) + `HTTP 403` on Level 5 GCTX, `E-MTAB-13204` SDRF + FTP file sizes + `CROPseq_NALM6_sgRNA_library.txt` (`17` genes, `57` sgRNAs) + `noNK` HTTP 404 & duplicate `features` upload + `features.tsv.gz` (`17/17` priority genes), `Synapse syn53165493` listing, `CELLxGENE` API (`415` collections), and `19+` GEO series SOFT headers/GSM metadata.
- **Not downloaded / not verified (explicitly kept unverified):** `Synapse cropseq_nalm6.rds` internal contents (login required), `LINCS2020` `siginfo_beta.txt` (`465.2 MB`) exact `NALM6` signature count, Zenodo `20465969` completeness, `emeraldbay`'s complete cell-line list (undisclosed in `google/cellgemma-e4b` `README.md`), and actual expression matrices inside `GSE229617`/`GSE263707`/`GSE309451`/`GSE235787`/`GSE220476`/`GSE316956`.
