# Phase 13 Reproducibility & Execution Specification

**Project:** CellGemma-Powered Antigen Control Map: A Six-Pillar Computational Framework for Discovering Antigen-Restoration Mechanisms and Drug Candidates in CAR-T Resistance
**Total Software & Dataset Budget:** INR 0
**Audit Date:** 2026-12-17
**Pinned Model Revision:** `google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76`

---

## 1. Software Versions (Verified Runtime Environment)

All CPU analyses, statistical checks, Six-Pillar integration, drug evidence audits, and automated verification tests were executed under the following verified software stack:

| Component | Verified Version | Purpose |
| --- | --- | --- |
| Operating System | Windows-11-10.0.26300-SP0 | Local CPU workstation (12 CPUs, 15.64 GB RAM, no CUDA GPU) |
| Python | 3.12.10 | Core runtime |
| `pandas` | 3.0.5 | Dataframes, master evidence ledger, drug/ranking CSV serialization |
| `numpy` | 2.5.2 | Array math, log transformations, clipping |
| `scipy` | 1.18.1 | Spearman/Pearson correlations, Welch/paired t-tests, Mann-Whitney U, BH-FDR |
| `matplotlib` | 3.11.2 | Publication figure rendering (`300 dpi` PNGs, Agg backend) |
| `streamlit` | 1.68.0 | Multi-page research dashboard (`app.py`) |
| `torch` | 2.14.1+cpu | Hardware preflight telemetry (CPU-only locally; GPU deferred to Colab/Kaggle) |
| `anndata` | 0.13.5 | Single-cell expression container processing |
| `scanpy` | 1.12.6 | Single-cell QC and pseudobulk aggregation |
| `pyyaml` | 6.0.3 | Config parsing (`project_config.yaml`, `scoring_config.yaml`, `phase13_config.yaml`) |
| `pytest` | 9.1.1 | Full Phase 0–13 automated test suite |

Note on cloud-only inference dependencies: `transformers >= 5.18.0` (`gemma4_text`), `accelerate`, `safetensors`, `huggingface_hub`, and `bitsandbytes` are intentionally gated out of local CPU execution and installed only inside free cloud runtimes (`notebooks/phase12_preflight.ipynb` and `notebooks/phase12_cloud_execution.ipynb`) after GPU verification passes.

---

## 2. Dataset Accessions & Verification Summary

### 2.1 Core Registry (`data/registry/dataset_registry.csv`, n=29 entries)

Suitability breakdown: **11 `HIGH`**, **14 `MEDIUM`**, **2 `LOW`**, **2 `UNSUITABLE`**.

| Accession | Source | Cancer / Biological Context | Measurement Type | Samples / Scope |
| --- | --- | --- | --- | --- |
| `GSE153670` | NCBI GEO | B-ALL ENSIGN/ELIANA pre-CART19 bone marrow (`CR` vs `NR`) | Bulk RNA-seq `log2(CPM+1)` | 27 patient samples (19 CR, 8 NR) |
| `GSE153697` | NCBI GEO | B-ALL paired longitudinal pre-CAR-T vs CD19-negative relapse | scRNA-seq (pseudobulk) | 1 patient, 2 time points (4 hash pseudobulks) |
| `GSE191007` | NCBI GEO | BCP-ALL (`697, NALM6, Reh`) + `HG3`/`TMD8` `sgNUDT21`/`sgZNF143` KO | Bulk RNA-seq `log2(CPM+1)` | 41 GSM samples (BCP-ALL n=3 paired lines) |
| `GSE190844` | NCBI GEO | SuperSeries (`MACE-seq`, `eCLIP`, `Hi-C`, `RNA-seq`) | Multi-assay CD19 mechanism | 67 GSM samples |
| `GSE130819` | NCBI GEO | Nalm6 Brunello genome-wide CRISPR screen under CART19 | Pooled sgRNA fitness | 9 samples |
| `GSE255306` | NCBI GEO | REH parental vs anti-CD19 immunotoxin resistant | Bulk RNA-seq `log2(CPM+1)` | 2 samples (`n=1 vs 1`, descriptive only) |
| `GSE309375` | NCBI GEO | CART19/CART22 patient PB/BM + IL-10 NALM6/UOCB | scRNA + bulk RNA-seq | 65 GSM samples |
| `GSE202083` | NCBI GEO | Blinatumomab resistance (`PAX5` ATAC/ChIP + T-cell RNA) | ChIP/ATAC/RNA | 36 samples |
| `GSE283984` | NCBI GEO | Healthy human peripheral blood CD19+ B-cell CITE-seq | 10x scRNA + ADT surface | 3 donors (4 pseudobulks) |
| `GSE342250` | NCBI GEO | Murine A20 B-cell lymphoma `shRhoa`/`sgB2m` + CAR19 | 10x Flex scRNA-seq | 10 samples (mouse comparator) |
| `DEPMAP_24Q4_PUBLIC` | DepMap / Figshare | Pan-cancer & 186 lymphoid (`33` B-ALL) cell lines | Bulk TPM, WES CN, Chronos CRISPR | 1,607 CN lines / 1,178 Chronos / 220 lymphoid CN |
| `CCLE_PROTEOMICS_2020` | DepMap / Gygi Lab | Pan-cancer whole-cell lysate proteomics | TMT10-MS3 total lysate | 375 cell lines (54 CD19, 170 CD22, 24 max lymphoid overlap) |
| `HPA_ANTIGEN_PANEL` | Human Protein Atlas | Healthy human tissues & sorted blood immune subsets | Consensus RNA (nTPM) + IHC | 51 normal tissues + blood cell RNA + IHC |
| `PXD016800` | EBI PRIDE | MLL-r & refractory B-cell malignancy N-glycoprotein surfaceome | Biotinylation LC-MS/MS (Surface) | 27 surfaceome MS runs across B-ALL/lymphoma models |
| `PXD078136` | EBI PRIDE | Human ALL model `triciribine` vs DMSO proteome (6h/24h) | Whole-cell lysate LC-MS/MS | 3 sample groups x 4 replicates (external ref) |
| `PMC9188573` | Published Literature | Nalm6 B-ALL `SPPL3` KO/OE CD19 N-glycosylation benchmark | CRISPR screen + flow cytometry | Negative control RNA-blind epitope benchmark |
| `FIGSHARE_29498366` | Figshare (Nadig 2025) | `K562`, `Jurkat`, `HepG2`, `RPE1` genome-wide CRISPRi DE | Perturb-seq summary DE | CellGemma genetic decoders (`18,238` genes) |
| `TAHOE_100M` | Hugging Face | 102 solid-tumor cell lines (`0` B-ALL lines) small-molecule screen | scRNA-seq (`95.6M` cells) | Powers CellGemma `tahoe` decoder (`19,720` genes) |
| `GSE139944` | NCBI GEO | SciPlex 3 (`A549`, `K562`, `MCF7`) 188 drugs | sci-RNA-seq3 | 4 pooled libraries (`sciplex` decoder) |
| `GSE133344` | NCBI GEO | Norman CRISPRa Perturb-seq in `K562` | 10x Perturb-seq | 16 lanes (`norman` decoder) |
| `GSE92742` / `GSE70138` | NCBI GEO / LINCS | L1000 Phase I / II small-molecule & genetic bulk arrays | L1000 (978 landmark + inferred) | `1,319,138` / `354,123` signatures (`l1000` decoder) |
| `CXG_10EC9198` / `CXG_26B5B4F6` | CELLxGENE | HTAN-CHOP KMT2A-r B-ALL / NHL bone marrow | 10x scRNA-seq | 164,901 / 92,676 cells (pre-training overlap caveat) |
| `TISCH2_PORTAL` | TISCH2 | Harmonized clinical tumor microenvironment scRNA-seq | scRNA-seq | Powers CellGemma `tisch` decoder |
| `GSE201831`, `GSE344578` | NCBI GEO | T-cell co-culture RNA / MS relapse EBV B cells | Bulk RNA-seq | Rated `LOW` relevance |
| `GSE298663`, `PXD069989` | GEO / PRIDE | Metabolic CAR-T / ETP-ALL (CD19-excluded immature T-ALL) | Bulk RNA / Proteomics | Rated `UNSUITABLE` |

### 2.2 Expanded Phase 5–8 Independent Validation Cohorts

| Accession | Organism & Context | Intervention / Assay | Role in Phase 13 Validation |
| --- | --- | --- | --- |
| `GSE212591` | 6 human KMT2A-r ALL lines (`n=6` line pseudobulks) | `5-Azacytidine` & `Decitabine` vs control (`72h`, TMM bulk RNA) | Included (`Decitabine` & `Azacitidine` direct B-ALL RNA evaluation) |
| `GSE221273` | 12 matched human B-ALL lines (`n=12` pairs) | MALT1 inhibitor `MI-2` vs DMSO (`log2(CPM+1)` bulk RNA) | Included (collateral loss of `CD22`, `MS4A1`, `CD79A`, `CD72`) |
| `GSE78234` | `SEM`, `KOPN8`, `REH` B-ALL (`n=3` lines; Jurkat excluded) | `Panobinostat` (5 nM, 24h) vs control (`GPL570 log2 RMA`) | Included (`Panobinostat` direct B-ALL benchmark) |
| `GSE34880` | 6 primary pediatric pre-B ALL patients (`n=3` vs `3`; Reh separated) | `Vorinostat` vs baseline (`GPL570 log2(MAS5+1)`) | Included (primary patient HDACi RNA check) |
| `GSE225754` | `NALM6`, `REH`, `SUP-B15` (`n=3` line pseudobulks) | `shIKZF1` vs scramble shRNA (`72h`, log2 RNA-seq) | Included (transcriptional `IKZF1` knockdown benchmark) |
| `GSE302493` | Adult BCP-ALL PDX (`PDLTC-CR`: `Mouse 72/73` + sorted `M60/62/63`) | Paired scRNA + BD AbSeq surface (`42,999` cells; `CD19:SJ25C1`, `CD22`, `CD81`) | Included (Level 3 RNA-vs-Surface AbSeq decoupling + sorted `CD44+`/`CD44-`) |
| `GSE304223` | `NALM-6` B-ALL (`n=3 vs 3` dish replicates) | `1 uM Albendazole` vs DMSO (`log2(CPM+1)`) | Documented single-line technical replicate cohort |
| `GSE176418` | `NALM-6` (`728` SMART-seq2 cells: `1` CAR-T vs `1` Ctrl-T dish) | Anti-CD19 CAR-T co-culture (`24h`) | **Excluded from validation significance scores** (pseudoreplication audit: `n=1` experiment/arm) |
| `GSE169152` | `NALM6`/`SEM` `Ibrutinib` & Asparaginase (`n=24`) | Bulk FPKM matrix | **Excluded** due to 98.8% corrupted European multi-dot decimals |
| `GSE229617` | `REH` B-ALL scRNA multi-drug archive (`722 MB` RAW.tar) | Single-cell archive | Skipped acquisition (`> 550 MB` zero-budget size ceiling) |

---

## 3. Data Processing, Normalization & Statistical Parameters

- **Random Seed:** `42` across stochastic operations and test harnesses.
- **Expression Normalization Rules (Never Mixed Across Assays):**
  - Bulk RNA-seq (`GSE153670`, `GSE191007`, `GSE221273`, `GSE304223`): `log2(CPM+1)` (or published TMM normalized `log2(TMM+1)` in `GSE212591`).
  - Microarray (`GSE78234` RMA, `GSE34880` MAS5): `log2 RMA` or `log2(MAS5+1)` with patient/cell-line stratification preserved.
  - Single-cell RNA (`GSE153697`, `GSE309375`, `GSE176418`, `GSE302493`): Pseudobulked at biological sample / cell-line / PDX-mouse level before differential tests; unpaired single-cell tests suppressed for significance ranking.
  - Surface Proteomics (`PXD016800`, `GSE302493` AbSeq): Preserved in dedicated `PROTEIN_SURFACE_MS` / `PROTEIN_SURFACE_ABSEQ` layers; total-cell TMT-MS3 lysate (`CCLE_PROTEOMICS_2020`) preserved strictly in `PROTEIN_TOTAL_LYSATE`.
- **Statistical Testing:** Two-sided paired / Welch t-tests and Mann-Whitney U on biological replicates/pseudobulks; Benjamini-Hochberg false discovery rate (`BH-FDR < 0.05` significance cutoff).
- **Six-Pillar Primary Weights (`config/scoring_config.yaml`):**
  - `pillar1_mechanism = 0.15`, `pillar2_regulator = 0.25`, `pillar3_protein_validation = 0.15`, `pillar4_safety_selectivity = 0.20`, `pillar5_secondary_escape = 0.10`, `pillar6_validation = 0.15`.
  - Missing-surface-protein ceiling: `min(weighted_sum, 0.70)`.
- **Official CellGemma Input Parameters:** `top_k = 1000` genes descending in Source prompt (`GSE153670_PreCART19_BM_RAW`: CD19 naturally ranks `#325` in `jurkat` vocab and `#356` in `tahoe` vocab). Missing/unexecuted predictions are strictly retained as `NaN` (never coerced to `0`).

---

## 4. CPU-Reproducible Commands (Verified Locally at INR 0)

Run in order from the repository root (`antigenControlMap/`):

```powershell
# 1. Verify full Phase 0-13 automated tests (no GPU or weight downloads required)
pytest -v

# 2. Re-run Phase 12 offline hardware gate & telemetry status verification
python -m src.pillars.phase12_execution

# 3. Re-generate Phase 13 Master Evidence Ledger, Six-Pillar Review, 82-Drug Audit & 6 Figures
python -m src.pillars.phase13_integration

# 4. Launch local interactive Streamlit research dashboard (read-only over verified artifacts)
streamlit run app.py --server.headless true
```

Wait expectations: Steps 1–3 finish in under 1 minute on CPU (`Windows/Linux/macOS`) and require zero paid services or model weight files.

---

## 5. Cloud GPU Deferred Steps & Hardware Requirements

Genuine `google/cellgemma-e4b` perturbation inference (`0/13` completed) cannot run on the local CPU host (`15.64 GB` RAM, no CUDA GPU, `transformers` not installed) and is governed by `OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE`.

| Resource Item | Verified Requirement (`phase7_quantization_audit` / `phase12`) | Free Cloud Feasibility Notes |
| --- | --- | --- |
| Total Parameters | `8,453,065,728` (`Gemma4ForCausalLM`, `gemma4_text`, `transformers >= 5.18.0`) | Pinned revision `6212145e0131d3744171739ea5232afc6aaa7c76` |
| Unquantized Embeddings + PLE | `6.999 GiB` (`embed_tokens` 1.445 GB + `PLE` 5.652 GiB / 6.069 GB dec.) | Remains unquantized under BitsAndBytes 4-bit NF4 |
| Static 4-bit NF4 Footprint | `9.071 GiB` (`~9.74 GB` decimal; linear layers quantized to `2.072 GiB`) | Peak with 8192 KV cache `~12.2 GiB` |
| Compatible Free Runtimes | Google Colab Free `T4` (`15.0 GiB`, SM 7.5, `float16` + NF4 + `low_cpu_mem_usage=True`) or Kaggle Free `T4 x2` (`~30 GB`, SM 7.5) | Kaggle `P100` (SM 6.0) is discouraged for 4-bit BnB kernels |
| Ephemeral Cache Requirement | Download weights only to `/content/hf_cache` or `/kaggle/working/hf_cache` (`>= 25 GB` free disk) | Never store `15.46 GB` BF16 weights on Google Drive or Git |

### Exact Cloud Execution Steps (User-Executed on Free Colab or Kaggle):

1. Open [notebooks/phase12_preflight.ipynb](../notebooks/phase12_preflight.ipynb) in Google Colab Free (T4 GPU) or Kaggle Notebooks Free (T4 x2 GPU) and run preflight without downloading weights to verify `mem_get_info()` free VRAM (`>= 13.5 GiB` recommended) and `transformers >= 5.18.0`.
2. Only if preflight returns `READY_FOR_MODEL_LOAD`, run [notebooks/phase12_cloud_execution.ipynb](../notebooks/phase12_cloud_execution.ipynb) to execute the controlled 2-perturbation Pilot Gate (`CRISPR_KD_ZNF143_jurkat` + `DRUG_Panobinostat_tahoe`; both explicitly flagged out-of-context for B-ALL).
3. Inspect the 7-criterion Pilot GO/NO-GO Gate before expanding to the remaining 11 perturbations (`NUDT21, PAX5, SRSF3, SPPL3, EBF1, Decitabine, 5-Azacytidine, Tucidinostat, Belinostat, Tirabrutinib, Fostamatinib`).
4. Download `phase12_reports_bundle.zip` and validate/ingest locally without mutating raw outputs or dropping `is_out_of_context_for_ball` caveats.

---

## 6. Known Limitations & Non-Reproducible Components Locally

- **GPU-Gated Inference:** Live CellGemma weight download and forward-pass inference are non-executable on CPU-only hosts and therefore deterministically produce `NaN` predictions and `OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE`.
- **Context Gap:** `google/cellgemma-e4b` ships 13 upstream `ExpressionDecoder` heads (`dong, emeraldbay, hepg2, jurkat, k562, l1000, norman, parse, rpe1, sciplex, tahoe, tisch, vcc`) with **zero B-ALL decoders** (`jurkat` is T-ALL; `tahoe` spans 102 solid tumor lines).
- **Surface Protein Gap:** No public perturbation cohort in the verified registry directly measures post-treatment cell-surface CD19 flow cytometry or AbSeq density alongside mRNA; all computational prioritization scores remain bounded at `<= 0.70`.
