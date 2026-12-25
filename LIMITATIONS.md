# Scientific and Technical Limitations — Authoritative Summary (Through Phase 29 / Phase 30 Documentation)

**Latest Authoritative Commit:** `68b8609441917a87f35a4b432dcf8568217f80ca` (`main`)  
**Authoritative Reports:** [reports/phase28/phase28_qc_report.md](reports/phase28/phase28_qc_report.md), [reports/phase29/phase29_integration_report.md](reports/phase29/phase29_integration_report.md), [docs/phase30_final_manuscript.md](docs/phase30_final_manuscript.md)

## 1. Current Authoritative Limitations (Phases 27–29)

1. **No B-ALL-specific CellGemma decoder (`0/13` matched):** Official `google/cellgemma-e4b` (`6212145e0131d3744171739ea5232afc6aaa7c76`) exposes 13 upstream decoders (`dong`, `emeraldbay`, `hepg2`, `jurkat`, `k562`, `l1000`, `norman`, `parse`, `rpe1`, `sciplex`, `tahoe`, `tisch`, `vcc`), none trained on B-ALL tumor blasts.
2. **Stage 1 execution completed technically, NOT validated biologically:** Phase 27 executed genuine CellGemma Stage 1 inference on Kaggle `GPU T4 x2` (`single_best_gpu`, GPU `1`) across **`17/17`** `CROPseq_NALM6_noNK` targets (`0` NK cells, `0` NaN/Inf logits). Because `0/13` decoders match B-ALL, outputs are technical token emissions only and carry **`cellgemma_weight = 0.0`** in Phase 29.
3. **Phase 28 technical QC flags (`17/17` `PASS_WITH_QC_FLAGS`):**
   - **`11/17` potentially truncated:** `generated_token_count == max_new_tokens` (`1` Gate 1 `JAK1` at `256/256`; `10` Gate 2 targets at `512/512`). Preserved verbatim as QC flags, not invalid.
   - **`6/17` early-stopping targets emitted `0` DOWN tokens:** `CASP8`, `CHD7`, `CMIP`, `HMG20A`, `RAPGEF6`, `STAT1`.
   - **`113` dropped signed tokens** across `13/17` targets (`112` valid in `tokenizer.json` and `kg_sentences.json` but filtered out by the `21,501`-gene NALM6 matrix; `1` token `-Y` in `KIAA0922` absent from all checked local vocabularies).
   - **`39` duplicate-symbol rows** (`39` excess UP, `2` excess DOWN) preserved without silent deduplication, and **`2` within-target UP/DOWN self-overlaps** (`KLF16:TCL1A`, `ZC3H11A:HLA-DRA`).
   - **`CD19` emitted `0/17` times**, consistent with ranking outside the official `top_k=1000` `Source:` prompt window (`#1767` tok-matched / `#1833` all-21,501).
4. **Zero post-treatment surface-antigen restoration (`NOT EXPERIMENTALLY MEASURED`):** Every drug and genetic perturbation lacks post-treatment flow cytometry or post-treatment AbSeq MFI/`%`-positive data. Paired diagnosis/relapse primary B-ALL CITE-seq (`MENDELEY_X6KKJP7XYV`, `n=3` pairs) shows surface `CD19` collapse (`-2.3822` to `-2.9292` CLR) despite minimal RNA change (`+0.0305` to `-0.1293` log1p), confirming RNA cannot prove surface restoration.
5. **Baseline protein vs total lysate vs rescue:** `MENDELEY_X6KKJP7XYV` (`CD19`, `MS4A1`, `CD38` only) and `PXD016800` measure baseline surface abundance only; `CCLE_PROTEOMICS_2020` measures **total whole-cell lysate** (NOT surface protein); `GSE302493` remains an unprocessed raw archive locally.
6. **Zero CAR-T cytolysis / efficacy or wet-lab validation:** No viability, apoptosis, epitope-masking, or CAR-T killing assays exist in this repository (`car_t_efficacy_claimed = False`, `HIGH = 0` across all `296` Phase 29 hypotheses).
7. **Small-sample, single-line, and statistical-test sensitivity limits:**
   - **`Panobinostat -> CD22` (`MODERATE`, `0.3550`):** Significant in `KOPN-8` only (`n=4 vs 4`, **paired BH `padj = 0.0300`**, **Welch BH `adjusted_p_value_welch = 0.1760`** — fails unpaired Welch FDR); no replication in `REH` or `SEM`.
   - **`Panobinostat -> MS4A1` (`MODERATE`, `0.3550`):** Significant in `KOPN-8` only (`n=4 vs 4`, paired `padj = 0.0073`, Welch `padj = 0.0247`); no replication in `REH` or `SEM`.
   - **`Dexamethasone -> CD33` (`LOW`, `0.1200`):** Two sublines (`NALM6`, `REH-GCR`) from **one** `n=2 vs 2` study (`GSE214319`) do not satisfy independent replication; orthogonal author VST is non-significant in `NALM6` (`padj = 0.0916`); `GSE214319` `REH-WT` mean-fit dispersion Jaccard is `0.0041`; same-dataset `CD19`/`CD22` RNA downregulation triggered fail-closed `MODERATE` disqualification (`-0.08` penalty).
   - **`E-MTAB-13204` (`syn53165493`, `NALM6_noNK`):** Single pooled lane (`n_biological_replicates = 1`); `3` sgRNAs per target are not independent biological replicates. `KLF16` and `SPPL3` show positive self-deltas; `IFNGR2` has `0.0` baseline expression.
   - **`GSE153697`:** `n=1` patient; **`GSE176418`:** `0` patients (`scATAC` lacks uninfected T-cell controls); **`GSE272398`:** single KO (`ZNF217`) in `KOPN-8`.
8. **ChEMBL and safety coverage gaps:** `Malt1-Mi2` remains `UNRESOLVED_CHEMBL_ID` (fuzzy match to `CHEMBL4568735` rejected; collateral RNA loss `risk = 1.0`). `14/28` Stage C targets lack human ChEMBL target IDs. ChEMBL `+0.12` components reflect biochemical potency on primary targets (`HDAC` enzymes / `GR`), not direct `CD22`/`MS4A1`/`CD33` binding. `Panobinostat` has `25` pChEMBL records but `0` ChEMBL mechanism rows. `CD33` and `CD38` are absent from the local GTEx/HPA 20–22-gene safety panels (`MISSING_FROM_LOCAL_SAFETY_PANEL`), and `Dexamethasone` is absent from `phase14_secondary_antigen_risk.csv` (`NOT_IN_PHASE14_RISK_TABLE`).
9. **Fresh-clone portability & missing local files:** `phase27_kaggle_cellgemma_outputs.zip` (`29,457` B) sits outside Git (`C:\Users\gsven\Downloads\`), `8/40` Phase 29 inputs are gitignored under `data/`, and `GSE190841_cd19_apa_events.csv` contains `0` rows. See [docs/phase30_reproducibility_checklist.md](docs/phase30_reproducibility_checklist.md).
10. **Phase 11 absent:** No Phase 11 commits or artifacts exist; consolidated into Phase 13.
11. **Research use only:** All findings are hypothesis-generating computational analyses and never clinical or medical recommendations.

---

## 2. Historical Snapshot — Phase 14 (Superseded Where Noted)

> **Historical note:** The bullets below preserve the Phase 14 snapshot verbatim. Statement #1 (*"Zero live CellGemma GPU inference executed"*) is **superseded** for Stage 1 by the Phase 27 Kaggle execution (`17/17` targets, `0/13` B-ALL-matched decoders, audited in Phase 28). All biological validation limitations remain in force.

1. *[HISTORICAL — superseded for Stage 1 by Phases 27–28]* Local hardware (`NVIDIA GeForce RTX 3050 6GB Laptop GPU`, `torch 2.14.1+cpu`) could not load `google/cellgemma-e4b` (`6.999 GiB` unquantized `embed_tokens` + PLE tables; `>= 9.071 GiB` static 4-bit NF4). All 84 Phase 14 pilot rows remained `NaN`.
2. **No B-ALL-specific CellGemma decoder:** All 13 upstream decoders remained out-of-context for B-ALL tumor blasts.
3. **Quantized accuracy unbenchmarked:** Google has not formally benchmarked 4-bit NF4 accuracy for `google/cellgemma-e4b`.
4. **Tahoe-100M catalog gaps:** `IBRUTINIB` (`CHEMBL1873475`) and `PEVONEDISTAT` (`CHEMBL1231160`) are absent from Tahoe-100M's 379-drug catalog.
5. **RNA != total protein != surface protein:** Confirmed in `MENDELEY_X6KKJP7XYV`.
6. **Zero wet-lab validation:** `EXPERIMENTALLY VALIDATED = 0`; Phase 14 score cap `0.70`.
7. **Missing intron-retention features:** `GSE153697` gene-count matrices lack intron/junction features (`PRJNA643723` raw BAMs required).
8. **Auth-gated / blocked / excluded resources:** `CYTOBANK_121064/121078/121091`, `DRUGBANK_PUBLIC`, quarantined `GSE169152` (98.8% corrupted decimals), metadata-only `GSE197215`, and 5 pretraining-overlapping datasets excluded from independent validation.
9. **Healthy-tissue RNA != CAR-T clinical toxicity:** `GTEx v8` flagged `PRDX1` (`51/51` non-lymphoid tissues `>= 10 TPM`, max `790.598 TPM`).
10. **Minor SciPy warning:** Historical Phase 14 `mmread` deprecation notice; Phase 6 test suite emits 1 benign SciPy `RuntimeWarning` in moment calculation.
