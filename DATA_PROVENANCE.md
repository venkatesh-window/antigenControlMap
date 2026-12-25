# Data Provenance — Phases 0–29 (Authoritative Phase 30 Edition)

**Authoritative Commit:** `68b8609441917a87f35a4b432dcf8568217f80ca`  
All raw datasets, processed caches, `.rds` objects, and model weights are excluded from Git tracking. Only lightweight reports, tables, manifests, figures, and `kaggle_stage1_bundle.zip` (`12.90 MB`) are committed.

## 1. Phase 18–29 Authoritative Datasets & Artifacts

| Dataset / Artifact | Role / Modality | Location / Access | Key Provenance / Hash |
| --- | --- | --- | --- |
| `GSE214319` NCBI raw counts | Dexamethasone vs vehicle bulk RNA-seq (`NALM6`, `REH-WT`, `REH-GCR`; `n=2 vs 2`; PyDESeq2 primary) | `data/raw/geo/phase27/` (gitignored; NCBI GEO open access) | Phase 27 Stage A/B; outputs tracked in `reports/phase27/` |
| `GSE214319` author VST | Orthogonal non-primary concordance check (`is_primary_for_dataset=False` in Phase 29) | `data/raw/geo/phase18/GSE214319_VST_data_cell_lines.xlsx` (gitignored) | Phase 18 (`reports/phase18/ball_external_evidence.csv`) |
| `GSE78234` (`GPL570` RMA) | Panobinostat vs untreated (`KOPN-8`, `REH`, `SEM`, T-ALL `Jurkat`; `n=4 vs 4`) | `data/raw/geo/phase5/GSE78234_series_matrix.txt.gz` (gitignored) | Phase 18 (`reports/phase18/ball_external_evidence.csv`) |
| `GSE272398` (`RSEM-DESeq2`) | `ZNF217` KO vs scramble in `KOPN-8` (`n=2 vs 2` per sgRNA contrast; `6` libraries total) | `data/raw/geo/phase18/` (gitignored) | Phase 18 (`reports/phase18/ball_external_evidence.csv`) |
| `E-MTAB-13204` (`syn53165493`) | Compiled `cropseq_nalm6.rds` (`CROPseq_NALM6_noNK`; single pooled lane, `n_bio_rep=1`) | `data/raw/cropseq_nalm6.rds` (`867.07 MiB`, gitignored; free Synapse account) | Phases 22–26 (`reports/phase24`–`phase27/`) |
| `ChEMBL` dynamic cache (Phase 27 Stage D + addendum) | `28` Stage C targets (`14` resolved), `70` PubChem-enriched subset compounds (`203` bioactivity + `60` disjoint mechanism = `263` total Stage D molecules), `254` pChEMBL rows, `61` MoAs, `5/6` cohort drugs (`Malt1-Mi2` unresolved) | `data/raw/reference/phase27_api_cache/` (gitignored; EBI ChEMBL CC BY-SA 3.0) | Tracked summaries in `reports/phase27/` |
| `google/cellgemma-e4b` (`6212145e0131d3744171739ea5232afc6aaa7c76`) | Pinned Apache-2.0 weights (never committed); `0/13` B-ALL-matched decoders | Hugging Face (ephemeral Kaggle cache during Phase 27 run) | `reports/phase21/decoder_compatibility_matrix.csv` |
| `phase27_kaggle_cellgemma_outputs.zip` | Real Kaggle `GPU T4 x2` Stage 1 execution (`17/17` `NALM6_noNK` targets; `single_best_gpu` GPU `1`) | External: `C:\Users\gsven\Downloads\phase27_kaggle_cellgemma_outputs.zip` (`29,457` B) | SHA-256 `b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561` |
| `kaggle_stage1_bundle.zip` | Self-contained Stage 1 prompt/code execution bundle (`71` hashed entries) | Repo root (`12,895,781` B, Git-tracked) | SHA-256 `2ce489b46c439327bd1eff17c2d09991065de97922948305c6ce4f8523d6f87f` |

Exact Phase 27–29 output digests are recorded in [reports/phase27/phase27_provenance_manifest.json](reports/phase27/phase27_provenance_manifest.json), [reports/phase27/phase27_addendum_manifest.json](reports/phase27/phase27_addendum_manifest.json), [reports/phase28/phase28_provenance_report.json](reports/phase28/phase28_provenance_report.json), [reports/phase29/phase29_provenance_report.json](reports/phase29/phase29_provenance_report.json), and [reports/phase30/phase30_submission_manifest.json](reports/phase30/phase30_submission_manifest.json).

---

## 2. Historical Phase 14 Downloaded Artifacts (Preserved, SHA-256 Verified)

| Logical Key | Source URL | Size (bytes) | SHA-256 | Licence / Access |
| --- | --- | ---: | --- | --- |
| `GSE153697_normalized` | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153697/suppl/GSE153697_filtered_normalized_expression_matrix.tsv.gz` | `56,164,139` | `ec1aee3490b82016255ea053c9ce3c77da97201ededea591370d68627d506243` | NCBI GEO Open Access |
| `GSE176418_scATAC` | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176418/suppl/GSE176418_052721_countmatrix_scATACseq.csv.gz` | `6,314,557` | `58f92e300e0e098c511e75e271edbf5861cd638d83c4512ab7e8575723596aa7` | NCBI GEO Open Access |
| `GSE225755_soft` | `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225755&targ=self&form=text&view=brief` | `2,235` | `21f0f95c304f19b0e9cf4c0962d71b2fe0d197c6586106a14193f52a78844df8` | NCBI GEO Open Access |
| `GSE225752_soft` | `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225752&targ=self&form=text&view=brief` | `2,135` | `0e567daf762f44fd29e34c0962d71b2fe0d197c6586106a14193f52a78844df8` | NCBI GEO Open Access |
| `GSM7055521`–`GSM7055532` (12 ATAC `narrowPeak.gz`) | NCBI GEO `GSE225752` | `4.0–4.6 MB` each | Logged in `data/raw/phase14/phase14_download_manifest.json` | NCBI GEO Open Access |
| `GSE235760_soft` | NCBI GEO (`GSE235760` brief SOFT) | `3,802` | `5558a7a06ce73827ff4c37478fc276dd9b674f5ac9dd49bfbef5bb1fbf70e2d5` | NCBI GEO Open Access |
| `GSE235760_raw_tar` | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE235nnn/GSE235760/suppl/GSE235760_RAW.tar` | `191,662,080` | `57154f731d57a2206b6a2f276155d35f79edb6a0ce769b5876300505effa6815` | NCBI GEO Open Access |
| `GSE197215_soft` | NCBI GEO (`GSE197215` brief SOFT) | `6,337` | `fb373ffcfa6d32e6bb1fc06972ddec5b8cb1de7b4df3edb007f76c8503d0f192` | NCBI GEO Open Access |
| `Cartridge1`–`3` Tag Calls + RSEC Matrices | Mendeley `10.17632/x6kkjp7xyv.1` | `250 KB`–`982 MB` | Logged in `data/raw/phase14/phase14_download_manifest.json` | Mendeley Public Access |
| `GTEX_V8` | GTEx Portal API v2 (`gtex_v8`, 22 genes) | `237,065` | `96ebb8c6f269aba7cb308334f8de3182ada76dbbaf991a5e7cbcf6e2107c8da8` | GTEx Open Access |
| `CHEMBL_REST_V35` (Phase 14) | EBI ChEMBL REST API (16 priority drugs) | `13,713` | `ec2f73270269735c14e2014c5aa4e42affd6a2d4825fbdff0b2adcc2dcf7fefe` | CC BY-SA 3.0 |

## 3. Prior-Phase Datasets Preserved (Phases 0–13)

`GSE191007`, `GSE153670`, `GSE302493` (raw archive unprocessed in Phase 29), `DEPMAP_24Q4_PUBLIC` (`CC BY 4.0`), `CCLE_PROTEOMICS_2020` (total whole-cell lysate only, NOT surface protein), `PXD016800` (baseline surfaceome), `HPA_ANTIGEN_PANEL` / `HPA_ANTIGEN_PANEL_P5` (`CC BY-SA 3.0`), `GSE212591`, `GSE221273`, `GSE34880`, `GSE283984`, `GSE225754`, `GSE190841` (`cd19_apa_events.csv` has `0` rows), and `TAHOE_100M` (`CC0 1.0`).

## 4. Access Restrictions & Exclusions

- `CYTOBANK_121064`, `CYTOBANK_121078`, `CYTOBANK_121091`: `BLOCKED` (HTTP 302 login redirect).
- `DRUGBANK_PUBLIC`: `BLOCKED` (academic registration required).
- `GSE169152`: Quarantined (98.8% corrupted decimals).
- `GSE197215`: Metadata only (4x ~1.01 GB Seurat `.rds.gz` skipped).
- `GSE225755`: SuperSeries 4.95 GB bigWig tar archive skipped; integrated via `GSE225752` `narrowPeak.gz` + `GSE225754` RNA.

## 5. Citations

- `MENDELEY_X6KKJP7XYV`: Domizi P et al., *Nat Commun* 2025 (`doi:10.1038/s41467-025-58868-2`, `10.17632/x6kkjp7xyv.1`).
- `GSE153697`: Rabilloud T et al., *Nat Commun* 2021 (`PMID:33558546`).
- `GSE176418`: Knoechel Lab (`PMID:35759797`).
- `GSE235760`: Guerrero Murillo M et al. (`PMID:39471818`).
- `GSE197215`: Fan R et al. (`PMID:35675405`).
- `GTEx v8`: GTEx Consortium, *Science* 2020.
- `ChEMBL`: Zdrazil B et al., *Nucleic Acids Res* 2024.
- `google/cellgemma-e4b`: Apache 2.0, pinned SHA `6212145e0131d3744171739ea5232afc6aaa7c76`.
