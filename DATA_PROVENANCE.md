# Data Provenance — Phase 14

All newly downloaded Phase 14 raw files are stored under git-ignored `data/raw/` paths and logged with exact byte counts and SHA-256 digests in `data/raw/phase14/phase14_download_manifest.json`. Zero raw datasets or model weights are committed to Git.

## 1. Phase 14 Downloaded Artifacts (SHA-256 Verified)

| Logical Key | Source URL | Size (bytes) | SHA-256 | Licence / Access |
| --- | --- | ---: | --- | --- |
| `GSE153697_normalized` | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153697/suppl/GSE153697_filtered_normalized_expression_matrix.tsv.gz` | `56,164,139` | `ec1aee3490b82016255ea053c9ce3c77da97201ededea591370d68627d506243` | NCBI GEO Open Access |
| `GSE176418_scATAC` | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176418/suppl/GSE176418_052721_countmatrix_scATACseq.csv.gz` | `6,314,557` | `58f92e300e0e098c511e75e271edbf5861cd638d83c4512ab7e8575723596aa7` | NCBI GEO Open Access |
| `GSE225755_soft` | `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225755&targ=self&form=text&view=brief` | `2,235` | `21f0f95c304f19b0e9cf4c0962d71b2fe0d197c6586106a14193f52a78844df8` | NCBI GEO Open Access |
| `GSE225752_soft` | `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225752&targ=self&form=text&view=brief` | `2,135` | `0e567daf762f44fd29e34c59f4d0dae92fb30afedcfc95148f70f4191976774a` | NCBI GEO Open Access |
| `GSM7055521` (NALM6 WT r1) | NCBI GEO `GSE225752` (`narrowPeak.gz`) | `4,153,038` | `71b807ee2a15556f9b31c63b6ed70941c263f7ef5b1176c624b16178700f5273` | NCBI GEO Open Access |
| `GSM7055522` (NALM6 WT r2) | NCBI GEO `GSE225752` (`narrowPeak.gz`) | `4,016,589` | `b165c48eca5799c48dceb580796545e7bbf65cc67b1b9de8662c5845027868ad` | NCBI GEO Open Access |
| `GSM7055523` (NALM6 KD r1) | NCBI GEO `GSE225752` (`narrowPeak.gz`) | `4,182,549` | `b5cfcb72512e18c36d3b24f14eada94e100fc31a15adfa818270ccfe9d2a1b1e` | NCBI GEO Open Access |
| `GSM7055524` (NALM6 KD r2) | NCBI GEO `GSE225752` (`narrowPeak.gz`) | `4,195,428` | `4c28766f2a230ac8339d3c07059cad70c25740806d3bb9b8b8d6997b77ed2776` | NCBI GEO Open Access |
| `GSM7055525` (REH WT r1) | NCBI GEO `GSE225752` (`narrowPeak.gz`) | `4,150,142` | `2fe9a6e08690de6f0d01e795c272518fb793f53171d16a37cbddfd280440784f` | NCBI GEO Open Access |
| `GSM7055526` (REH WT r2) | NCBI GEO `GSE225752` (`narrowPeak.gz`) | `4,300,839` | `877660fea7a1a4b5e4e6854d06c710f516001434185457b6b40cc4712d991338` | NCBI GEO Open Access |
| `GSM7055527` (REH KD r1) | NCBI GEO `GSE225752` (`narrowPeak.gz`) | `4,604,829` | `f23fee1ae811bd63b9aec32fbe9b64c9dab61d6dc6833d100685fa60435c0050` | NCBI GEO Open Access |
| `GSM7055528` (REH KD r2) | NCBI GEO `GSE225752` (`narrowPeak.gz`) | `4,370,541` | `7cfc3590b60cc53b6d3ffe98df02734a740e93b7f26801e6889fdc1412584aa0` | NCBI GEO Open Access |
| `GSM7055529` (SUP-B15 WT r1) | NCBI GEO `GSE225752` (`narrowPeak.gz`) | `4,249,720` | `dcf61aa5fd1ac41c8171e52f666eb5d58abc247e55880d45248cf8427e267088` | NCBI GEO Open Access |
| `GSM7055530` (SUP-B15 WT r2) | NCBI GEO `GSE225752` (`narrowPeak.gz`) | `4,322,261` | `f3ca9ad011107e141cc94bbabc17ac3cd383ef19c5872f2bdfc042246ac185c5` | NCBI GEO Open Access |
| `GSM7055531` (SUP-B15 KD r1) | NCBI GEO `GSE225752` (`narrowPeak.gz`) | `4,580,653` | `1ac34df2a3def042ab2735c70dec4ec4d0d5e7a2bfe4dd45e2ec757cb08edb75` | NCBI GEO Open Access |
| `GSM7055532` (SUP-B15 KD r2) | NCBI GEO `GSE225752` (`narrowPeak.gz`) | `4,266,626` | `5a758703d610324cf0de04cac4d82f2307f0b0622287c85a0fda69485f9b7b14` | NCBI GEO Open Access |
| `GSE235760_soft` | NCBI GEO (`GSE235760` brief SOFT) | `3,802` | `5558a7a06ce73827ff4c37478fc276dd9b674f5ac9dd49bfbef5bb1fbf70e2d5` | NCBI GEO Open Access |
| `GSE235760_raw_tar` | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE235nnn/GSE235760/suppl/GSE235760_RAW.tar` | `191,662,080` | `57154f731d57a2206b6a2f276155d35f79edb6a0ce769b5876300505effa6815` | NCBI GEO Open Access |
| `GSE197215_soft` | NCBI GEO (`GSE197215` brief SOFT) | `6,337` | `fb373ffcfa6d32e6bb1fc06972ddec5b8cb1de7b4df3edb007f76c8503d0f192` | NCBI GEO Open Access |
| `Cartridge1_Sample_Tag_Calls.csv` | Mendeley `10.17632/x6kkjp7xyv.1` | `250,882` | `bf2ce6e7547f871e7a8924d37b892c5be4dd570114625333efe9f525aa8d1d69` | Mendeley Public Access |
| `Cartridge2_Sample_Tag_Calls.csv` | Mendeley `10.17632/x6kkjp7xyv.1` | `274,216` | `2431b84627ed312522faf130c0226a13f3e0ff3a7327db16b33c06d937bc57fd` | Mendeley Public Access |
| `Cartridge3_Sample_Tag_Calls.csv` | Mendeley `10.17632/x6kkjp7xyv.1` | `517,636` | `43d85710a139ff4f49e4fe16cc038d8b0a7a63857140df27f3c2fcca0a8e0d72` | Mendeley Public Access |
| `Combined_Cartridge1_RSEC_MolsPerCell.csv` | Mendeley `10.17632/x6kkjp7xyv.1` | `455,939,499` | `ef0d55b2fb94c20747e30919f3b6ba9d51fa4043afe5438e6ad452c76c3bd594` | Mendeley Public Access |
| `Combined_Cartridge2_RSEC_MolsPerCell.csv` | Mendeley `10.17632/x6kkjp7xyv.1` | `495,278,853` | `94510ea8de74ee4ea34c2ed14be3144191a3054588a8efdd2e73fcc086d2e611` | Mendeley Public Access |
| `Combined_Cartridge3_RSEC_MolsPerCell.csv` | Mendeley `10.17632/x6kkjp7xyv.1` | `982,398,592` | `144b5d28c9533025d3389894eff9f4a61056c5a00e8af3a70953eee2ce7b47b1` | Mendeley Public Access |
| `GTEX_V8` | GTEx Portal API v2 (`gtex_v8`, GENCODE v26; 22 genes, 1,188 rows) | `237,065` | `96ebb8c6f269aba7cb308334f8de3182ada76dbbaf991a5e7cbcf6e2107c8da8` | GTEx Open Access |
| `CHEMBL_REST_V35` | EBI ChEMBL REST API (16 priority drugs) | `13,713` | `ec2f73270269735c14e2014c5aa4e42affd6a2d4825fbdff0b2adcc2dcf7fefe` | CC BY-SA 3.0 |

## 2. Prior-Phase Datasets Preserved (Phases 0–13)

`GSE191007`, `GSE153670`, `GSE302493`, `DEPMAP_24Q4_PUBLIC` (`CC BY 4.0`), `CCLE_PROTEOMICS_2020`, `PXD016800`, `HPA_ANTIGEN_PANEL` (`CC BY-SA 3.0`), `GSE212591`, `GSE221273`, `GSE78234`, `GSE34880`, `GSE283984`, `GSE225754`, `TAHOE_100M` (`CC0 1.0`). Original raw files and Phase 2–13 manifests (`data/raw/`, `reports/phase2`–`phase13`) remain untouched.

## 3. Access Restrictions & Exclusions

- `CYTOBANK_121064`, `CYTOBANK_121078`, `CYTOBANK_121091`: `BLOCKED` (HTTP 302 login redirect checked `2026-12-19T06:06:10Z`–`13Z`).
- `DRUGBANK_PUBLIC`: `BLOCKED` (academic registration required for full XML).
- `GSE169152`: Quarantined (98.8% corrupted decimals).
- `GSE197215`: Metadata only (`ACCESS_VERIFIED`; 4x ~1.01 GB Seurat `.rds.gz` objects intentionally skipped).
- `GSE225755`: SuperSeries 4.95 GB bigWig tar archive intentionally skipped; integrated via `GSE225752` `narrowPeak.gz` + `GSE225754` RNA.

## 4. Citation Requirements

- `MENDELEY_X6KKJP7XYV` lacks an explicit SPDX tag in the Mendeley API JSON; cite Domizi P et al., *Nat Commun* 2025 (`doi:10.1038/s41467-025-58868-2`, DOI `10.17632/x6kkjp7xyv.1`).
- `GSE153697`: Rabilloud T et al., *Nat Commun* 2021 (`PMID:33558546`).
- `GSE176418`: Knoechel Lab (`PMID:35759797`).
- `GSE235760`: Guerrero Murillo M et al. (`PMID:39471818`).
- `GSE197215`: Fan R et al. (`PMID:35675405`).
- `GTEx v8`: GTEx Consortium, *Science* 2020.
- `ChEMBL`: Zdrazil B et al., *Nucleic Acids Res* 2024.
- `google/cellgemma-e4b`: Apache 2.0, pinned SHA `6212145e0131d3744171739ea5232afc6aaa7c76`.
