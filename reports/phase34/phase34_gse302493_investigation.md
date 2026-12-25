# Phase 34 — `GSE302493` Investigation & Isolated Baseline Preprocessing

**Workflow Script Created:** [gse302493_abseq_prep.py](file:///c:/Users/gsven/antigenControlMap/src/pipeline/phase34/gse302493_abseq_prep.py)  
**Isolated Outputs Generated:**
- [gse302493_baseline_abseq_rna_concordance.csv](file:///c:/Users/gsven/antigenControlMap/reports/phase34/gse302493_baseline_abseq_rna_concordance.csv) (`14` rows)
- [gse302493_baseline_summary.json](file:///c:/Users/gsven/antigenControlMap/reports/phase34/gse302493_baseline_summary.json)

**Integration Boundary:** Strictly isolated under `reports/phase34/`. **NOT** merged into Phase 29 tables and **NOT** post-treatment antigen restoration.

---

## 1. Archive & Metadata Inventory (`13` GSMs Total)

- **Title:** *"Differentiation hierarchy in adult B-cell acute lymphoblastic leukemia at clonal resolution"* (BD Rhapsody WTA v1.10.1, GRCh38 / GENCODE v29).
- **Paired CITE-seq / AbSeq PDX samples processed locally (`PDLTC-CR`, `1` human donor, `2` NSG mice, unperturbed baseline):**
  - `GSM9104967` (`ALL-CR-72`, `M72`): `65,209,698` B, **`21,706` cells**, `23,801` columns (`51` `pAbO` AbSeq tags + `23,749` WTA mRNA cols), median `5,154` mRNA UMI/cell.
  - `GSM9104969` (`ALL-CR-73`, `M73`): `54,154,029` B, **`21,293` cells**, `23,650` columns (`51` `pAbO` AbSeq tags + `23,598` WTA mRNA cols), median `3,890` mRNA UMI/cell.
- **Unprocessed sorted bulk matrix (documented, not drug-perturbed):**
  - `GSE302493_Matrix_all_samples.csv.gz` (`12,260,336` B, semicolon-delimited, `24` columns, `20,704` gene rows; `G1-neg_1..3` vs `G1-pos_1..3`, `CD44`-sorted `PDLTC-CR` mice `#60/#62/#63`, `GSM9773614–GSM9773619`).
- **Panel overlap with `pAbO` AbSeq tags:**
  - **Present (`6` genes / `7` epitopes):** `CD19:SJ25C1`, `CD22`, `CD33:WM53`, `CD38`, `CD81`, `CD44:G44-26`, `CD44:L178`.
  - **Absent from AbSeq panel (`5` genes):** `MS4A1` (`CD20`), `CD276`, `CD79A`, `CD72`, `GPNMB`.
- **Treatment / control conditions:** **NONE** (`UNPERTURBED_BASELINE_PDX`). `is_post_treatment_restoration_assay = False`.

---

## 2. Verified Baseline PDX Surface AbSeq vs RNA Results (`42,999` cells)

| Mouse (`GSM`) | Gene / Epitope | AbSeq CLR Mean | AbSeq `%` Nonzero | RNA `log1p(CP10K)` Mean | RNA `%` Nonzero | Within-Sample Spearman `rho` |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `M72` (`GSM9104967`) | `CD19:SJ25C1` | `+0.4977` | `98.45%` | `0.2500` | `22.12%` | **`+0.1224`** |
| `M73` (`GSM9104969`) | `CD19:SJ25C1` | `+0.6234` | `99.04%` | `0.2174` | `16.33%` | **`+0.1074`** |
| `M72` (`GSM9104967`) | `CD22` | `-1.2608` | `43.26%` | `0.2338` | `20.09%` | **`-0.0215`** |
| `M73` (`GSM9104969`) | `CD22` | `-1.2685` | `45.81%` | `0.1356` | `10.42%` | **`-0.0297`** |
| `M72` (`GSM9104967`) | `CD33:WM53` | `-0.3697` | `87.86%` | `0.0072` | `0.73%` | **`+0.0453`** |
| `M73` (`GSM9104969`) | `CD33:WM53` | `-0.3115` | `89.30%` | `0.0138` | `1.13%` | **`+0.0575`** |
| `M72` (`GSM9104967`) | `CD38` | `+3.1472` | `100.00%` | `0.8077` | `58.83%` | `+0.1292` |
| `M73` (`GSM9104969`) | `CD38` | `+3.2834` | `100.00%` | `0.7831` | `51.56%` | `+0.1405` |
| `M72` (`GSM9104967`) | `CD81` | `+4.0652` | `100.00%` | `1.4939` | `82.96%` | `+0.0950` |
| `M73` (`GSM9104969`) | `CD81` | `+4.2070` | `100.00%` | `1.6020` | `80.90%` | `+0.0930` |
| `M72` (`GSM9104967`) | `CD44:G44-26` | `-1.7029` | `0.88%` | `0.1408` | `11.94%` | `-0.0797` |
| `M72` (`GSM9104967`) | `CD44:L178` | `+0.5453` | `94.49%` | `0.1408` | `11.94%` | `+0.4436` |
| `M73` (`GSM9104969`) | `CD44:G44-26` | `-1.7513` | `0.97%` | `0.1652` | `11.89%` | `-0.0825` |
| `M73` (`GSM9104969`) | `CD44:L178` | `+0.8164` | `95.99%` | `0.1652` | `11.89%` | `+0.4038` |

**Scientific caution:** Baseline `PDLTC-CR` reinforces that **steady-state mRNA correlates poorly with surface epitope detection** (near-zero `CD22` `rho = -0.022 / -0.030`; sparse `CD33` RNA `0.73–1.13%` despite `87.9–89.3%` `WM53` AbSeq counts; sharp `CD44` clone divergence between `L178` and `G44-26`). `n=1` human donor across `2` mice; cells are **not** independent biological replicates.
