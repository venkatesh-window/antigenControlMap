# Phase 45 — Alternative Explanations & Confounder Challenge

**Objective:** Systematically test plausible non-restoration explanations for each leading computational hypothesis using empirical markers already inside `GSE78234` and `GSE214319`, strictly separating **observed data**, **plausible hypotheses**, and **unknowns**.

---

## 1. `Panobinostat -> CD22` (`KOPN-8`, `+0.736` RMA `log2`) & `Panobinostat -> MS4A1` (`KOPN-8`, `+2.796` RMA `log2`)

### Empirical Lineage, Proliferation & Stress-Marker Check (`GSE78234`, `GPL570`, `n=4` paired)

Direct inspection of `GSE78234_series_matrix.txt.gz` + `GPL570.annot.gz` yields an important nuance that argues **against** both a naive `PAX5`-driven lineage-restoration story and an overt acute-apoptosis-only story in `KOPN-8` at `5 nM 24 h`:

| Gene (Role) | `KOPN-8` Delta (`pair_p` / `welch_p`) | `SEM` Delta (`pair_p`) | `REH` Delta (`pair_p`) | `Jurkat` Delta (`pair_p`) |
| --- | --- | --- | --- | --- |
| `PAX5` (B-lineage TF) | **`-0.344`** (`0.0095` / `0.0312`) | `-0.076` (`0.0177`) | `-0.141` (`0.0515`) | `+0.080` (`0.569`) |
| `EBF1` (B-lineage TF) | `-0.027` (`0.759` / `0.667`) | `+0.120` (`0.115`) | `+0.168` (`0.0805`) | `+1.251` (`0.00366`) |
| `IKZF1` (lymphoid TF) | `+0.324` (`0.0567` / `0.0643`) | — | — | — |
| `MYC` (proliferation) | **`-0.265`** (`0.00518` / `0.0211`) | `+0.048` (`0.397`) | `+0.208` (`0.00556`) | `+0.037` (`0.347`) |
| `MKI67` (proliferation) | **`-0.406`** (`0.0196` / `0.283`) | `-0.009` (`0.931`) | `-0.141` (`0.0845`) | `-0.099` (`0.0559`) |
| `CDKN1A` (p21 arrest/stress) | `-0.054` (`0.334` / `0.829`) | **`+0.653`** (`0.00544`) | **`+0.341`** (`0.00538`) | **`+0.685`** (`0.0442`) |
| `PMAIP1` (NOXA apoptosis) | `-0.158` (`0.282` / `0.123`) | — | — | — |
| `BCL2L11` (BIM apoptosis) | `-0.218` (`0.0641` / `0.0473`) | — | — | — |
| `BAX` (apoptosis) | `-0.380` (`0.0105` / `0.0849`) | — | — | — |
| `DDIT3` (CHOP ER stress) | `-0.152` (`0.343` / `0.181`) | — | — | — |

### Ranked Alternative Explanations (Panobinostat)

| Alternative Explanation | Evidence Status in Repository | Assessment |
| --- | --- | --- |
| **1. Broad pan-HDAC chromatin opening / non-specific transcriptional remodeling** | **SUPPORTED (`KOPN-8`: `17.8%` of `54,675` probesets `q < 0.05`)** | **Strongest alternative for `CD22`** (`91.3%` `|delta|` percentile, `+0.736`). Much weaker as a sole explanation for `MS4A1` (`99.8%` percentile, `+2.796`), though still consistent with epigenetic derepression of a silenced locus. |
| **2. Cell-line-specific / `MLL-r` (`t(11;19)`) quirk, NOT general B-ALL effect** | **SUPPORTED (`REH` & `SEM` null; `SEM` had `14.8%` DE probesets yet flat `CD22`/`MS4A1`)** | **High plausibility.** Even the other `MLL-r` line (`SEM`, `t(4;11)`) failed to upregulate `CD22` or `MS4A1` at `5 nM 24 h`, restricting generality to `KOPN-8` pending further models. |
| **3. Non-canonical shift (NOT `PAX5`-mediated B-lineage restoration)** | **SUPPORTED (`PAX5 -0.344`, `CD19 +0.033`, `EBF1 -0.027` in `KOPN-8`)** | Rules out simple `PAX5 -> CD19/CD22/MS4A1` coordinated restoration; suggests locus-specific acetylation, `IKZF1` shift (`+0.324`, NS), or indirect chromatin remodeling. |
| **4. RNA upregulation without cell-surface protein gain** | **UNKNOWN (zero post-tx protein data; `PXD016800` baseline `MS4A1` = ND in `KOPN-8`)** | **Critical unresolved risk.** HDAC inhibitors can alter glycosylation, trafficking, secretion, or protein turnover, decoupling mRNA from CAR-accessible surface density. |
| **5. Viability loss, cell-cycle slowing, or cell-size (`FSC-A`) distortion** | **MIXED / UNKNOWN (`MYC -0.265`, `MKI67 -0.406`, but `CDKN1A/PMAIP1/DDIT3/BCL2L11` not induced in `KOPN-8`)** | No mRNA signature of acute p21/BIM apoptosis burst in `KOPN-8` at `5 nM 24 h` (unlike `CDKN1A` rising in `SEM`/`REH`/`Jurkat`), **but** mRNA cannot substitute for Annexin V/7-AAD viability or `FSC-A` normalization. |
| **6. Off-target / non-HDAC3 pharmacology or microarray artifact** | **UNKNOWN (`MS4A1` `4/4` probesets concordant; `CD22` `3/4` probesets fail gw Welch; `NOT_LISTED_IN_CHEMBL` MoA)** | Low likelihood of single-probe artifact for `MS4A1`; non-trivial chance of variance/pairing artifact for `CD22` (`217422_s_at` gw Welch `0.225`). Panobinostat is a pan-HDAC inhibitor, so attributing effects to `HDAC3` alone is unsupported. |

---

## 2. `Dexamethasone -> CD33` (`GSE214319`, `NALM6 +1.844`, `REH-GCR +2.187`)

### Empirical Stress, Apoptosis & Lineage-Collapse Check (`GSE214319`, `PyDESeq2` Raw Counts)

| Gene (Role) | `NALM6` `LFC` (`padj`) | `REH-WT` `LFC` (`padj`) | `REH-GCR` `LFC` (`padj`) |
| --- | --- | --- | --- |
| Genome-wide `padj < 0.05` (`\|LFC\| >= 1`) | `38.7%` (`17.6%`) | `7.2%` (`0.06%`) | **`61.9%` (`34.4%`)** |
| `TSC22D3` (GILZ GR target) | **`+4.461`** (`1.73e-205`) | `-0.423` (`6.67e-07`) | `+0.469` (`5.75e-08`) |
| `BCL2L11` (BIM pro-apoptotic) | **`+1.571`** (`9.97e-21`) | `+0.117` (`0.515`) | **`+1.740`** (`6.42e-82`) |
| `DDIT4` (REDD1 stress) | **`+0.996`** (`2.10e-11`) | `-0.272` (`6.17e-03`) | **`-2.306`** (`9.92e-145`) |
| `PAX5` (B-lineage TF) | `+0.175` (`0.547`) | `+0.275` (`3.18e-03`) | **`-1.114`** (`6.27e-42`) |
| `EBF1` (B-lineage TF) | **`-0.498`** (`2.45e-03`) | `+0.073` (`0.617`) | **`-1.056`** (`2.18e-39`) |
| `IKZF1` (lymphoid TF) | `-0.149` (`0.511`) | `+0.320` (`2.46e-05`) | **`-1.201`** (`7.17e-50`) |
| `CD19` | `+0.482` (`7.22e-03`; `t_df2` CI crosses `0`!) | `-0.106` (`0.401`) | **`-2.425`** (`7.83e-125`) |
| `CD22` | **`-1.258`** (`6.20e-15`) | `+0.082` (`0.453`) | **`-2.494`** (`1.77e-181`) |

### Ranked Alternative Explanations (Dexamethasone -> CD33)

| Alternative Explanation | Evidence Status in Repository | Assessment |
| --- | --- | --- |
| **1. Steroid-induced B-lineage collapse / apoptosis / global stress response** | **STRONGLY SUPPORTED (`61.9%` DE in `REH-GCR`, `38.7%` in `NALM6`; `BCL2L11`, `PAX5`/`EBF1`/`IKZF1`/`CD19`/`CD22` collapse)** | **Dominant explanation.** Rising low-count `CD33` mRNA is far more parsimoniously interpreted as a byproduct of GR-driven apoptosis, stress, and B-lineage derepression than as a safe antigen-restoration mechanism. |
| **2. Low-count / small-`n` dispersion artifact (`n=2 vs 2`)** | **SUPPORTED (`REH-GCR veh = 16.2` reads, `NALM6 veh = 68.8`; VST paired BH NS in ALL 3 lines; `disp_fit_mean` inflates `NALM6 padj` `14,000x`)** | **High plausibility.** Asymptotic `DESeq2` Wald p-values at `n = 2 vs 2` are anticonservative and disagree with VST paired tests. |
| **3. Artificial `NR3C1`-overexpression model (`REH-GCR`)** | **SUPPORTED (`REH-WT` is flat with `0.06%` `\|LFC\|>=1`; `REH-GCR` engineered OE)** | Limits translational relevance of `REH-GCR` to patients with intact high GR signaling (who also suffer massive `CD19`/`CD22` loss). |
| **4. RNA increase without surface `CD33` protein / viable cells** | **UNKNOWN (`0` post-tx surface assays; `0` viability data)** | Likely severely confounded by glucocorticoid-induced cytotoxicity at `48 h`. |
| **5. Compositional / normalization shift under massive DE (`61.9%`)** | **HIGH METHODOLOGICAL RISK** | Standard `DESeq2` median-of-ratios size-factor normalization assumes most genes are unchanged — violated when **`61.9%`** of genes shift (`34.4%` by `>= 2x`)! Relative `LFC` of low-count transcripts can be distorted without spike-in controls. |

---

## 3. Summary Boundary: Known vs Hypothesized vs Unknown

- **Directly supported by data:** `Panobinostat` elevates `MS4A1` RNA strongly (`+2.796`, `4/4` probesets, paired + Welch) and `CD22` modestly (`+0.736`, paired-only across `3/4` probesets) in `KOPN-8` only; `Dexamethasone` triggers massive transcriptomic collapse (`38.7%` / `61.9%` DE) with `CD19`/`CD22` downregulation alongside low-count `CD33` RNA increase in `n=2` libraries.
- **Hypotheses only:** Epigenetic locus derepression in `KOPN-8` (`MLL-r` context) and translational surface gain.
- **Completely unknown:** Post-treatment surface-protein abundance, drug washout durability, actual viable-cell fraction, spike-in-normalized absolute mRNA changes under massive DE, T-cell fitness impact, and CAR-T cytotoxicity.
