# Drug Route Comparison & Ablation Report — Phase 15

**Compounds Evaluated:** `85` (82 Phase 13 audited + `IBRUTINIB`, `PEVONEDISTAT`, `INGENOL MEBUTATE`)  
**Route 1 (Direct CellGemma Drug-to-Antigen):** **`NOT EXECUTED`** (`0/85` predictions; `0/85` empirical B-ALL RNA cohorts showed FDR < 0.05 positive `CD19` rescue)  
**Route 2 (Drug-to-Regulator-to-Antigen):** `44` `REGULATOR_ROUTE_ONLY_HYPOTHESIS`, `41` `INSUFFICIENT_EVIDENCE`, **`0` `HIGH_CONFIDENCE_TWO_ROUTE`**, **`0` validated CD19-restoring treatments**  
**Artifacts:** `reports/phase15/phase15_drug_route_comparison.csv`, `reports/phase15/phase15_drug_ablation_study.csv`, `reports/phase15/phase15_random_baseline_mc.json`, `reports/phase15/figures/p15_fig2_mc_baseline_and_ablation.png`

## 1. Observed Top-5 / Top-10 Recovery vs 30,000-Draw Monte Carlo Random Baseline

Seeds: `42, 123, 2026` (`10,000` draws/seed = `30,000` total draws per evaluation).

| Benchmark Set | `k / N` | Observed Top-5 (Random Mean, 95% CI) | Empirical `p` (Top-5) | Observed Top-10 (Random Mean, 95% CI) | Empirical `p` (Top-10) | Honest Interpretation |
| --- | --- | --- | ---: | --- | ---: | --- |
| Grade-C Drugs (`IBRUTINIB`, `PEVONEDISTAT`, `INGENOL MEBUTATE`) | `3 / 85` | `2` (`0.1736`, `0–1`) | **`0.0090`** | `2` (`0.3497`, `0–2`) | `0.0364` | **CIRCULARITY WARNING:** Grade-C hypotheses are NOT validated drugs; ablation below proves ChEMBL MoA annotation completeness drives this enrichment! |
| All-5 Benchmark Regulators | `5 / 21` | `2` (`1.1861`, `0–3`) | **`0.3364`** | `3` (`2.3858`, `1–4`) | **`0.4522`** | **NOT statistically better than random** |
| Grade-A Verified Regulators (`NUDT21`, `ZNF143`) | `2 / 21` | `1` (`0.4717`, `0–2`) | **`0.4239`** | `1` (`0.9505`, `0–2`) | **`0.7376`** | **NOT statistically better than random** (`NUDT21 #17` heavily penalized for pan-essentiality!) |

*Scientific takeaway:* Reporting `p = 0.009` without checking circularity or comparing regulators honestly would overstate performance. Against random chance, our current regulator ranking does **not** achieve statistically significant Top-5 enrichment (`p = 0.336–0.424`) because clinical safety/essentiality penalties deliberately push essential hits (`NUDT21`, `CUL1`) downward.

## 2. Leave-One-Component-Out Ablation Studies

### 2.1 Route 2 Drug Ranking (`85` Compounds)

| Ablation | Spearman `rho` vs Full | Bench Top-5 | Bench Top-10 | `IBRUTINIB` Rank | `PEVONEDISTAT` Rank | `INGENOL MEBUTATE` Rank | Top 3 Compounds |
| --- | ---: | --- | --- | ---: | ---: | ---: | --- |
| `full_route2_baseline` | `1.0000` | `2/3` | `2/3` | `3` | `4` | `11` | `TIRABRUTINIB`; `Tirabrutinib (HCl)`; `IBRUTINIB` |
| **`ablate_chembl_moa_differentiation`** | **`0.9102`** | **`0/3`** | **`0/3`** | **`23`** | **`32`** | **`32`** | `TIRABRUTINIB`; `Tirabrutinib (HCl)`; `REMIBRUTINIB` |
| `ablate_normal_tissue_safety` | `0.9724` | `2/3` | `3/3` | `2` | `1` | `10` | `PEVONEDISTAT`; `TIRABRUTINIB`; `Tirabrutinib (HCl)` |
| `ablate_secondary_antigen_penalty` | `0.9987` | `2/3` | `2/3` | `3` | `4` | `11` | `TIRABRUTINIB`; `Tirabrutinib (HCl)`; `IBRUTINIB` |
| `ablate_empirical_exp_bonus` | `1.0000` | `2/3` | `2/3` | `3` | `4` | `11` | `TIRABRUTINIB`; `Tirabrutinib (HCl)`; `IBRUTINIB` |
| `equal_weights_reg_safety` | `0.9746` | `1/3` | `1/3` | `3` | `23` | `31` | `TIRABRUTINIB`; `Tirabrutinib (HCl)`; `IBRUTINIB` |
| **`safety_heavy_weights`** | `0.9519` | **`0/3`** | **`0/3`** | `18` | `28` | `35` | `TIRABRUTINIB`; `Tirabrutinib (HCl)`; `REMIBRUTINIB` |

*Key finding:* Removing ChEMBL MoA differentiation collapses Grade-C recovery from `2/3` to **`0/3`** (`IBRUTINIB #3 -> #23`, `PEVONEDISTAT #4 -> #32`), and `ablate_empirical_exp_bonus` produces **`rho = 1.0000`** because **zero** compounds have statistically significant empirical B-ALL `CD19` RNA rescue.

### 2.2 Six-Pillar Regulator Ranking (`21` Regulators)

| Ablation | Spearman `rho` vs Full | Bench Top-5 | Bench Top-10 | Top 3 Regulators |
| --- | ---: | --- | --- | --- |
| `full_6pillar` | `1.0000` | `2/5 (GradeA 1/2)` | `3/5` | `PAX5`; `EBF1`; `BTK` |
| `drop_p1_mechanism` | `0.9818` | `2/5 (GradeA 1/2)` | `3/5` | `PAX5`; `EBF1`; `BTK` |
| **`drop_p2_regulator`** | `0.9038` | **`1/5 (GradeA 0/2)`** | `2/5` | `PAX5`; `EBF1`; `BTK` |
| `drop_p3_protein` | `0.9727` | `2/5 (GradeA 1/2)` | `3/5` | `PAX5`; `EBF1`; `BTK` |
| **`drop_p4_safety`** | `0.8818` | `2/5 (GradeA 1/2)` | **`4/5`** | **`ZNF143`**; `PAX5`; `EBF1` |
| `drop_p5_escape` | `0.9779` | `2/5 (GradeA 1/2)` | `3/5` | `PAX5`; `EBF1`; `BTK` |
| `drop_p6_validation` | `0.8896` | `2/5 (GradeA 1/2)` | `3/5` | `PAX5`; `EBF1`; `BTK` |

*Key finding:* `drop_p4_safety` promotes pan-essential `ZNF143` to `#1` and lifts Top-10 recovery to `4/5`, while `drop_p2_regulator` drops Grade-A Top-5 recovery to `0/2`.

## 3. Conclusion

No drug in this repository is a validated `CD19`-restoring treatment. Route 1 (`CellGemma`) remains unexecuted, empirical B-ALL RNA cohorts yield `0` FDR < 0.05 `CD19` rescue hits, and Route 2 top hits reflect mechanistic/MoA curation priority — hypotheses strictly for prospective wet-lab screening (`WL-01` to `WL-05`).
