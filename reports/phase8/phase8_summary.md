# Phase 8 Target-Visibility Closure, Cloud Readiness & Conventional B-ALL Benchmark Summary

- **Generated UTC:** 2026-12-14T06:15:35Z
- **Platform:** `local_cpu_or_workstation` (`No CUDA GPU`) | **Cloud Inference:** `deferred` (`0/13`)
- **CD19 Target Visibility Solution (top_k=1000 Official Spec):** Primary baseline `GSE153670_PreCART19_BM_RAW (Primary Pre-CART19 (ENSIGN/ELIANA) B-ALL bone marrow blasts (n=27))` puts `CD19` natively at rank `#325` (`jurkat`) / `#356` (`tahoe`), plus `CD22` & `CD79A` inside `top_k=1000`. Relapse/diluted baselines (`GSE191007 pooled #1,646`, `GSE153697 T1-CD19neg #4,820`) remain outside official `top_k=1000`.
- **Official Top-1,000 Visible Baselines Found (`6`):** `GSE153670_PreCART19_BM_RAW`, `GSE191007_NALM6_ROSA_RAW`, `GSE153697_T1-CD19pos_RAW`, `GSE221273_12lines_Ctrl_RAW`, `GSE221273_Nalm6_Ctrl_RAW`, `GSE302493_PDX_CD44pos_RAW`
- **Conventional Non-CellGemma Benchmark Highlights:**
  - `GSE153670` Pre-CART19 marrow (`n=27`): `EBF1` (`rho=+0.577, FDR=0.023`), `PAX5` (`rho=+0.562, FDR=0.025`), `SPPL3` (`rho=+0.559, FDR=0.025`) track `CD19`; strictly filtered `DepMap B-ALL` (`n=28`) confirms B-ALL Chronos lethality for `PAX5 (-0.806)`, `EBF1 (-1.052)`, `SRSF3 (-2.778)`, vs near-neutral `CD81 (-0.044)`, `BTK (-0.011)`, `SPPL3 (-0.095)`.
  - `Matched RNA->Total Protein (CCLE) vs Surface Epitope (AbSeq)`: Lymphoid `CD22` (`rho=+0.895, FDR=4.5e-6`) and `CD19` (`rho=+0.667`) correlate strongly with whole-cell lysate yet remain weak against single-cell surface epitope (`AbSeq CD19 rho=+0.125`, `CD22 rho=+0.011`).
  - `Secondary Trade-Offs`: `MI-2` (`GSE221273`, `n=12`) causes collateral `CD22/MS4A1/CD72/CD79A` loss without `CD19` gain; `Decitabine` (`GSE212591`, `n=6`) induces `MS4A1 (+1.760)` and checkpoint `CD276 (+1.302)` without significant `CD19` gain (`+0.219, FDR=0.247`).
