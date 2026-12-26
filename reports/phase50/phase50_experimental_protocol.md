# Phase 50 — Executable Wet-Lab Validation Protocol (Flow, Washout & Carryover-Controlled CAR-T)

**Status:** `READY_FOR_QUALIFIED_LAB_EXECUTION — AWAITING_REAL_EXPERIMENTAL_DATA`  
**Minimum Biological Replicates:** `n >= 3` independent biological replicates (`n = 4` preferred where feasible); technical triplicates are NEVER treated as biological replicates.

## 1. Predefined Primary Endpoints (Locked Before Real Data Analysis)

- **`EP1_SURFACE_DENSITY`** (`L4`): Calibrated MESF (or ABC) log2FC >= +0.585 (1.5x) vs matched vehicle at live-singlet viability >= 70% (paired/Welch BH q < 0.05 across n>=3 bio reps).
- **`EP2_PCT_POSITIVE`** (`L4`): Background-subtracted FMO-gated % antigen-positive increase >= +20 percentage points across n>=3 bio reps.
- **`EP3_WASHOUT_DURABILITY`** (`L5`): >=50% of endpoint MESF gain AND log2FC >= +0.585 retained >=24 h post-washout at viability >= 70%.
- **`EP4_CART_FUNCTIONAL`** (`L6`): Net immune killing DiD (CAR-T - UTD) >= +10 pp vs vehicle across >=2 independent donors, KO-NEG excess <= +10 pp, carryover excess <= +5 pp.
- **`EP5_COLLATERAL_GUARD`** (`GATE_MODIFIER`): No severe collateral loss (CD19, PAX5, EBF1, CD79A drop <= -0.5 log2 or >=25% surface loss) and no unflagged myeloid CD33 shift.

## 2. Candidate-Specific Model & Dose-Time Matrix

| Candidate | Discovery | Replication | Negative / Sentinel | KO Control | Dose Range | Time & Washout | Bio Reps |
| --- | --- | --- | --- | --- | --- | --- | ---: |
| `P50::ENTINOSTAT::CD22` | NALM6 WT | NALM6 TP53-KO; KOPN-8 | RCH-ACV (expected weak/null comparator) | NALM6 CD22-KO | 0 (DMSO); 50; 150; 500; 1500; 5000 nM | 6; 16; 24; 48 h + 24/48/72 h washout | 4 |
| `P50::ROMIDEPSIN::CD22` | NALM6 WT | NALM6 TP53-KO; KOPN-8 | RCH-ACV WT & TP53-KO (proven GSE234091 non-responder!) | NALM6 CD22-KO | 0 (DMSO); 0.25; 0.5; 1; 2; 5; 10 nM | 6; 16; 24 h + 24/48 h washout | 4 |
| `P50::PANOBINOSTAT::MS4A1` | KOPN-8 | TOM-1 (6h trend); primary PDX if available | REH; SEM; RS4;11 (collateral-loss sentinel!) | KOPN-8 MS4A1-KO | 0 (DMSO); 0.5; 1; 2.5; 5; 10; 25 nM | 6; 24; 48 h + 24/48/72 h washout | 4 |
| `P50::PANOBINOSTAT::CD22` | KOPN-8 (co-readout ONLY) | NALM6 (comparator vs class-I) | REH; SEM; RS4;11 | CD22-KO | Co-measured inside Panobinostat MS4A1 panel | 6; 24; 48 h + washout | 4 |
| `P50::DEXAMETHASONE::CD33` | NONE (NEGATIVE/COLLATERAL CONTROL ONLY) | N/A | NALM6 (GSE215385 failed repl.); REH-GCR (CD19/CD22 loss) | CD33-KO | 0 (EtOH/DMSO); 5; 50 nM (sentinel control only) | 24 h | 3 |

## 3. Flow-Cytometry, Compensation & Calibration Checklist

1. Record cytometer, antibody clones, lots, fluorochromes, and FCS SHA-256 in `templates/fcs_sample_manifest_template.csv`.
2. Acquire unstained cells, single-stain compensation controls, and FMO controls for every target (`CD19`, `CD22`, `MS4A1`, `CD33`, `CD276`, `CD79A`, `CD72`, `CD81`, `CD38`, `GPNMB`).
3. Acquire Quantibrite/MESF calibration beads (`templates/calibration_beads_template.csv`); require regression `R^2 >= 0.98` before reporting calibrated antigen density (otherwise report ordinary MFI only!).
4. Gate singlets (`FSC-A/FSC-H` linear window) -> live singlets (`viability >= 70%`, `>= 10,000` live singlets) -> target population.

## 4. Drug Washout & CAR-T Carryover Control Strategy

- Measure endpoint surface density -> perform 2x PBS wash -> culture drug-free for `24 h`, `48 h`, and `72 h` with viability monitoring.
- Before CAR-T co-culture (`CD22`, `CD19`, and dual `CD19/CD22` CAR-T across `>= 2` donors), include ALL mandatory controls:
  - Untreated targets, vehicle-pretreated targets, drug-washout targets, `KO-NEG` targets (drug vs vehicle), `UTD` T cells, `CAR-T-only` wells, direct-drug-only cytotoxicity wells, and **conditioned washout supernatant carryover control** (excess lysis must be `<= +5 pp`).

## 5. Validated Handoff Templates (`reports/phase50/templates/`)

- `reports/phase50/templates/fcs_sample_manifest_template.csv`
- `reports/phase50/templates/calibration_beads_template.csv`
- `reports/phase50/templates/flow_surface_panel_template.csv`
- `reports/phase50/templates/cart_carryover_coculture_template.csv`
