# Phase 50 — Experimental Readiness, Flow Pipeline, Concordance & L0-L7 Report

**Base Commit:** `f3a8035853e4e014973fc8dde6e97fe88fe1a062` (`f3a8035`)  
**Experimental Status:** **`AWAITING_REAL_EXPERIMENTAL_DATA`** (`0` post-treatment FCS/flow, washout, or CAR-T assays available publicly or locally)  
**Preservation Guarantee:** Frozen Phase 29–49 outputs untouched (`21` manifests, `355` OK, `0` bad, `0` missing).  
**CellGemma Weight:** `0.00`

## 1. Public Flow / Surface-Protein Search Result

Fresh cross-repository queries across **Zenodo**, **Figshare**, **GEO** (epigenetic/rituximab/CAR-T/density terms), **EuropePMC** (`Quantibrite`/`MESF`/`bryostatin`), and **FlowRepository** (connection timed out; recorded honestly) located **0 public post-treatment HDACi B-ALL `.fcs` or calibrated MESF surface-antigen datasets**.

- Excluded out-of-context hits: `GSE289928` (AML `CD33` + decitabine), `GSE59308`/`GSE27226` (DLBCL), `Zenodo 18952693` (baseline `FOXF1/FENDRR` B-ALL RNA).
- Methodological literature context only: `PMID: 32193224` (CAR-T antigen-density tuning), `PMID: 29155426` (`CD22` CAR-T in B-ALL).

## 2. Implemented Technical Capabilities (Ready for Real Lab FCS/CSV Data)

- Pure-Python **FCS 2.0/3.0/3.1 binary parser** + spillover/compensation matrix validator + inverse compensation + singlet/live-dead gating + Quantibrite/MESF log-log regression (`R^2 >= 0.98`) + biological-replicate aggregation (`src/pipeline/phase50/flow_cytometry.py`).
- **Matched RNA-protein concordance** & **5-class washout durability classifier** (`src/pipeline/phase50/rna_protein_and_washout.py`).
- **Viability-aware dose selector** (rejects `<70%` viability or `>=25%` collateral `CD19`/`PAX5` loss) + **10-marker collateral/identity monitor** + **4-layer normal-tissue safety table** (`src/pipeline/phase50/experimental_program.py`).
- **4-factor carryover-controlled CAR-T analyzer** + strict **experimental outcome classifier** (RNA-only can never be experimental success!) + **non-executing lab upload validator** (`src/pipeline/phase50/cart_and_ingestion.py`).

## 3. Separate Phase 50 L0-L7 Priority Decisions (No Auto-Promotion)

| Candidate | Level | Decision | Scope | Status Changed vs P49? |
| --- | --- | --- | --- | --- |
| `P50::ENTINOSTAT::CD22` | **`L1`** | **`GO`** | `GO_PROSPECTIVE_LAB_TEST_ONLY` | `False` |
| `P50::ROMIDEPSIN::CD22` | **`L1`** | **`GO`** | `GO_PROSPECTIVE_LAB_TEST_ONLY` | `False` |
| `P50::PANOBINOSTAT::MS4A1` | **`L1`** | **`HOLD`** | `HOLD_PENDING_HETEROGENEITY_AND_COLLATERAL` | `False` |
| `P50::PANOBINOSTAT::CD22` | **`L0`** | **`HOLD`** | `HOLD_SECONDARY_CO_READOUT` | `False` |
| `P50::DEXAMETHASONE::CD33` | **`L0`** | **`NO-GO`** | `NO-GO_SAFETY_AND_COLLATERAL` | `False` |

## 4. Real-Data Summary & Figures

- Local real RNA-protein pairings cataloged: `15` (post-drug flow: `0`).
- Collateral/identity HDACi contexts monitored: `15`.
- `GSE302493` baseline single-cell median RNA-vs-AbSeq `rho`: `0.1765` (max dropout gap `+85.94 pp`).
- Figures (`reports/phase50/figures/`):
  - `reports/phase50/figures/fig1_phase50_real_rna_vs_abseq_decoupling.png`
  - `reports/phase50/figures/fig2_phase50_collateral_identity_tradeoff.png`
  - `reports/phase50/figures/fig3_phase50_l0_l7_readiness_gap.png`

## 5. Final Proof Still Required in the Wet Lab

1. Increased target-antigen expression (matched RNA + replicates).
2. Increased **and durable post-washout** calibrated cell-surface antigen abundance (`MESF`/`ABC`).
3. Improved CAR-T recognition and functional killing free of direct drug toxicity or drug carryover.
