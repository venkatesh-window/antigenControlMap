"""Deterministic CPU-only orchestrator for Phase 50 experimental readiness & validation."""

from __future__ import annotations

import datetime
import json
from pathlib import Path
from typing import Any

import pandas as pd

from src.pipeline.phase46_47.qc_controls import _extract_hash_entries
from src.pipeline.phase49.dataset_discovery import sha256_file
from src.pipeline.phase50.decisions_and_stats import PREDEFINED_PRIMARY_ENDPOINTS, build_phase50_priority_decisions
from src.pipeline.phase50.experimental_program import (
    build_collateral_identity_monitor,
    build_experimental_validation_program,
    build_phase50_four_layer_safety_table,
)
from src.pipeline.phase50.figures import generate_phase50_figures
from src.pipeline.phase50.flow_cytometry import write_flow_templates
from src.pipeline.phase50.rna_protein_and_washout import build_real_local_rna_protein_concordance


def _verify_historical_manifests(root: Path) -> dict[str, int]:
    targets = sorted(
        mf for mf in (root / "reports").glob("phase*/*manifest*.json")
        if mf.parent.name != "phase50" and (
            mf.parent.name == "phase46_47"
            or (mf.parent.name.replace("phase", "").isdigit() and int(mf.parent.name.replace("phase", "")) >= 27)
        )
    )
    for extra in (
        root / "reports" / "phase28" / "phase28_provenance_report.json",
        root / "reports" / "phase29" / "phase29_provenance_report.json",
    ):
        if extra.exists() and extra not in targets:
            targets.append(extra)
    ok = bad = miss = 0
    for mf in targets:
        ents: list[tuple[str, str]] = []
        _extract_hash_entries(json.loads(mf.read_text(encoding="utf-8")), ents)
        for rel, exp in dict.fromkeys(ents):
            p = root / rel
            if not p.exists():
                p = mf.parent / rel if (mf.parent / rel).exists() else p
            if not p.exists():
                miss += 1
            elif sha256_file(p) == exp:
                ok += 1
            else:
                bad += 1
    return {"manifests_checked": len(targets), "ok": ok, "bad": bad, "missing": miss}


def _write_protocol_and_report(
    out_dir: Path,
    *,
    summary: dict[str, Any],
    prog_df: pd.DataFrame,
    dec_df: pd.DataFrame,
    coll_df: pd.DataFrame,
    fig_names: list[str],
    templates: list[str],
) -> None:
    proto = [
        "# Phase 50 — Executable Wet-Lab Validation Protocol (Flow, Washout & Carryover-Controlled CAR-T)",
        "",
        "**Status:** `READY_FOR_QUALIFIED_LAB_EXECUTION — AWAITING_REAL_EXPERIMENTAL_DATA`  ",
        "**Minimum Biological Replicates:** `n >= 3` independent biological replicates (`n = 4` preferred where feasible); technical triplicates are NEVER treated as biological replicates.",
        "",
        "## 1. Predefined Primary Endpoints (Locked Before Real Data Analysis)",
        "",
    ]
    for ep in PREDEFINED_PRIMARY_ENDPOINTS:
        proto.append(f"- **`{ep['endpoint_id']}`** (`{ep['level_unlocked']}`): {ep['definition']}")
    proto += [
        "",
        "## 2. Candidate-Specific Model & Dose-Time Matrix",
        "",
        "| Candidate | Discovery | Replication | Negative / Sentinel | KO Control | Dose Range | Time & Washout | Bio Reps |",
        "| --- | --- | --- | --- | --- | --- | --- | ---: |",
    ]
    for r in prog_df.itertuples():
        proto.append(
            f"| `{r.candidate_id}` | {r.discovery_model} | {r.independent_replication_models} | {r.negative_or_sentinel_models} | {r.antigen_negative_ko_control} | {r.dose_range_literature_informed} | {r.time_and_washout_points} | {r.bio_reps_preferred} |"
        )
    proto += [
        "",
        "## 3. Flow-Cytometry, Compensation & Calibration Checklist",
        "",
        "1. Record cytometer, antibody clones, lots, fluorochromes, and FCS SHA-256 in `templates/fcs_sample_manifest_template.csv`.",
        "2. Acquire unstained cells, single-stain compensation controls, and FMO controls for every target (`CD19`, `CD22`, `MS4A1`, `CD33`, `CD276`, `CD79A`, `CD72`, `CD81`, `CD38`, `GPNMB`).",
        "3. Acquire Quantibrite/MESF calibration beads (`templates/calibration_beads_template.csv`); require regression `R^2 >= 0.98` before reporting calibrated antigen density (otherwise report ordinary MFI only!).",
        "4. Gate singlets (`FSC-A/FSC-H` linear window) -> live singlets (`viability >= 70%`, `>= 10,000` live singlets) -> target population.",
        "",
        "## 4. Drug Washout & CAR-T Carryover Control Strategy",
        "",
        "- Measure endpoint surface density -> perform 2x PBS wash -> culture drug-free for `24 h`, `48 h`, and `72 h` with viability monitoring.",
        "- Before CAR-T co-culture (`CD22`, `CD19`, and dual `CD19/CD22` CAR-T across `>= 2` donors), include ALL mandatory controls:",
        "  - Untreated targets, vehicle-pretreated targets, drug-washout targets, `KO-NEG` targets (drug vs vehicle), `UTD` T cells, `CAR-T-only` wells, direct-drug-only cytotoxicity wells, and **conditioned washout supernatant carryover control** (excess lysis must be `<= +5 pp`).",
        "",
        "## 5. Validated Handoff Templates (`reports/phase50/templates/`)",
        "",
    ] + [f"- `reports/phase50/templates/{t}`" for t in templates]
    (out_dir / "phase50_experimental_protocol.md").write_text("\n".join(proto) + "\n", encoding="utf-8")

    rep = [
        "# Phase 50 — Experimental Readiness, Flow Pipeline, Concordance & L0-L7 Report",
        "",
        "**Base Commit:** `f3a8035853e4e014973fc8dde6e97fe88fe1a062` (`f3a8035`)  ",
        "**Experimental Status:** **`AWAITING_REAL_EXPERIMENTAL_DATA`** (`0` post-treatment FCS/flow, washout, or CAR-T assays available publicly or locally)  ",
        f"**Preservation Guarantee:** Frozen Phase 29–49 outputs untouched (`{summary['historical_manifests']['manifests_checked']}` manifests, `{summary['historical_manifests']['ok']}` OK, `{summary['historical_manifests']['bad']}` bad, `{summary['historical_manifests']['missing']}` missing).  ",
        "**CellGemma Weight:** `0.00`",
        "",
        "## 1. Public Flow / Surface-Protein Search Result",
        "",
        "Fresh cross-repository queries across **Zenodo**, **Figshare**, **GEO** (epigenetic/rituximab/CAR-T/density terms), **EuropePMC** (`Quantibrite`/`MESF`/`bryostatin`), and **FlowRepository** (connection timed out; recorded honestly) located **0 public post-treatment HDACi B-ALL `.fcs` or calibrated MESF surface-antigen datasets**.",
        "",
        "- Excluded out-of-context hits: `GSE289928` (AML `CD33` + decitabine), `GSE59308`/`GSE27226` (DLBCL), `Zenodo 18952693` (baseline `FOXF1/FENDRR` B-ALL RNA).",
        "- Methodological literature context only: `PMID: 32193224` (CAR-T antigen-density tuning), `PMID: 29155426` (`CD22` CAR-T in B-ALL).",
        "",
        "## 2. Implemented Technical Capabilities (Ready for Real Lab FCS/CSV Data)",
        "",
        "- Pure-Python **FCS 2.0/3.0/3.1 binary parser** + spillover/compensation matrix validator + inverse compensation + singlet/live-dead gating + Quantibrite/MESF log-log regression (`R^2 >= 0.98`) + biological-replicate aggregation (`src/pipeline/phase50/flow_cytometry.py`).",
        "- **Matched RNA-protein concordance** & **5-class washout durability classifier** (`src/pipeline/phase50/rna_protein_and_washout.py`).",
        "- **Viability-aware dose selector** (rejects `<70%` viability or `>=25%` collateral `CD19`/`PAX5` loss) + **10-marker collateral/identity monitor** + **4-layer normal-tissue safety table** (`src/pipeline/phase50/experimental_program.py`).",
        "- **4-factor carryover-controlled CAR-T analyzer** + strict **experimental outcome classifier** (RNA-only can never be experimental success!) + **non-executing lab upload validator** (`src/pipeline/phase50/cart_and_ingestion.py`).",
        "",
        "## 3. Separate Phase 50 L0-L7 Priority Decisions (No Auto-Promotion)",
        "",
        "| Candidate | Level | Decision | Scope | Status Changed vs P49? |",
        "| --- | --- | --- | --- | --- |",
    ]
    for r in dec_df.itertuples():
        rep.append(f"| `{r.phase50_candidate_id}` | **`{r.evidence_level_code}`** | **`{r.decision}`** | `{r.decision_scope}` | `{r.status_changed_from_p49}` |")
    rep += [
        "",
        f"## 4. Real-Data Summary & Figures",
        "",
        f"- Local real RNA-protein pairings cataloged: `{summary['rna_protein_summary']['n_real_pairings']}` (post-drug flow: `0`).",
        f"- Collateral/identity HDACi contexts monitored: `{len(coll_df)}`.",
        f"- `GSE302493` baseline single-cell median RNA-vs-AbSeq `rho`: `{summary['rna_protein_summary']['gse302493_median_rna_adt_rho']}` (max dropout gap `+{summary['rna_protein_summary']['gse302493_max_dropout_gap_pp']} pp`).",
        "- Figures (`reports/phase50/figures/`):",
    ] + [f"  - `reports/phase50/figures/{fn}`" for fn in fig_names] + [
        "",
        "## 5. Final Proof Still Required in the Wet Lab",
        "",
        "1. Increased target-antigen expression (matched RNA + replicates).",
        "2. Increased **and durable post-washout** calibrated cell-surface antigen abundance (`MESF`/`ABC`).",
        "3. Improved CAR-T recognition and functional killing free of direct drug toxicity or drug carryover.",
    ]
    (out_dir / "phase50_scientific_report.md").write_text("\n".join(rep) + "\n", encoding="utf-8")


def run_phase50_pipeline(repo_root: Path | None = None) -> dict[str, Any]:
    root = repo_root or Path(__file__).resolve().parents[3]
    out_dir = root / "reports" / "phase50"
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir = out_dir / "figures"
    tpl_dir = out_dir / "templates"

    prog_df = build_experimental_validation_program()
    rna_prot_df, rna_prot_sum = build_real_local_rna_protein_concordance(root)
    coll_df = build_collateral_identity_monitor(root)
    safety_df = build_phase50_four_layer_safety_table(root)
    dec_df = build_phase50_priority_decisions(root)
    inv_df = pd.DataFrame([
        {"source": "Zenodo API", "queries": 5, "post_tx_hdaci_ball_surface_found": 0, "status": "CHECKED (1 timeout: entinostat CD22)", "notes": "Only baseline FOXF1/FENDRR RNA (18952693) & unrelated pubs."},
        {"source": "Figshare API", "queries": 1, "post_tx_hdaci_ball_surface_found": 0, "status": "CHECKED", "notes": "No raw post-drug HDACi flow datasets."},
        {"source": "NCBI GEO (new terms)", "queries": 4, "post_tx_hdaci_ball_surface_found": 0, "status": "CHECKED", "notes": "GSE289928 (AML CD33+Decitabine) and GSE59308/GSE27226 (DLBCL) excluded as wrong disease."},
        {"source": "EuropePMC (MESF/Quantibrite/bryostatin)", "queries": 4, "post_tx_hdaci_ball_surface_found": 0, "status": "CHECKED", "notes": "Methodological refs PMID 32193224, PMID 29155426 noted (zero raw post-drug FCS)."},
        {"source": "FlowRepository", "queries": 1, "post_tx_hdaci_ball_surface_found": 0, "status": "UNREACHABLE_TIMEOUT", "notes": "public_experiment_list timed out; honestly recorded."},
        {"source": "Local repo FCS scan (data/)", "queries": 1, "post_tx_hdaci_ball_surface_found": 0, "status": "CHECKED", "notes": "0 .fcs files present locally."},
        {"source": "GSE302493 (local, P49)", "queries": 1, "post_tx_hdaci_ball_surface_found": 0, "status": "VERIFIED_BASELINE_ONLY", "notes": "21,522 untreated PDLTC cells, real baseline BD AbSeq (CD19/CD22/CD33/CD38/CD81)."},
        {"source": "MENDELEY_X6KKJP7XYV (local, P14)", "queries": 1, "post_tx_hdaci_ball_surface_found": 0, "status": "VERIFIED_PRE_RELAPSE_ONLY", "notes": "3 patient pre/relapse pairs RNA vs AbSeq (non-HDACi)."},
    ])
    templates = write_flow_templates(tpl_dir)

    tables = {
        "phase50_experimental_program.csv": prog_df,
        "phase50_rna_protein_concordance.csv": rna_prot_df,
        "phase50_collateral_identity_monitor.csv": coll_df,
        "phase50_four_layer_safety.csv": safety_df,
        "phase50_l0_l7_priority_decisions.csv": dec_df,
        "phase50_public_flow_dataset_inventory.csv": inv_df,
        "phase50_predefined_endpoints.csv": pd.DataFrame(PREDEFINED_PRIMARY_ENDPOINTS),
    }
    for fn, df in tables.items():
        df.to_csv(out_dir / fn, index=False)

    fig_names = generate_phase50_figures(fig_dir, rna_prot_df=rna_prot_df, collateral_df=coll_df, decisions_df=dec_df)
    hist = _verify_historical_manifests(root)

    qc_checks = [
        {"rule": "p50_01_historical_manifests_intact", "passed": hist["bad"] == 0 and hist["missing"] == 0 and hist["ok"] >= 350},
        {"rule": "p50_02_zero_cellgemma_weight", "passed": bool((dec_df["cellgemma_weight"] == 0.0).all())},
        {"rule": "p50_03_no_experimental_success_without_data", "passed": bool((~dec_df["experimental_success_proven"]).all())},
        {"rule": "p50_04_no_l4_to_l7_without_experiments", "passed": bool(not dec_df["evidence_level_code"].isin(["L4", "L5", "L6", "L7"]).any())},
        {"rule": "p50_05_five_priority_candidates_evaluated", "passed": len(dec_df) == 5 and len(prog_df) == 5},
        {"rule": "p50_06_no_auto_promotion_vs_p49", "passed": bool((~dec_df["status_changed_from_p49"]).all())},
        {"rule": "p50_07_four_layer_safety_separated", "passed": len(safety_df) == 7 and bool((safety_df["layer3_drug_induced_normal_cell_changes"] == "NOT_EXPERIMENTALLY_MEASURED").all())},
        {"rule": "p50_08_post_tx_flow_marked_zero", "passed": rna_prot_sum["post_treatment_drug_flow_pairings"] == 0},
        {"rule": "p50_09_templates_created", "passed": len(templates) == 4},
        {"rule": "p50_10_figures_created", "passed": len(fig_names) == 3},
    ]

    summary = {
        "phase": "phase50",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "phase29_to_phase49_frozen_modified": False,
        "experimental_data_status": "AWAITING_REAL_EXPERIMENTAL_DATA",
        "cellgemma_weight": 0.0,
        "rna_protein_summary": rna_prot_sum,
        "templates": templates,
        "figures": fig_names,
        "historical_manifests": hist,
        "qc_passed": sum(1 for c in qc_checks if c["passed"]),
        "qc_total": len(qc_checks),
        "all_qc_passed": all(c["passed"] for c in qc_checks),
        "qc_checks": qc_checks,
    }
    (out_dir / "phase50_summary.json").write_text(json.dumps(summary, indent=2, default=str) + "\n", encoding="utf-8")
    _write_protocol_and_report(out_dir, summary=summary, prog_df=prog_df, dec_df=dec_df, coll_df=coll_df, fig_names=fig_names, templates=templates)

    entries = []
    for p in sorted(out_dir.rglob("*")):
        if p.is_file() and p.name != "phase50_manifest.json":
            entries.append({"path": p.relative_to(root).as_posix(), "bytes": p.stat().st_size, "sha256": sha256_file(p)})
    manifest = {"phase": "phase50", "generated_utc": summary["generated_utc"], "n_artifacts": len(entries), "artifacts": entries}
    (out_dir / "phase50_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    s = run_phase50_pipeline()
    print(json.dumps({k: v for k, v in s.items() if k != "qc_checks"}, indent=2, default=str))
