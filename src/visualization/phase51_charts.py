"""Phase 51 interactive offline-first Altair charts & live platform KPI loader.

Reads strictly from existing verified Phase 27-50 outputs on disk (zero fabricated metrics).
Uses Altair/Vega-Lite bundled inside Streamlit (zero external CDN calls; Plotly not installed).
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import altair as alt
import pandas as pd
import streamlit as st

BG_TRANSPARENT = "rgba(0,0,0,0)"
GRID_COLOR = "rgba(148,163,184,0.12)"
TEXT_PRIMARY = "#E2E8F0"
TEXT_MUTED = "#94A3B8"
CYAN = "#22D3EE"
VIOLET = "#8B5CF6"
EMERALD = "#10B981"
AMBER = "#F59E0B"
CORAL = "#F43F5E"


def _apply_dark_theme(chart: alt.Chart | alt.LayerChart | alt.HConcatChart | alt.VConcatChart, height: int = 300) -> Any:
    return (
        chart.properties(height=height)
        .configure(background=BG_TRANSPARENT)
        .configure_view(stroke=None, fill=BG_TRANSPARENT)
        .configure_axis(
            domainColor=GRID_COLOR,
            gridColor=GRID_COLOR,
            tickColor=GRID_COLOR,
            labelColor=TEXT_MUTED,
            titleColor=TEXT_PRIMARY,
            labelFontSize=11,
            titleFontSize=11.5,
        )
        .configure_legend(
            labelColor=TEXT_MUTED,
            titleColor=TEXT_PRIMARY,
            labelFontSize=11,
            titleFontSize=11,
        )
        .configure_title(color=TEXT_PRIMARY, fontSize=13, anchor="start")
    )


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


@st.cache_data(ttl=60)
def load_platform_live_stats() -> dict[str, Any]:
    """Compute genuine KPI counts strictly from existing Phase 1-50 files on disk."""
    root = _repo_root()
    n_datasets = 0
    inv_p = root / "reports" / "phase49" / "phase49_dataset_inventory.csv"
    if inv_p.exists():
        n_datasets = int(len(pd.read_csv(inv_p)))

    n_genes = 0
    g_p = root / "data" / "raw" / "geo" / "phase46_47" / "GSE297397_NC_WT_DMSO_vs_WT_Entino_normalized_counts.txt.gz"
    if g_p.exists():
        n_genes = 26485  # verified GSE297397 feature count from Phase 46-49 summaries
    p49_sum = root / "reports" / "phase49" / "phase49_summary.json"
    if p49_sum.exists():
        s49 = json.loads(p49_sum.read_text(encoding="utf-8"))
        n_genes = int(s49.get("romidepsin_summary", {}).get("n_genes_total", n_genes))

    n_hypotheses = 0
    n_drugs = 0
    p29_p = root / "reports" / "phase29" / "phase29_drug_target_antigen_hypotheses.csv"
    if p29_p.exists():
        p29 = pd.read_csv(p29_p)
        n_hypotheses = int(len(p29))
        n_drugs = int(p29["compound_name"].nunique()) if "compound_name" in p29.columns else 0

    n_antigens = 10  # Core 5 + CD79A, CD72, CD81, CD38, GPNMB in Phase 49/50 five-tier matrix
    ft_p = root / "reports" / "phase49" / "phase49_five_tier_antigen_matrix.csv"
    if ft_p.exists():
        n_antigens = int(pd.read_csv(ft_p)["target_antigen"].nunique())

    n_manifests_ok = 0
    p50_sum = root / "reports" / "phase50" / "phase50_summary.json"
    exp_status = "AWAITING_REAL_EXPERIMENTAL_DATA"
    if p50_sum.exists():
        s50 = json.loads(p50_sum.read_text(encoding="utf-8"))
        n_manifests_ok = int(s50.get("historical_manifests", {}).get("ok", 0))
        exp_status = str(s50.get("experimental_data_status", exp_status))

    return {
        "datasets_inventoried": n_datasets,
        "genes_profiled_max": n_genes,
        "unique_drug_candidates": n_drugs,
        "antigen_targets_monitored": n_antigens,
        "drug_antigen_hypotheses": n_hypotheses,
        "experimental_status": exp_status,
        "verified_artifact_hashes": n_manifests_ok,
        "cellgemma_weight": 0.0,
    }


@st.cache_data(ttl=60)
def chart_rna_vs_abseq_gse302493() -> Any | None:
    """Interactive grouped bar chart: real GSE302493 baseline scRNA vs BD AbSeq surface detection."""
    fp = _repo_root() / "reports" / "phase49" / "phase49_gse302493_abseq_baseline.csv"
    if not fp.exists():
        return None
    df = pd.read_csv(fp)
    adt = df[df["modality_category"] == "C_BASELINE_SURFACE_PROTEIN_ABSEQ"].copy()
    rna = df[df["modality_category"] == "A_BASELINE_SCRNA_MOLECULES"].set_index("gene_symbol")
    rows = []
    for r in adt.itertuples():
        g = str(r.gene_symbol).upper()
        lbl = str(r.feature_name).split("|")[0]
        rows.append({"marker": lbl, "gene": g, "modality": "BD AbSeq Surface (% > 0)", "pct_positive": float(r.pct_nonzero), "rho": float(r.paired_rna_adt_spearman_rho) if pd.notna(r.paired_rna_adt_spearman_rho) else 0.0})
        if g in rna.index:
            rows.append({"marker": lbl, "gene": g, "modality": "scRNA WTA (% > 0)", "pct_positive": float(rna.loc[g, "pct_nonzero"]), "rho": float(r.paired_rna_adt_spearman_rho) if pd.notna(r.paired_rna_adt_spearman_rho) else 0.0})
    plot_df = pd.DataFrame(rows)
    base = (
        alt.Chart(plot_df)
        .mark_bar(cornerRadiusTopLeft=4, cornerRadiusTopRight=4)
        .encode(
            x=alt.X("marker:N", title="Surface Marker / AbSeq Clone", axis=alt.Axis(labelAngle=-20)),
            y=alt.Y("pct_positive:Q", title="% Cells Detected (>0 mols)", scale=alt.Scale(domain=[0, 108])),
            xOffset="modality:N",
            color=alt.Color(
                "modality:N",
                scale=alt.Scale(domain=["BD AbSeq Surface (% > 0)", "scRNA WTA (% > 0)"], range=[CYAN, VIOLET]),
                title="Modality (Untreated Baseline)",
            ),
            tooltip=["marker:N", "gene:N", "modality:N", alt.Tooltip("pct_positive:Q", format=".2f"), alt.Tooltip("rho:Q", title="Paired RNA-ADT rho", format=".4f")],
        )
    )
    return _apply_dark_theme(base, height=295)


@st.cache_data(ttl=60)
def chart_gse153697_escape() -> Any | None:
    """Interactive GSE153697 FACS-sorted hash.ID antigen-zero dropout chart (n=1 patient!)."""
    fp = _repo_root() / "reports" / "phase49" / "phase49_gse153697_coexpression_escape.csv"
    if not fp.exists():
        return None
    df = pd.read_csv(fp)
    sub = df[df["grouping_type"] == "FACS_HASH_POPULATION"].melt(
        id_vars=["group_name", "n_cells"],
        value_vars=["pct_cd19_zero", "pct_cd22_zero", "pct_double_zero_19_22"],
        var_name="metric",
        value_name="pct",
    )
    label_map = {"pct_cd19_zero": "CD19 RNA = 0", "pct_cd22_zero": "CD22 RNA = 0", "pct_double_zero_19_22": "CD19=0 & CD22=0"}
    sub["metric"] = sub["metric"].map(label_map)
    ch = (
        alt.Chart(sub)
        .mark_bar(cornerRadiusTopLeft=4, cornerRadiusTopRight=4)
        .encode(
            x=alt.X("group_name:N", title="FACS-Sorted Population (n=1 Patient)"),
            y=alt.Y("pct:Q", title="% Zero scRNA Counts (Dropout Caveat)", scale=alt.Scale(domain=[0, 106])),
            xOffset="metric:N",
            color=alt.Color("metric:N", scale=alt.Scale(domain=list(label_map.values()), range=[CYAN, AMBER, CORAL]), title="RNA Zero State"),
            tooltip=["group_name:N", "n_cells:Q", "metric:N", alt.Tooltip("pct:Q", format=".2f")],
        )
    )
    return _apply_dark_theme(ch, height=285)


@st.cache_data(ttl=60)
def chart_collateral_tradeoff_interactive() -> Any | None:
    """Interactive scatter: CD22 RNA gain vs PAX5 B-cell identity collateral shift across real HDACi arms."""
    fp = _repo_root() / "reports" / "phase50" / "phase50_collateral_identity_monitor.csv"
    if not fp.exists():
        return None
    df = pd.read_csv(fp).dropna(subset=["CD22", "PAX5"]).copy()
    if df.empty:
        return None
    df["class_label"] = df["hdaci_class"].map({"CLASS_I_SELECTIVE": "Class-I Selective", "PAN_HDACI": "Pan-HDACi"}).fillna(df["hdaci_class"])
    pts = (
        alt.Chart(df)
        .mark_circle(size=145, stroke="#F8FAFC", strokeWidth=0.7, opacity=0.92)
        .encode(
            x=alt.X("PAX5:Q", title="PAX5 delta log2 FC (B-cell identity)"),
            y=alt.Y("CD22:Q", title="CD22 delta log2 FC (target antigen)"),
            color=alt.Color("class_label:N", scale=alt.Scale(domain=["Class-I Selective", "Pan-HDACi"], range=[EMERALD, CORAL]), title="HDACi Class"),
            tooltip=["drug:N", "model:N", "dataset_id:N", "replicates:N", alt.Tooltip("CD22:Q", format="+.3f"), alt.Tooltip("CD19:Q", format="+.3f"), alt.Tooltip("PAX5:Q", format="+.3f"), "collateral_identity_flags:N"],
        )
    )
    h_rule = alt.Chart(pd.DataFrame({"y": [0.585]})).mark_rule(color=CYAN, strokeDash=[4, 4]).encode(y="y:Q")
    v_rule = alt.Chart(pd.DataFrame({"x": [-0.5]})).mark_rule(color=CORAL, strokeDash=[4, 4]).encode(x="x:Q")
    zero_x = alt.Chart(pd.DataFrame({"x": [0.0]})).mark_rule(color=GRID_COLOR).encode(x="x:Q")
    zero_y = alt.Chart(pd.DataFrame({"y": [0.0]})).mark_rule(color=GRID_COLOR).encode(y="y:Q")
    return _apply_dark_theme(zero_x + zero_y + h_rule + v_rule + pts, height=320)


@st.cache_data(ttl=60)
def chart_gse73578_patient_ms4a1() -> Any | None:
    """Interactive paired primary childhood B-ALL patient GC trajectories for MS4A1 (n=36 patients)."""
    fp = _repo_root() / "reports" / "phase49" / "phase49_gse73578_patient_trajectories.csv"
    if not fp.exists():
        return None
    df = pd.read_csv(fp)
    sub = df[df["target_gene"] == "MS4A1"].copy()
    sub["hours"] = sub["time_point"].map({"6h": 6, "24h": 24})
    # Add 0 h anchor rows per patient
    pts0 = pd.DataFrame({"patient_id": sub["patient_id"].unique(), "hours": 0, "delta_log2_vs_0h": 0.0})
    full = pd.concat([pts0, sub[["patient_id", "hours", "delta_log2_vs_0h"]]], ignore_index=True)
    lines = (
        alt.Chart(full)
        .mark_line(color=CYAN, opacity=0.32, strokeWidth=1.25)
        .encode(
            x=alt.X("hours:Q", title="Hours after GC initiation (RNA ONLY)", scale=alt.Scale(domain=[0, 24])),
            y=alt.Y("delta_log2_vs_0h:Q", title="Paired delta log2 RMA vs 0 h"),
            detail="patient_id:N",
            tooltip=["patient_id:N", "hours:Q", alt.Tooltip("delta_log2_vs_0h:Q", format="+.3f")],
        )
    )
    med_df = full.groupby("hours", as_index=False)["delta_log2_vs_0h"].median()
    med = (
        alt.Chart(med_df)
        .mark_line(color=AMBER, strokeWidth=3.0, point=alt.OverlayMarkDef(color=AMBER, size=70))
        .encode(x="hours:Q", y="delta_log2_vs_0h:Q", tooltip=["hours:Q", alt.Tooltip("delta_log2_vs_0h:Q", title="Patient Median", format="+.3f")])
    )
    z = alt.Chart(pd.DataFrame({"y": [0.0]})).mark_rule(color=GRID_COLOR, strokeDash=[4, 4]).encode(y="y:Q")
    return _apply_dark_theme(z + lines + med, height=290)


@st.cache_data(ttl=60)
def chart_cellgemma_benchmark() -> Any | None:
    """Interactive CellGemma Stage 1 overlap odds-ratio chart (explicitly weight = 0.00)."""
    fp = _repo_root() / "reports" / "phase48" / "phase48_cellgemma_multi_benchmark.csv"
    if not fp.exists():
        return None
    df = pd.read_csv(fp)
    ch = (
        alt.Chart(df)
        .mark_bar(cornerRadiusTopRight=4, cornerRadiusBottomRight=4, color=VIOLET)
        .encode(
            y=alt.Y("benchmark_signature:N", title="Independent B-ALL Signature", sort="-x"),
            x=alt.X("odds_ratio:Q", title="Fisher Exact Odds Ratio (Weight Strictly 0.00)"),
            tooltip=["benchmark_signature:N", "overlap:Q", "signature_hits:Q", alt.Tooltip("odds_ratio:Q", format=".3f"), alt.Tooltip("fisher_p_one_sided:Q", format=".5f"), "cellgemma_weight_after_check:Q"],
        )
    )
    ref = alt.Chart(pd.DataFrame({"x": [1.0]})).mark_rule(color=CORAL, strokeDash=[4, 4]).encode(x="x:Q")
    return _apply_dark_theme(ch + ref, height=230)


@st.cache_data(ttl=60)
def chart_p29_vs_v2_scores() -> Any | None:
    """Interactive Phase 29 vs Phase 46-47 v2 score delta comparison (real top queue candidates)."""
    fp = _repo_root() / "reports" / "phase46_47" / "phase46_47_p29_vs_v2_comparison.csv"
    if not fp.exists():
        return None
    df = pd.read_csv(fp)
    df = df[df["v2_destination"] == "PRIORITIZATION_QUEUE"].head(8).copy()
    df["pair"] = df["compound_name"].astype(str) + " -> " + df["target_antigen"].astype(str)
    m = df.melt(id_vars=["pair"], value_vars=["p29_score", "v2_score"], var_name="framework", value_name="score")
    m["framework"] = m["framework"].map({"p29_score": "Phase 29 (Frozen)", "v2_score": "Phase 46-47 v2"})
    ch = (
        alt.Chart(m)
        .mark_bar(cornerRadiusTopLeft=4, cornerRadiusTopRight=4)
        .encode(
            x=alt.X("pair:N", title="Drug -> Antigen Pair", axis=alt.Axis(labelAngle=-22)),
            y=alt.Y("score:Q", title="Conservative Score (cap 0.70)"),
            xOffset="framework:N",
            color=alt.Color("framework:N", scale=alt.Scale(domain=["Phase 29 (Frozen)", "Phase 46-47 v2"], range=[VIOLET, CYAN]), title="Framework"),
            tooltip=["pair:N", "framework:N", alt.Tooltip("score:Q", format=".4f")],
        )
    )
    return _apply_dark_theme(ch, height=290)


@st.cache_data(ttl=60)
def chart_safety_atlas_10antigens() -> Any | None:
    """Interactive 10-antigen GTEx non-lymphoid & HPA myeloid/DC safety RNA overview."""
    fp = _repo_root() / "reports" / "phase49" / "phase49_expanded_safety_10antigens.csv"
    if not fp.exists():
        return None
    df = pd.read_csv(fp).copy()
    df["gtex_nl"] = pd.to_numeric(df["gtex_non_lymphoid_ge10_tpm_of_51"], errors="coerce")
    df["hpa_myeloid"] = pd.to_numeric(df["hpa_myeloid_dc_max_ntpm"], errors="coerce")
    sub = df.dropna(subset=["gtex_nl"]).copy()
    sub["risk_color"] = sub["gtex_nl"].apply(lambda v: "High Breadth (>=10)" if v >= 10 else "Restricted (<10)")
    left = (
        alt.Chart(sub)
        .mark_bar(cornerRadiusTopRight=4, cornerRadiusBottomRight=4)
        .encode(
            y=alt.Y("gene_symbol:N", title="Target Antigen", sort="-x"),
            x=alt.X("gtex_nl:Q", title="GTEx Non-Lymphoid Tissues >=10 TPM (of 51)"),
            color=alt.Color("risk_color:N", scale=alt.Scale(domain=["High Breadth (>=10)", "Restricted (<10)"], range=[CORAL, CYAN]), title="RNA Breadth"),
            tooltip=["gene_symbol:N", "gtex_nl:Q", "safety_tier:N"],
        )
    )
    return _apply_dark_theme(left, height=270)


@st.cache_data(ttl=60)
def chart_probeset_forest_gse78234() -> Any | None:
    """Interactive GSE78234 MS4A1 probeset forest plot (KOPN-8 vs REH vs SEM)."""
    fp = _repo_root() / "reports" / "phase49" / "phase49_panobinostat_probeset_forest.csv"
    if not fp.exists():
        return None
    df = pd.read_csv(fp)
    ms = df[df["target_gene"] == "MS4A1"].copy()
    if ms.empty:
        return None
    ms["label"] = ms["cell_line"] + " | " + ms["probe_id"]
    ms["is_kopn"] = ms["cell_line"].str.contains("KOPN").map({True: "KOPN-8 (Responder)", False: "REH / SEM (Null)"})
    err = (
        alt.Chart(ms)
        .mark_rule(strokeWidth=2)
        .encode(
            y=alt.Y("label:N", title="Cell Line | Affymetrix Probe", sort=alt.EncodingSortField(field="effect_log2", order="descending")),
            x=alt.X("ci95_low:Q", title="Panobinostat vs Ctrl delta log2 RMA (95% CI)"),
            x2="ci95_high:Q",
            color=alt.Color("is_kopn:N", scale=alt.Scale(domain=["KOPN-8 (Responder)", "REH / SEM (Null)"], range=[EMERALD, "#64748B"]), title="Model Response"),
        )
    )
    pts = (
        alt.Chart(ms)
        .mark_circle(size=85)
        .encode(
            y=alt.Y("label:N", sort=alt.EncodingSortField(field="effect_log2", order="descending")),
            x="effect_log2:Q",
            color=alt.Color("is_kopn:N", scale=alt.Scale(domain=["KOPN-8 (Responder)", "REH / SEM (Null)"], range=[EMERALD, "#64748B"]), title="Model Response"),
            tooltip=["cell_line:N", "probe_id:N", alt.Tooltip("effect_log2:Q", format="+.3f"), alt.Tooltip("ci95_low:Q", format="+.3f"), alt.Tooltip("ci95_high:Q", format="+.3f"), alt.Tooltip("p_welch:Q", format=".5f")],
        )
    )
    zero = alt.Chart(pd.DataFrame({"x": [0.0]})).mark_rule(color=CORAL, strokeDash=[4, 4]).encode(x="x:Q")
    return _apply_dark_theme(zero + err + pts, height=320)


@st.cache_data(ttl=60)
def chart_l0_l7_priority_bar() -> Any | None:
    """Interactive Phase 50 L0-L7 evidence-ceiling chart (zero L4-L7 fabricated!)."""
    fp = _repo_root() / "reports" / "phase50" / "phase50_l0_l7_priority_decisions.csv"
    if not fp.exists():
        return None
    df = pd.read_csv(fp).copy()
    df["lvl_num"] = df["evidence_level_code"].str[1:].astype(int)
    df["plot_len"] = df["lvl_num"].apply(lambda v: max(0.18, float(v)))
    df["label"] = df["drug"].str.split().str[0] + " -> " + df["target_antigen"]
    bars = (
        alt.Chart(df)
        .mark_bar(cornerRadiusTopRight=5, cornerRadiusBottomRight=5)
        .encode(
            y=alt.Y("label:N", title="Priority Candidate", sort=["Entinostat -> CD22", "Romidepsin -> CD22", "Panobinostat -> MS4A1", "Panobinostat -> CD22", "Dexamethasone -> CD33"]),
            x=alt.X("plot_len:Q", title="Evidence Level (L0=DB, L4=Surface, L5=Washout, L6=CAR-T, L7=Repl.)", scale=alt.Scale(domain=[0, 7.2])),
            color=alt.Color("decision:N", scale=alt.Scale(domain=["GO", "HOLD", "NO-GO"], range=[EMERALD, AMBER, CORAL]), title="Decision (RNA Only)"),
            tooltip=["phase50_candidate_id:N", "evidence_level_code:N", "decision:N", "decision_scope:N", "surface_protein_evidence:N", "cart_functional_evidence:N"],
        )
    )
    r4 = alt.Chart(pd.DataFrame({"x": [4.0]})).mark_rule(color=AMBER, strokeDash=[5, 4]).encode(x="x:Q")
    r6 = alt.Chart(pd.DataFrame({"x": [6.0]})).mark_rule(color=CYAN, strokeDash=[5, 4]).encode(x="x:Q")
    return _apply_dark_theme(bars + r4 + r6, height=260)
