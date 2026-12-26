"""Phase 50 executable experimental program, viability-aware dose selector, collateral monitor & safety expansion."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

COLLATERAL_MONITOR_GENES: tuple[str, ...] = (
    "CD19", "CD22", "MS4A1", "CD33", "CD276", "PAX5", "EBF1", "IKZF1", "CD79A", "CD79B",
)


def build_experimental_validation_program() -> pd.DataFrame:
    """Candidate-specific executable assay matrix separating discovery, replication, negative & KO controls."""
    rows = [
        ("P50::ENTINOSTAT::CD22", "Entinostat (MS-275)", "CD22", "CLASS_I_HDACI", "NALM6 WT", "NALM6 TP53-KO; KOPN-8", "RCH-ACV (expected weak/null comparator)", "NALM6 CD22-KO", "0 (DMSO); 50; 150; 500; 1500; 5000 nM", "6; 16; 24; 48 h + 24/48/72 h washout", 4, 3, "Quantibrite/MESF flow CD22 + multiplex CD19/CD20/CD33/CD276/CD79A/CD72/CD81 + Annexin-V/PI + RT-qPCR (PAX5/EBF1/IKZF1/CDKN1A/PMAIP1)", "GO_PROSPECTIVE_ONLY"),
        ("P50::ROMIDEPSIN::CD22", "Romidepsin", "CD22", "CLASS_I_HDACI", "NALM6 WT", "NALM6 TP53-KO; KOPN-8", "RCH-ACV WT & TP53-KO (proven GSE234091 non-responder!)", "NALM6 CD22-KO", "0 (DMSO); 0.25; 0.5; 1; 2; 5; 10 nM", "6; 16; 24 h + 24/48 h washout", 4, 3, "Same multiplex MESF panel + viability/apoptosis + washout carryover check (standalone ROM ONLY — do NOT add Ara-C first!)", "GO_PROSPECTIVE_ONLY"),
        ("P50::PANOBINOSTAT::MS4A1", "Panobinostat (LBH589)", "MS4A1", "PAN_HDACI", "KOPN-8", "TOM-1 (6h trend); primary PDX if available", "REH; SEM; RS4;11 (collateral-loss sentinel!)", "KOPN-8 MS4A1-KO", "0 (DMSO); 0.5; 1; 2.5; 5; 10; 25 nM", "6; 24; 48 h + 24/48/72 h washout", 4, 3, "Calibrated CD20(MS4A1) MESF + mandatory collateral CD19/CD22/CD72/PAX5/EBF1/IKZF1 monitoring (hold standalone promotion until heterogeneity resolved!)", "HOLD"),
        ("P50::PANOBINOSTAT::CD22", "Panobinostat (LBH589)", "CD22", "PAN_HDACI", "KOPN-8 (co-readout ONLY)", "NALM6 (comparator vs class-I)", "REH; SEM; RS4;11", "CD22-KO", "Co-measured inside Panobinostat MS4A1 panel", "6; 24; 48 h + washout", 4, 3, "Secondary co-readout inside MS4A1 panel (not standalone primary arm due to paired-only Welch BH=0.176 & RS4;11 n=1 loss).", "HOLD"),
        ("P50::DEXAMETHASONE::CD33", "Dexamethasone", "CD33", "GLUCOCORTICOID", "NONE (NEGATIVE/COLLATERAL CONTROL ONLY)", "N/A", "NALM6 (GSE215385 failed repl.); REH-GCR (CD19/CD22 loss)", "CD33-KO", "0 (EtOH/DMSO); 5; 50 nM (sentinel control only)", "24 h", 3, 3, "Include strictly as negative/collateral benchmark if needed; DO NOT advance for CD33 antigen restoration due to myeloid safety & CD19/CD22 collapse.", "NO-GO"),
    ]
    cols = [
        "candidate_id", "drug", "primary_target_antigen", "drug_class", "discovery_model",
        "independent_replication_models", "negative_or_sentinel_models", "antigen_negative_ko_control",
        "dose_range_literature_informed", "time_and_washout_points", "bio_reps_preferred",
        "tech_reps_per_bio", "required_readouts_and_controls", "phase50_starting_status",
    ]
    return pd.DataFrame(rows, columns=cols)


def select_viability_aware_optimal_dose(dose_table: pd.DataFrame, *, min_viability_pct: float = 70.0, max_collateral_drop_log2: float = -0.415) -> dict[str, Any]:
    """Select optimal condition using viability + collateral identity gates (NEVER max RNA fold change alone!)."""
    req = {"dose_nm", "surface_or_rna_delta_log2", "viability_pct", "collateral_cd19_delta_log2", "collateral_pax5_delta_log2"}
    miss = sorted(req - set(dose_table.columns))
    if miss or dose_table.empty:
        return {"selected": False, "error": f"Missing cols: {miss}" if miss else "Empty dose table."}
    d = dose_table.copy()
    d["passes_viability"] = d["viability_pct"].astype(float) >= min_viability_pct
    d["passes_collateral"] = (d["collateral_cd19_delta_log2"].astype(float) > max_collateral_drop_log2) & (d["collateral_pax5_delta_log2"].astype(float) > max_collateral_drop_log2)
    d["eligible"] = d["passes_viability"] & d["passes_collateral"]
    d["viability_adj_score"] = d["surface_or_rna_delta_log2"].astype(float) * (d["viability_pct"].astype(float) / 100.0)
    elig = d[d["eligible"]].sort_values("viability_adj_score", ascending=False)
    if elig.empty:
        return {
            "selected": False,
            "reason": "NO_DOSE_PASSES_VIABILITY_AND_COLLATERAL_GATES",
            "max_raw_rna_dose_rejected": float(d.sort_values("surface_or_rna_delta_log2", ascending=False).iloc[0]["dose_nm"]),
            "annotated_table": d,
        }
    best = elig.iloc[0]
    raw_top = d.sort_values("surface_or_rna_delta_log2", ascending=False).iloc[0]
    return {
        "selected": True,
        "selected_dose_nm": float(best["dose_nm"]),
        "viability_pct": float(best["viability_pct"]),
        "viability_adj_score": round(float(best["viability_adj_score"]), 4),
        "raw_max_dose_differs": float(best["dose_nm"]) != float(raw_top["dose_nm"]),
        "annotated_table": d,
    }


def build_collateral_identity_monitor(repo_root: Path) -> pd.DataFrame:
    """Simultaneous 10-marker B-cell identity & collateral-antigen monitor computed from real Phase 49 HDACi outputs."""
    hc_p = repo_root / "reports" / "phase49" / "phase49_hdaci_class_comparison.csv"
    if not hc_p.exists():
        return pd.DataFrame()
    df = pd.read_csv(hc_p)
    df = df[df["target_gene"].isin(set(COLLATERAL_MONITOR_GENES))].copy()

    # Pull CD79B directly from Entinostat & Romidepsin deep panels where measured
    for fn, drug_name, contrast_col, contrast_val, model_name in [
        ("phase49_entinostat_arid5b_panel.csv", "Entinostat", "contrast", "ENTINOSTAT_500nM_24h_vs_DMSO", "NALM6"),
        ("phase49_romidepsin_deep_panel.csv", "ROMIDEPSIN", "contrast", "N6_WT_ROM_vs_CTRL", "NALM6_WT"),
    ]:
        fp = repo_root / "reports" / "phase49" / fn
        if fp.exists():
            sub = pd.read_csv(fp)
            c79b = sub[(sub[contrast_col] == contrast_val) & (sub["target_gene"] == "CD79B")]
            if not c79b.empty:
                r = c79b.iloc[0]
                df = pd.concat([df, pd.DataFrame([{
                    "drug": drug_name, "hdaci_class": "CLASS_I_SELECTIVE", "dataset_id": str(r.dataset_id),
                    "model": model_name, "ball_subtype": "DUX4/IGH", "tp53_status": "WT",
                    "duration": "24 h" if "Entin" in drug_name else "16 h", "replicates": "n=3",
                    "target_gene": "CD79B", "effect_log2": float(r.effect_log2p1),
                    "stat_flag": str(r.evidence_label), "modality_scale": "within_study_log2",
                    "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
                }])], ignore_index=True)

    rows: list[dict[str, Any]] = []
    for (drug, ds, model, reps), gdf in df.groupby(["drug", "dataset_id", "model", "replicates"]):
        gm = gdf.set_index("target_gene")["effect_log2"].to_dict()
        cd19 = gm.get("CD19", np.nan)
        cd22 = gm.get("CD22", np.nan)
        ms4a1 = gm.get("MS4A1", np.nan)
        cd33 = gm.get("CD33", np.nan)
        pax5 = gm.get("PAX5", np.nan)
        ebf1 = gm.get("EBF1", np.nan)
        ikzf1 = gm.get("IKZF1", np.nan)
        cd79a = gm.get("CD79A", np.nan)
        cd79b = gm.get("CD79B", np.nan)
        flags = []
        if pd.notna(cd22) and cd22 >= 0.585 and pd.notna(pax5) and pax5 <= -0.5:
            flags.append("COLLATERAL_IDENTITY_WARNING_CD22_UP_BUT_PAX5_DOWN")
        if pd.notna(cd19) and cd19 <= -0.5:
            flags.append("SEVERE_CD19_SUPPRESSION")
        if pd.notna(ebf1) and ebf1 <= -0.5:
            flags.append("EBF1_SUPPRESSION")
        if pd.notna(ikzf1) and ikzf1 <= -0.5:
            flags.append("IKZF1_SUPPRESSION")
        if pd.notna(cd33) and cd33 >= 0.585:
            flags.append("MYELOID_CD33_RNA_UP_WATCH")
        if pd.notna(cd79a) and cd79a <= -0.5:
            flags.append("CD79A_SUPPRESSION")
        rows.append({
            "drug": drug, "dataset_id": ds, "model": model, "replicates": reps,
            "hdaci_class": str(gdf["hdaci_class"].iloc[0]),
            "CD19": round(cd19, 3) if pd.notna(cd19) else np.nan,
            "CD22": round(cd22, 3) if pd.notna(cd22) else np.nan,
            "MS4A1": round(ms4a1, 3) if pd.notna(ms4a1) else np.nan,
            "CD33": round(cd33, 3) if pd.notna(cd33) else np.nan,
            "CD276": round(gm.get("CD276", np.nan), 3) if pd.notna(gm.get("CD276", np.nan)) else np.nan,
            "PAX5": round(pax5, 3) if pd.notna(pax5) else np.nan,
            "EBF1": round(ebf1, 3) if pd.notna(ebf1) else np.nan,
            "IKZF1": round(ikzf1, 3) if pd.notna(ikzf1) else np.nan,
            "CD79A": round(cd79a, 3) if pd.notna(cd79a) else np.nan,
            "CD79B": round(cd79b, 3) if pd.notna(cd79b) else np.nan,
            "collateral_identity_flags": ";".join(flags) if flags else "NO_SEVERE_FLAG_RNA_ONLY",
            "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
        })
    return pd.DataFrame(rows)


def build_phase50_four_layer_safety_table(repo_root: Path) -> pd.DataFrame:
    """Strictly separate: 1. Normal-tissue RNA, 2. Normal-cell surface protein, 3. Drug-induced normal changes, 4. Clinical tox."""
    s49 = pd.read_csv(repo_root / "reports" / "phase49" / "phase49_expanded_safety_10antigens.csv")
    focus = ("CD33", "CD38", "GPNMB", "CD276", "CD19", "CD22", "MS4A1")
    rows: list[dict[str, Any]] = []
    for r in s49[s49["gene_symbol"].isin(set(focus))].itertuples():
        ag = str(r.gene_symbol)
        surf_note = {
            "CD33": "HPA Enhanced (Plasma membrane;Cytosol); myeloid lineage surface antigen (NOT quantified post-HDACi in healthy cells).",
            "CD38": "HPA Enhanced (Plasma membrane); GSE283984 healthy PB B-cell AbSeq detected (mean CLR 0.46-1.87).",
            "GPNMB": "HPA IHC MISSING_NOT_REPORTED (unresolved — never safe).",
            "CD276": "45 non-lymphoid High/Med HPA IHC entries (broad protein staining).",
            "CD19": "2 non-lymphoid High/Med HPA IHC; canonical normal B-cell surface lineage marker.",
            "CD22": "2 non-lymphoid High/Med HPA IHC; canonical normal B-cell surface lineage marker.",
            "MS4A1": "3 non-lymphoid High/Med HPA IHC; canonical normal B-cell surface lineage marker.",
        }[ag]
        rows.append({
            "target_antigen": ag,
            "safety_priority": "HIGH_MYELOID_PRIORITY" if ag == "CD33" else ("EXPANDED_SAFETY" if ag in ("CD38", "GPNMB", "CD276") else "NORMAL_B_CELL_LINEAGE"),
            "layer1_normal_tissue_rna": f"GTEx >=10TPM: {r.gtex_non_lymphoid_ge10_tpm_of_51}/51 | HPA myeloid/DC max: {r.hpa_myeloid_dc_max_ntpm} nTPM | HPA B-cell max: {r.hpa_b_cell_max_ntpm} nTPM",
            "layer2_normal_cell_surface_or_ihc": surf_note,
            "layer3_drug_induced_normal_cell_changes": "NOT_EXPERIMENTALLY_MEASURED",
            "layer4_clinical_toxicity_evidence": "UNRESOLVED_NOT_PROVEN_FROM_LOCAL_RNA",
            "missing_data_policy": "MISSING_REMAINS_UNRESOLVED_NEVER_SAFE",
        })
    order = {g: i for i, g in enumerate(focus)}
    out = pd.DataFrame(rows)
    out["_ord"] = out["target_antigen"].map(order)
    return out.sort_values("_ord").drop(columns=["_ord"]).reset_index(drop=True)
