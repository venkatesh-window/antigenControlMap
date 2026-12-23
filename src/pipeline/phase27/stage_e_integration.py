"""Stage E: Zero-hardcode evidence integration, transparent scoring, and CellGemma hook."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from src.pipeline.phase27.common import (
    DEFAULT_PATHS,
    TARGET_ANTIGENS,
    TARGET_DISPLAY_MAP,
    Phase27Paths,
    file_provenance_entry,
    setup_logger,
    utc_now_iso,
    write_json_atomic,
)
from src.validation.phase27.validators import validate_and_ingest_cellgemma_bundle

GTEX_REL = Path("reports/phase14/gtex_v8_safety_summary.csv")
HPA_REL = Path("data/processed/protein/HPA_ANTIGEN_PANEL_P5/hpa_20gene_expanded_evidence.csv")
DEPMAP_CRISPR_REL = Path("data/raw/depmap_24q4/CRISPRGeneEffect.csv")
PHASE18_EXT_REL = Path("reports/phase18/ball_external_evidence.csv")
PHASE19_MAT_REL = Path("reports/phase19/candidate_evidence_matrix.csv")
PHASE3_REG_REL = Path("reports/phase3/regulator_candidates.csv")
MENDELEY_CITE_REL = Path("reports/phase14/mendeley_citeseq_paired_concordance.csv")


def _norm_drug_name(val: Any) -> str:
    s = str(val or "").strip().upper()
    return "" if s in ("", "NAN", "NONE", "NULL") else s


def _load_depmap_essentiality_subset(path: Path, genes: set[str]) -> dict[str, float]:
    """Read only requested gene columns from DepMap CRISPRGeneEffect.csv safely."""
    if not path.exists() or not genes:
        return {}
    header = pd.read_csv(path, nrows=0).columns.tolist()
    col_map: dict[str, str] = {}
    for col in header[1:]:
        sym = col.split(" ", 1)[0].strip().upper()
        if sym in genes and sym not in col_map:
            col_map[sym] = col
    if not col_map:
        return {}
    df = pd.read_csv(path, usecols=list(col_map.values()))
    out: dict[str, float] = {}
    for sym, col in col_map.items():
        vals = pd.to_numeric(df[col], errors="coerce").dropna()
        if not vals.empty:
            out[sym] = float(vals.mean())
    return out


def _collect_drug_rna_records(paths: Phase27Paths) -> pd.DataFrame:
    """Collect drug-treatment RNA evidence dynamically across modalities (never pooling effect sizes)."""
    rows: list[dict[str, Any]] = []

    # 1. Stage B GSE214319 PyDESeq2 (dexamethasone, n=2 vs 2 per cell line)
    sb_ant = paths.reports_dir / "stage_b_gse214319_target_antigens_deseq2.csv"
    if sb_ant.exists():
        df = pd.read_csv(sb_ant)
        for r in df.itertuples():
            rows.append(
                {
                    "compound_name_norm": "DEXAMETHASONE",
                    "dataset_id": "GSE214319",
                    "cell_line": str(r.cell_line),
                    "target_antigen": str(r.target_antigen).upper(),
                    "modality": "rnaseq_gpl24676_ncbi_raw_counts_pydeseq2",
                    "effect_size": float(r.log2FoldChange) if pd.notna(r.log2FoldChange) else np.nan,
                    "effect_unit": "deseq2_log2fc",
                    "adjusted_p_value": float(r.padj) if pd.notna(r.padj) else np.nan,
                    "n_replicates_per_arm": 2,
                    "is_b_all": True,
                    "evidence_label": str(r.evidence_label),
                    "surface_protein_status": "NOT_MEASURED",
                }
            )

    # 2. Phase 18 GSE78234 microarray RMA log2 (panobinostat, n=4 paired; exclude Jurkat T-ALL from B-ALL)
    p18 = paths.root / PHASE18_EXT_REL
    if p18.exists():
        df = pd.read_csv(p18)
        for r in df[df["dataset_id"] == "GSE78234"].itertuples():
            rows.append(
                {
                    "compound_name_norm": _norm_drug_name(str(r.perturbation).split("_")[0]),
                    "dataset_id": "GSE78234",
                    "cell_line": str(r.canonical_cell_line),
                    "target_antigen": str(r.gene_symbol).upper(),
                    "modality": str(r.modality_platform_group),
                    "effect_size": float(r.effect_size) if pd.notna(r.effect_size) else np.nan,
                    "effect_unit": str(r.effect_size_unit),
                    "adjusted_p_value": float(r.adjusted_p_value) if pd.notna(r.adjusted_p_value) else np.nan,
                    "n_replicates_per_arm": int(r.n_treated) if pd.notna(r.n_treated) else 0,
                    "is_b_all": bool(r.is_b_all_context),
                    "evidence_label": str(r.evidence_label),
                    "surface_protein_status": "NOT_MEASURED",
                }
            )

    # 3. Prior Phase 19 matrix drugs not already covered by GSE214319/GSE78234 (read-only reuse)
    p19 = paths.root / PHASE19_MAT_REL
    if p19.exists():
        df = pd.read_csv(p19)
        for r in df[df["candidate_type"] == "drug"].itertuples():
            cname = _norm_drug_name(r.candidate_name)
            dset = str(getattr(r, "supporting_datasets", "") or "")
            if not cname or dset in ("", "nan", "GSE78234", "GSE214319"):
                continue
            direc = str(getattr(r, "direction_of_effect", "") or "").upper()
            lbl = "RNA_NO_SIGNIFICANT_CHANGE"
            if "UP" in direc and "NS" not in direc and "TREND" not in direc:
                lbl = "RNA_UP"
            elif "DOWN" in direc and "NS" not in direc and "TREND" not in direc:
                lbl = "RNA_DOWN"
            elif "TREND_UP" in direc:
                lbl = "TREND_UP_NS"
            elif "TREND_DOWN" in direc:
                lbl = "TREND_DOWN_NS"
            elif direc in ("UNKNOWN", "NOT_TESTED", "EXCLUDED"):
                continue
            # Keep phase 19 prior drugs distinctly labeled as reused summary evidence
            rows.append(
                {
                    "compound_name_norm": cname,
                    "dataset_id": dset,
                    "cell_line": "Phase19_reused_BALL_panel",
                    "target_antigen": str(r.target_antigen).upper(),
                    "modality": str(getattr(r, "evidence_modality", "reused_phase19_drug_rna")),
                    "effect_size": np.nan,
                    "effect_unit": "reused_phase19_direction_only",
                    "adjusted_p_value": np.nan,
                    "n_replicates_per_arm": 0,
                    "is_b_all": True,
                    "evidence_label": lbl,
                    "surface_protein_status": "NOT_MEASURED",
                }
            )
    return pd.DataFrame(rows)


def _load_genetic_evidence_by_target(paths: Phase27Paths) -> dict[tuple[str, str], dict[str, Any]]:
    """Aggregate modality-separated genetic perturbation evidence per (gene_symbol, target_antigen)."""
    out: dict[tuple[str, str], dict[str, Any]] = {}

    def _slot(g: str, a: str) -> dict[str, Any]:
        return out.setdefault(
            (g, a),
            {
                "nalm6_delta": np.nan,
                "gse272398_l2fc": np.nan,
                "gse272398_label": None,
                "phase19_dir": None,
                "sources": [],
            },
        )

    sc_ant = paths.reports_dir / "stage_c_nalm6_cropseq_5antigens.csv"
    if sc_ant.exists():
        df = pd.read_csv(sc_ant)
        for r in df.itertuples():
            s = _slot(str(r.resolved_hgnc_symbol).upper(), str(r.target_antigen).upper())
            s["nalm6_delta"] = float(r.delta_log1p_cp10k) if pd.notna(r.delta_log1p_cp10k) else np.nan
            s["sources"].append("NALM6_CROPseq_noNK")

    p18 = paths.root / PHASE18_EXT_REL
    if p18.exists():
        df = pd.read_csv(p18)
        sub = df[df["dataset_id"] == "GSE272398"]
        for (tgt_g, ant), grp in sub.groupby(["cell_line", "gene_symbol"]):
            # perturbation names encode ZNF217 KO
            lbls = sorted(set(grp["evidence_label"].astype(str)))
            lfc_mean = float(pd.to_numeric(grp["effect_size"], errors="coerce").mean())
            s = _slot("ZNF217", str(ant).upper())
            s["gse272398_l2fc"] = lfc_mean
            s["gse272398_label"] = ";".join(lbls)
            s["sources"].append("GSE272398_KOPN8")

    p19 = paths.root / PHASE19_MAT_REL
    if p19.exists():
        df = pd.read_csv(p19)
        for r in df[df["candidate_type"] == "regulator"].itertuples():
            g = str(r.candidate_name).strip().upper()
            a = str(r.target_antigen).strip().upper()
            s = _slot(g, a)
            s["phase19_dir"] = str(getattr(r, "direction_of_effect", ""))
            dset = str(getattr(r, "supporting_datasets", ""))
            if dset and dset != "nan":
                s["sources"].append(dset)
    return out


def run_stage_e(
    paths: Phase27Paths = DEFAULT_PATHS,
    *,
    cellgemma_output_path: Path | None = None,
) -> dict[str, Any]:
    """Build transparent zero-hardcode compound x antigen ranking and CellGemma integration ledger."""
    paths.ensure_dirs()
    logger = setup_logger("phase27.stage_e", paths.logs_dir / "stage_e.log")
    logger.info("Starting Stage E: Evidence integration, prioritization, and CellGemma hook")

    # 1. Fail-closed CellGemma status (NOT_EXECUTED unless verified outputs supplied)
    cg_status = validate_and_ingest_cellgemma_bundle(cellgemma_output_path)
    write_json_atomic(paths.reports_dir / "stage_e_cellgemma_status.json", cg_status)
    logger.info("CellGemma status: %s (loaded=%d)", cg_status["status"], cg_status["predictions_loaded"])

    # 2. Load Stage C/D outputs + safety tables
    derived_df = pd.read_csv(paths.reports_dir / "stage_c_derived_target_genes.csv")
    derived_map = derived_df.set_index("gene_symbol").to_dict(orient="index")
    targets_df = pd.read_csv(paths.reports_dir / "stage_d_chembl_targets.csv")
    act_path = paths.reports_dir / "stage_d_chembl_bioactivities.csv"
    mech_path = paths.reports_dir / "stage_d_chembl_mechanisms.csv"
    mol_path = paths.reports_dir / "stage_d_discovered_compounds.csv"

    act_df = pd.read_csv(act_path) if act_path.exists() and act_path.stat().st_size > 2 else pd.DataFrame()
    mech_df = pd.read_csv(mech_path) if mech_path.exists() and mech_path.stat().st_size > 2 else pd.DataFrame()
    mol_df = pd.read_csv(mol_path) if mol_path.exists() and mol_path.stat().st_size > 2 else pd.DataFrame()

    gtex_df = pd.read_csv(paths.root / GTEX_REL) if (paths.root / GTEX_REL).exists() else pd.DataFrame()
    gtex_map = gtex_df.set_index(gtex_df["gene_symbol"].str.upper()).to_dict(orient="index") if not gtex_df.empty else {}
    hpa_df = pd.read_csv(paths.root / HPA_REL) if (paths.root / HPA_REL).exists() else pd.DataFrame()
    hpa_map = hpa_df.set_index(hpa_df["gene_symbol"].str.upper()).to_dict(orient="index") if not hpa_df.empty else {}

    all_query_genes = set(derived_map.keys()) | set(TARGET_ANTIGENS)
    depmap_eff = _load_depmap_essentiality_subset(paths.root / DEPMAP_CRISPR_REL, all_query_genes)
    drug_rna_df = _collect_drug_rna_records(paths)
    gen_ev_map = _load_genetic_evidence_by_target(paths)

    # 3. Assemble unique candidate universe strictly from Stage D outputs + public drug-RNA datasets
    mol_lookup = mol_df.set_index("molecule_chembl_id").to_dict(orient="index") if not mol_df.empty else {}
    cand_records: dict[str, dict[str, Any]] = {}

    # Track molecule promiscuity (distinct targets discovered in Stage D)
    mol_target_counts: dict[str, set[str]] = {}
    if not act_df.empty:
        for r in act_df.itertuples():
            mid = str(r.molecule_chembl_id)
            mol_target_counts.setdefault(mid, set()).add(str(r.target_gene_symbol).upper())
    if not mech_df.empty:
        for r in mech_df.itertuples():
            mid = str(r.molecule_chembl_id)
            mol_target_counts.setdefault(mid, set()).add(str(r.target_gene_symbol).upper())

    # From Stage D bioactivities/mechanisms (only compounds with resolved descriptors, ranked dynamically)
    for mid, minfo in mol_lookup.items():
        raw_pname = minfo.get("pref_name")
        clean_pname = str(raw_pname).strip() if pd.notna(raw_pname) and str(raw_pname).strip() else str(mid)
        pname = _norm_drug_name(clean_pname) or str(mid)
        t_list = sorted(mol_target_counts.get(str(mid), set()))
        cand_records[pname] = {
            "candidate_name": clean_pname,
            "compound_name_norm": pname,
            "molecule_chembl_id": str(mid),
            "pubchem_cid": minfo.get("pubchem_cid"),
            "max_phase": minfo.get("max_phase"),
            "molecule_type": minfo.get("molecule_type"),
            "ro5_violations": minfo.get("ro5_violations"),
            "target_genes": t_list,
            "discovery_source": "dynamic_chembl_stage_d",
        }

    # Include compounds measured in public B-ALL drug-RNA cohorts (e.g. GSE214319, GSE78234, Phase 19)
    if not drug_rna_df.empty:
        for cname in sorted(set(drug_rna_df["compound_name_norm"])):
            if not cname:
                continue
            if cname not in cand_records:
                cand_records[cname] = {
                    "candidate_name": cname.title(),
                    "compound_name_norm": cname,
                    "molecule_chembl_id": None,
                    "pubchem_cid": None,
                    "max_phase": np.nan,
                    "molecule_type": None,
                    "ro5_violations": np.nan,
                    "target_genes": [],
                    "discovery_source": "public_ball_drug_rna_cohort_not_in_stage_d_subset",
                }
            else:
                cand_records[cname]["discovery_source"] = "dynamic_chembl_stage_d+public_ball_drug_rna"

    # Pre-index Stage D bioactivity & mechanism summaries by (mid, gene_symbol)
    best_bioact: dict[tuple[str, str], dict[str, Any]] = {}
    if not act_df.empty:
        for r in act_df.itertuples():
            key = (str(r.molecule_chembl_id), str(r.target_gene_symbol).upper())
            pc = float(r.pchembl_value) if pd.notna(r.pchembl_value) else -1.0
            is_hi = str(r.assay_quality_tier) == "HIGH_CONFIDENCE_SINGLE_PROTEIN_EXACT"
            cur = best_bioact.get(key)
            if cur is None or (is_hi and not cur["is_hi"]) or (is_hi == cur["is_hi"] and pc > cur["sort_pc"]):
                best_bioact[key] = {
                    "is_hi": is_hi,
                    "sort_pc": pc,
                    "standard_type": r.standard_type,
                    "standard_relation": r.standard_relation,
                    "standard_value": r.standard_value,
                    "standard_units": r.standard_units,
                    "pchembl_value": r.pchembl_value,
                    "assay_quality_tier": r.assay_quality_tier,
                }
    mech_map: dict[tuple[str, str], str] = {}
    if not mech_df.empty:
        for r in mech_df.itertuples():
            key = (str(r.molecule_chembl_id), str(r.target_gene_symbol).upper())
            moa = f"{r.action_type or 'UNKNOWN'}: {r.mechanism_of_action or 'unspecified'}"
            mech_map[key] = moa

    # 4. Score every (candidate, target_antigen) pair transparently (ceiling 0.70; NO surface proof!)
    ranking_rows: list[dict[str, Any]] = []
    for cname, cinfo in sorted(cand_records.items()):
        mid = cinfo["molecule_chembl_id"]
        tgenes = cinfo["target_genes"]
        primary_tgt = tgenes[0] if tgenes else None

        # Precompute compound-level collateral antigen evidence across all 5 antigens
        c_rna = drug_rna_df[drug_rna_df["compound_name_norm"] == cname] if not drug_rna_df.empty else pd.DataFrame()
        collateral_losses = []
        cd276_rise = False
        if not c_rna.empty:
            ball_rna = c_rna[c_rna["is_b_all"]]
            for ag in ("CD19", "CD22", "MS4A1", "CD33"):
                sub_ag = ball_rna[(ball_rna["target_antigen"] == ag) & (ball_rna["evidence_label"] == "RNA_DOWN")]
                if not sub_ag.empty:
                    collateral_losses.append(f"{ag}({';'.join(sorted(set(sub_ag['dataset_id'])))})")
            sub_276 = ball_rna[(ball_rna["target_antigen"] == "CD276") & (ball_rna["evidence_label"].isin(["RNA_UP", "TREND_UP_NS"]))]
            if not sub_276.empty:
                cd276_rise = True

        # Best Stage D bioactivity & MoA across discovered targets
        best_pc = float("nan")
        best_tier = "NONE"
        best_std_desc = "NOT_AVAILABLE"
        best_moa = "NOT_AVAILABLE"
        for tg in tgenes:
            if mid and (mid, tg) in best_bioact:
                b = best_bioact[(mid, tg)]
                pc = float(b["pchembl_value"]) if pd.notna(b["pchembl_value"]) else float("nan")
                if math.isfinite(pc) and (not math.isfinite(best_pc) or pc > best_pc):
                    best_pc = pc
                    best_tier = b["assay_quality_tier"]
                    best_std_desc = f"{b['standard_type']} {b['standard_relation']} {b['standard_value']} {b['standard_units']} (pChEMBL={pc:.2f})"
                elif not math.isfinite(best_pc) and best_tier == "NONE":
                    best_tier = b["assay_quality_tier"]
                    best_std_desc = f"{b['standard_type']} {b['standard_relation']} {b['standard_value']} {b['standard_units']}"
            if mid and (mid, tg) in mech_map and best_moa == "NOT_AVAILABLE":
                best_moa = mech_map[(mid, tg)]

        # Safety/essentiality & promiscuity flags across linked targets
        safety_flags: list[str] = []
        safety_pen = 0.0
        for tg in tgenes[:3]:
            gx = gtex_map.get(tg)
            if gx and pd.notna(gx.get("gtex_non_lymphoid_ge_10_tpm")) and int(gx["gtex_non_lymphoid_ge_10_tpm"]) >= 10:
                safety_flags.append(f"{tg}:GTEx_broad({int(gx['gtex_non_lymphoid_ge_10_tpm'])}_tissues>=10TPM)")
                safety_pen = min(safety_pen, -0.08)
            hp = hpa_map.get(tg)
            if hp and pd.notna(hp.get("hpa_non_lymphoid_tissues_ge_10ntpm")) and int(hp["hpa_non_lymphoid_tissues_ge_10ntpm"]) >= 10:
                safety_flags.append(f"{tg}:HPA_broad({int(hp['hpa_non_lymphoid_tissues_ge_10ntpm'])}_tissues>=10nTPM)")
                safety_pen = min(safety_pen, -0.08)
            eff = depmap_eff.get(tg)
            if eff is not None and eff < -0.5:
                safety_flags.append(f"{tg}:DepMap_essential(mean={eff:.2f})")
                safety_pen = min(safety_pen - 0.07, -0.10)
        if len(tgenes) >= 3:
            safety_flags.append(f"polypharmacology({len(tgenes)}_stage_d_targets)")
            safety_pen -= 0.05
        safety_pen = max(-0.25, safety_pen)

        # Pathway support across linked targets
        max_shared_pw = 0
        for tg in tgenes:
            drow = derived_map.get(tg, {})
            if int(drow.get("nalm6_sig_pathway_hits", 0)) > 0 and int(drow.get("gse214319_sig_pathway_hits", 0)) > 0:
                max_shared_pw = max(max_shared_pw, int(drow["nalm6_sig_pathway_hits"]) + int(drow["gse214319_sig_pathway_hits"]))
        pw_score = min(0.10, 0.01 * max_shared_pw)

        # Bioactivity score (biochemical potency only — never proves cellular efficacy!)
        bio_score = 0.0
        if best_tier == "HIGH_CONFIDENCE_SINGLE_PROTEIN_EXACT" and math.isfinite(best_pc):
            bio_score = min(0.10, max(0.03, (best_pc - 4.0) * 0.02))
        elif best_tier == "MODERATE_CONFIDENCE":
            bio_score = 0.03
        if best_moa != "NOT_AVAILABLE":
            bio_score = min(0.12, bio_score + 0.02)

        for ag in TARGET_ANTIGENS:
            # Antigen-specific safety warning (CD33 missing from GTEx/HPA cache; CD276 checkpoint dual role)
            ag_safety_flags = list(safety_flags)
            if ag == "CD33" and "CD33" not in gtex_map:
                ag_safety_flags.append("CD33:missing_GTEx_cache_myeloid_risk")
            if ag == "CD276":
                ag_safety_flags.append("CD276:immune_checkpoint_dual_role_caution")

            # Drug RNA evidence for this specific (compound, antigen)
            ag_rna = c_rna[(c_rna["target_antigen"] == ag) & (c_rna["is_b_all"])] if not c_rna.empty else pd.DataFrame()
            rna_score = 0.0
            rna_dir = "NOT_TESTED"
            rna_datasets: list[str] = []
            rna_modalities: list[str] = []
            has_sig_ball_rna_up = False
            has_sig_ball_rna_down = False
            has_n2_only = False
            if not ag_rna.empty:
                rna_datasets = sorted(set(ag_rna["dataset_id"].astype(str)))
                rna_modalities = sorted(set(ag_rna["modality"].astype(str)))
                lbls = set(ag_rna["evidence_label"].astype(str))
                max_n = int(ag_rna["n_replicates_per_arm"].max()) if "n_replicates_per_arm" in ag_rna.columns else 0
                if max_n > 0 and max_n <= 2:
                    has_n2_only = True
                if "RNA_UP" in lbls:
                    has_sig_ball_rna_up = True
                    rna_dir = "RNA_UP"
                    rna_score = 0.18 if max_n >= 4 else 0.11
                elif "RNA_DOWN" in lbls:
                    has_sig_ball_rna_down = True
                    rna_dir = "RNA_DOWN"
                    rna_score = 0.0
                elif "TREND_UP_NS" in lbls:
                    rna_dir = "TREND_UP_NS"
                    rna_score = 0.04
                elif "TREND_DOWN_NS" in lbls:
                    rna_dir = "TREND_DOWN_NS"
                    rna_score = 0.0
                else:
                    rna_dir = "RNA_NO_SIGNIFICANT_CHANGE"
                    rna_score = 0.01

            # Genetic evidence linking compound's target gene(s) to this antigen
            gen_score = 0.0
            gen_notes: list[str] = []
            for tg in tgenes:
                ge = gen_ev_map.get((tg, ag))
                if not ge:
                    continue
                if pd.notna(ge["nalm6_delta"]):
                    d = float(ge["nalm6_delta"])
                    if d >= 0.03:
                        gen_score = max(gen_score, 0.08)
                        gen_notes.append(f"{tg}->NALM6({d:+.4f})")
                    elif d <= -0.03:
                        gen_notes.append(f"{tg}->NALM6_neg({d:+.4f})")
                if ge.get("gse272398_label") == "RNA_DOWN":
                    gen_notes.append(f"{tg}->GSE272398_DOWN({ge['gse272398_l2fc']:.2f})")
                elif ge.get("gse272398_label") == "RNA_UP":
                    gen_score = max(gen_score, 0.10)
                    gen_notes.append(f"{tg}->GSE272398_UP({ge['gse272398_l2fc']:.2f})")

            # Collateral antigen penalty (excluding the target antigen itself)
            other_losses = [x for x in collateral_losses if not x.startswith(f"{ag}(")]
            col_pen = 0.0
            if other_losses:
                col_pen -= min(0.15, 0.05 * len(other_losses))
            if ag != "CD276" and cd276_rise:
                col_pen -= 0.05
            if has_sig_ball_rna_down:
                col_pen = min(col_pen, -0.15)
            col_pen = max(-0.20, col_pen)

            # B-ALL cell-line compatibility component
            compat_score = 0.08 if rna_datasets else (0.03 if tgenes else 0.0)

            # Uncertainty penalty (n=2 vs 2, single-lane scRNA, biochemical-only)
            unc_pen = 0.0
            if has_n2_only:
                unc_pen -= 0.05
            elif not rna_datasets:
                unc_pen -= 0.04
            if tgenes and any("NALM6" in n for n in gen_notes):
                unc_pen -= 0.02
            unc_pen = max(-0.08, unc_pen)

            raw_sum = gen_score + rna_score + pw_score + bio_score + compat_score + safety_pen + col_pen + unc_pen
            final_score = round(min(0.70, max(0.0, raw_sum)), 4)

            # Confidence tier rubric (strict: HIGH requires post-perturbation surface protein proof -> 0)
            if has_sig_ball_rna_up and not has_n2_only:
                conf = "MODERATE"
                role_label = "CHECKPOINT_UP_CAUTION_RNA_ONLY" if ag == "CD276" else "RESTORATION_HYPOTHESIS_RNA_ONLY"
            elif has_sig_ball_rna_down:
                conf = "MODERATE"
                role_label = "ADVERSE_SIGNAL_RNA_DOWN"
            elif rna_datasets or (best_tier == "HIGH_CONFIDENCE_SINGLE_PROTEIN_EXACT" and math.isfinite(best_pc)):
                conf = "LOW"
                role_label = "EXPLORATORY_HYPOTHESIS"
            else:
                conf = "INSUFFICIENT_EVIDENCE"
                role_label = "INSUFFICIENT_DATA"

            expl = (
                f"gen={gen_score:.2f} + rna={rna_score:.2f} + pw={pw_score:.2f} + "
                f"bio={bio_score:.2f} + compat={compat_score:.2f} + safety={safety_pen:.2f} + "
                f"collat={col_pen:.2f} + uncert={unc_pen:.2f} -> capped={final_score:.4f} (ceiling 0.70; no surface proof)"
            )

            ranking_rows.append(
                {
                    "candidate_name": cinfo["candidate_name"],
                    "molecule_chembl_id": mid,
                    "pubchem_cid": cinfo["pubchem_cid"],
                    "max_phase": cinfo["max_phase"],
                    "molecule_type": cinfo["molecule_type"],
                    "ro5_violations": cinfo["ro5_violations"],
                    "discovery_source": cinfo["discovery_source"],
                    "linked_target_genes": ";".join(tgenes),
                    "target_antigen": ag,
                    "target_antigen_display": TARGET_DISPLAY_MAP[ag],
                    "direction_drug_rna": rna_dir,
                    "role_classification": role_label,
                    "confidence_category": conf,
                    "priority_score_0_to_0_70": final_score,
                    "genetic_evidence_score": round(gen_score, 4),
                    "drug_rna_expression_score": round(rna_score, 4),
                    "pathway_support_score": round(pw_score, 4),
                    "bioactivity_quality_score": round(bio_score, 4),
                    "cell_line_compat_score": round(compat_score, 4),
                    "cellgemma_score": 0.0,
                    "cellgemma_status": cg_status["status"],
                    "safety_selectivity_penalty": round(safety_pen, 4),
                    "collateral_antigen_penalty": round(col_pen, 4),
                    "replicate_uncertainty_penalty": round(unc_pen, 4),
                    "best_pchembl_value": round(best_pc, 3) if math.isfinite(best_pc) else np.nan,
                    "best_assay_quality_tier": best_tier,
                    "best_bioactivity_record": best_std_desc,
                    "mechanism_of_action": best_moa,
                    "drug_rna_datasets": ";".join(rna_datasets),
                    "drug_rna_modalities": ";".join(rna_modalities),
                    "genetic_notes": ";".join(gen_notes),
                    "collateral_flags": ";".join(other_losses + (["CD276_UP_OR_TREND"] if (ag != "CD276" and cd276_rise) else [])),
                    "safety_flags": ";".join(ag_safety_flags),
                    "surface_protein_status": "NOT_MEASURED_POST_TREATMENT",
                    "cellular_efficacy_caveat": "BIOCHEMICAL_POTENCY_NOT_BALL_EFFICACY",
                    "score_explanation": expl,
                }
            )

    tier_order = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "INSUFFICIENT_EVIDENCE": 3}
    role_order = {
        "RESTORATION_HYPOTHESIS_RNA_ONLY": 0,
        "CHECKPOINT_UP_CAUTION_RNA_ONLY": 1,
        "EXPLORATORY_HYPOTHESIS": 2,
        "INSUFFICIENT_DATA": 3,
        "ADVERSE_SIGNAL_RNA_DOWN": 4,
    }
    rank_df = pd.DataFrame(ranking_rows)
    rank_df["_to"] = rank_df["confidence_category"].map(tier_order)
    rank_df["_ro"] = rank_df["role_classification"].map(role_order)
    rank_df = (
        rank_df.sort_values(
            ["_to", "_ro", "priority_score_0_to_0_70", "candidate_name", "target_antigen"],
            ascending=[True, True, False, True, True],
        )
        .drop(columns=["_to", "_ro"])
        .reset_index(drop=True)
    )
    rank_df.insert(0, "overall_rank", np.arange(1, len(rank_df) + 1))

    # Top-10 per antigen concise table (strictly keeping antigens separated)
    top_frames = []
    for ag in TARGET_ANTIGENS:
        sub = rank_df[rank_df["target_antigen"] == ag].head(10).copy()
        top_frames.append(sub)
    top_df = pd.concat(top_frames, ignore_index=True)

    # Mendeley RNA-vs-surface decoupling note preserved for report
    mendeley_summary = {}
    mp = paths.root / MENDELEY_CITE_REL
    if mp.exists():
        mdf = pd.read_csv(mp)
        mendeley_summary = {
            "source_file": str(MENDELEY_CITE_REL).replace("\\", "/"),
            "n_rows": int(len(mdf)),
            "note": "Baseline paired AbSeq vs RNA shows surface CD19 collapse despite near-flat mRNA; RNA never proves surface restoration.",
        }

    rank_csv = paths.reports_dir / "stage_e_compound_antigen_rankings.csv"
    top_csv = paths.reports_dir / "stage_e_top10_per_antigen.csv"
    drug_rna_csv = paths.reports_dir / "stage_e_drug_rna_evidence_separated.csv"
    rank_df.to_csv(rank_csv, index=False)
    top_df.to_csv(top_csv, index=False)
    drug_rna_df.to_csv(drug_rna_csv, index=False)

    summary = {
        "stage": "stage_e",
        "completed_utc": utc_now_iso(),
        "hardcoded_candidates_used": False,
        "score_ceiling_enforced": 0.70,
        "cellgemma_status": cg_status["status"],
        "n_unique_candidates": int(len(cand_records)),
        "n_ranked_pairs": int(len(rank_df)),
        "confidence_counts": {k: int(v) for k, v in rank_df["confidence_category"].value_counts().to_dict().items()},
        "role_counts": {k: int(v) for k, v in rank_df["role_classification"].value_counts().to_dict().items()},
        "mendeley_surface_decoupling_ref": mendeley_summary,
        "outputs": [file_provenance_entry(p, paths.root) for p in (rank_csv, top_csv, drug_rna_csv)],
    }
    write_json_atomic(paths.reports_dir / "stage_e_summary.json", summary)
    logger.info(
        "Stage E complete: %d candidates x 5 antigens = %d pairs | conf=%s | CellGemma=%s",
        len(cand_records),
        len(rank_df),
        summary["confidence_counts"],
        cg_status["status"],
    )
    return summary
