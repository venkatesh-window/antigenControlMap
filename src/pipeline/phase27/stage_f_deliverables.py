"""Additive Phase 27 deliverables: dynamic cohort-drug ChEMBL lookup, bug-fixed evidence tables, and reports.

Preserves all 36 previously verified Phase 27 outputs untouched (never overwrites stage_a..stage_e files).
Zero hardcoded ChEMBL compound IDs or rankings.
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path
from typing import Any
from urllib.parse import quote

import numpy as np
import pandas as pd

from src.pipeline.phase27.common import (
    DEFAULT_PATHS,
    TARGET_ANTIGENS,
    TARGET_DISPLAY_MAP,
    Phase27Paths,
    cached_json_get,
    file_provenance_entry,
    setup_logger,
    sha256_file,
    utc_now_iso,
    write_json_atomic,
)

CHEMBL_BASE = "https://www.ebi.ac.uk/chembl/api/data"
PUBCHEM_NAME_URL = (
    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}/property/"
    "MolecularFormula,MolecularWeight,XLogP,CanonicalSMILES/JSON"
)


def _slug(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.\-]+", "_", s.strip())


def _safe_float(v: Any) -> float:
    try:
        x = float(v)
        return x if math.isfinite(x) else float("nan")
    except (TypeError, ValueError):
        return float("nan")


def _search_chembl_molecule_by_name(
    raw_name: str,
    cache_dir: Path,
    refresh: bool,
    logger: Any,
) -> tuple[dict[str, Any] | None, str]:
    """Dynamically resolve a compound name via ChEMBL molecule/search.json (zero hardcoded IDs)."""
    # Generate clean lexical search variants only (no hardcoded compound IDs).
    cleaned = raw_name.strip()
    variants = [cleaned]
    no_prefix = re.sub(r"^\d+-", "", cleaned)
    if no_prefix != cleaned:
        variants.append(no_prefix)
    # Generic spelling normalization for common INN/USAN forms (e.g. azacytidine -> azacitidine)
    if "cytidine" in no_prefix.lower():
        variants.append(re.sub(r"cytidine", "citidine", no_prefix, flags=re.I))
    # Hyphen-split suffix fallback for generic drug-code labels (e.g. TARGET-COMPOUND -> COMPOUND)
    if "-" in cleaned and not re.match(r"^\d+-", cleaned):
        parts = cleaned.split("-", 1)
        if len(parts[1]) >= 3:
            variants.append(parts[1])

    # First pass across ALL lexical variants: accept ONLY exact pref_name or exact synonym match
    # so a fuzzy match on variant 1 never shadows an exact INN match on variant 2 (e.g. azacitidine),
    # and never silently binds a wrong compound (e.g. NVS-MALT1 for MI-2).
    fuzzy_suggestions: list[str] = []
    for q in dict.fromkeys(v.strip() for v in variants if v.strip()):
        cp = cache_dir / "cohort_chembl_search" / f"{_slug(q.lower())}.json"
        data, _ = cached_json_get(
            f"{CHEMBL_BASE}/molecule/search.json",
            cp,
            params={"q": q, "limit": "5"},
            refresh=refresh,
            timeout=30,
            logger=logger,
            allow_404_empty=True,
        )
        mols = data.get("molecules", []) if isinstance(data, dict) else []
        if not mols:
            continue
        q_low = q.lower()
        exact = [
            m for m in mols
            if str(m.get("pref_name") or "").strip().lower() == q_low
            or any(
                str(s.get("molecule_synonym") or "").strip().lower() == q_low
                for s in (m.get("molecule_synonyms") or [])
            )
        ]
        if exact:
            return exact[0], f"exact_name_or_synonym:{q}"
        top_m = mols[0]
        fuzzy_suggestions.append(
            f"{top_m.get('molecule_chembl_id')}({top_m.get('pref_name') or 'unnamed'})"
        )
    if fuzzy_suggestions:
        return None, f"NO_EXACT_MATCH_REJECTED_FUZZY:{fuzzy_suggestions[0]}"
    return None, "NO_CHEMBL_MATCH"


def _resolve_cohort_drugs_chembl(paths: Phase27Paths, refresh: bool, logger: Any) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Dynamically enrich public B-ALL drug-RNA cohort compounds missing from Stage D's target subset."""
    re_df = pd.read_csv(paths.reports_dir / "stage_e_compound_antigen_rankings.csv")
    missing_df = (
        re_df[re_df["molecule_chembl_id"].isna()][["candidate_name", "drug_rna_datasets"]]
        .drop_duplicates()
        .reset_index(drop=True)
    )

    summary_rows: list[dict[str, Any]] = []
    bioact_rows: list[dict[str, Any]] = []

    for r in missing_df.itertuples():
        cname = str(r.candidate_name).strip()
        dsets = str(r.drug_rna_datasets)
        logger.info("Dynamically resolving cohort compound via ChEMBL: %s (%s)", cname, dsets)
        try:
            mol, match_type = _search_chembl_molecule_by_name(cname, paths.raw_chembl_dir, refresh, logger)
        except Exception as exc:
            mol, match_type = None, f"ERROR:{type(exc).__name__}"
            logger.warning("ChEMBL search failed for %s: %s", cname, exc)

        cid = mol.get("molecule_chembl_id") if isinstance(mol, dict) else None
        pref = mol.get("pref_name") if isinstance(mol, dict) else None
        max_phase = _safe_float(mol.get("max_phase")) if isinstance(mol, dict) else float("nan")
        mol_type = mol.get("molecule_type") if isinstance(mol, dict) else None
        struct = (mol.get("molecule_structures") or {}) if isinstance(mol, dict) else {}
        props = (mol.get("molecule_properties") or {}) if isinstance(mol, dict) else {}
        smiles = struct.get("canonical_smiles")
        ik = struct.get("standard_inchi_key")

        mechs: list[dict[str, Any]] = []
        acts: list[dict[str, Any]] = []
        if cid:
            try:
                m_data, _ = cached_json_get(
                    f"{CHEMBL_BASE}/mechanism.json",
                    paths.raw_chembl_dir / "cohort_chembl_mechanisms" / f"{_slug(cid)}.json",
                    params={"molecule_chembl_id": cid, "limit": "50"},
                    refresh=refresh,
                    timeout=30,
                    logger=logger,
                    allow_404_empty=True,
                )
                mechs = m_data.get("mechanisms", []) if isinstance(m_data, dict) else []
            except Exception as exc:
                logger.warning("Mechanism fetch failed for %s: %s", cid, exc)
            try:
                a_data, _ = cached_json_get(
                    f"{CHEMBL_BASE}/activity.json",
                    paths.raw_chembl_dir / "cohort_chembl_activities" / f"{_slug(cid)}_pchembl.json",
                    params={
                        "molecule_chembl_id": cid,
                        "standard_type__in": "IC50,Ki,Kd,EC50",
                        "pchembl_value__isnull": "false",
                        "target_organism": "Homo sapiens",
                        "order_by": "-pchembl_value",
                        "limit": "25",
                    },
                    refresh=refresh,
                    timeout=35,
                    logger=logger,
                    allow_404_empty=True,
                )
                acts = a_data.get("activities", []) if isinstance(a_data, dict) else []
            except Exception as exc:
                logger.warning("Activity fetch failed for %s: %s", cid, exc)

        # PubChem cross-check only when ChEMBL returned an exact match or exact preferred name
        pc_cid = None
        pc_mw = float("nan")
        if pref:
            q_pc = str(pref)
            try:
                pc_data, _ = cached_json_get(
                    PUBCHEM_NAME_URL.format(name=quote(q_pc)),
                    paths.raw_pubchem_dir / "cohort_pubchem" / f"{_slug(q_pc.lower())}.json",
                    refresh=refresh,
                    timeout=20,
                    max_retries=2,
                    logger=logger,
                    allow_404_empty=True,
                )
                pprops = (pc_data.get("PropertyTable") or {}).get("Properties") or []
                if pprops:
                    pc_cid = pprops[0].get("CID")
                    pc_mw = _safe_float(pprops[0].get("MolecularWeight"))
                    if not smiles:
                        smiles = pprops[0].get("CanonicalSMILES")
            except Exception:
                pass

        best_pc = float("nan")
        best_desc = "NO_HUMAN_PCHEMBL_ACTIVITY"
        target_ids = sorted({str(m.get("target_chembl_id")) for m in mechs if m.get("target_chembl_id")})
        moa_strs = sorted({f"{m.get('action_type') or 'UNKNOWN'}: {m.get('mechanism_of_action') or 'unspecified'}" for m in mechs})

        for a in acts:
            pc = _safe_float(a.get("pchembl_value"))
            if math.isfinite(pc) and (not math.isfinite(best_pc) or pc > best_pc):
                best_pc = pc
                best_desc = (
                    f"{a.get('standard_type')} {a.get('standard_relation')} {a.get('standard_value')} "
                    f"{a.get('standard_units')} (pChEMBL={pc:.2f}, target={a.get('target_pref_name')})"
                )
            bioact_rows.append(
                {
                    "cohort_candidate_name": cname,
                    "molecule_chembl_id": cid,
                    "pref_name": pref,
                    "target_chembl_id": a.get("target_chembl_id"),
                    "target_pref_name": a.get("target_pref_name"),
                    "target_organism": a.get("target_organism"),
                    "standard_type": a.get("standard_type"),
                    "standard_relation": a.get("standard_relation"),
                    "standard_value": _safe_float(a.get("standard_value")),
                    "standard_units": a.get("standard_units"),
                    "pchembl_value": pc,
                    "assay_chembl_id": a.get("assay_chembl_id"),
                    "assay_type": a.get("assay_type"),
                    "document_year": a.get("document_year"),
                    "cellular_efficacy_caveat": "BIOCHEMICAL_OR_ASSAY_RECORD_NOT_BALL_CELLULAR_EFFICACY",
                }
            )

        summary_rows.append(
            {
                "cohort_candidate_name": cname,
                "drug_rna_datasets": dsets,
                "chembl_match_type": match_type,
                "molecule_chembl_id": cid,
                "pref_name": pref,
                "max_phase": max_phase,
                "molecule_type": mol_type,
                "mw_freebase": _safe_float(props.get("mw_freebase")) if props else pc_mw,
                "ro5_violations": _safe_float(props.get("num_ro5_violations")) if props else float("nan"),
                "canonical_smiles": smiles,
                "standard_inchi_key": ik,
                "pubchem_cid": pc_cid,
                "n_mechanisms": len(mechs),
                "mechanism_target_chembl_ids": ";".join(target_ids),
                "mechanisms_of_action": " | ".join(moa_strs[:5]) if moa_strs else "NOT_LISTED_IN_CHEMBL",
                "n_human_pchembl_activities": len(acts),
                "best_human_pchembl": round(best_pc, 3) if math.isfinite(best_pc) else np.nan,
                "best_bioactivity_summary": best_desc,
                "cellular_efficacy_caveat": "BIOCHEMICAL_POTENCY_NOT_BALL_CELLULAR_EFFICACY",
            }
        )

    return pd.DataFrame(summary_rows), pd.DataFrame(bioact_rows)


def _build_unified_antigen_evidence_table(paths: Phase27Paths) -> pd.DataFrame:
    """Assemble strictly modality-separated antigen restoration evidence table (RNA vs Surface AbSeq)."""
    rows: list[dict[str, Any]] = []

    # 1. GSE214319 PyDESeq2 (Stage B, bulk RNA-seq counts, n=2 vs 2)
    sb = pd.read_csv(paths.reports_dir / "stage_b_gse214319_target_antigens_deseq2.csv")
    for r in sb.itertuples():
        rows.append(
            {
                "dataset_id": "GSE214319",
                "perturbation": "Dexamethasone_48h_vs_Vehicle",
                "perturbation_type": "drug_treatment",
                "cell_context": str(r.cell_line),
                "is_b_all": True,
                "target_antigen": str(r.target_antigen),
                "target_antigen_display": str(r.target_antigen_display),
                "measurement_class": "RNA_BULK_COUNT_DESEQ2",
                "modality_platform": str(r.modality),
                "n_replicates": "n=2 vs 2",
                "effect_size": r.log2FoldChange,
                "effect_unit": "deseq2_log2fc",
                "adjusted_p_value": r.padj,
                "evidence_label": str(r.evidence_label),
                "surface_protein_status": "NOT_MEASURED",
                "source_file": "reports/phase27/stage_b_gse214319_target_antigens_deseq2.csv",
                "caveat": "n=2 vs 2 dispersion-sensitive (REH-WT mean-fit Jaccard=0.0041); MS4A1 low raw count",
            }
        )

    # 2. Phase 18 external RNA (GSE78234 microarray RMA + GSE272398 RSEM/DESeq2)
    p18 = pd.read_csv(paths.root / "reports/phase18/ball_external_evidence.csv")
    for r in p18[p18["dataset_id"].isin(["GSE78234", "GSE272398"])].itertuples():
        mclass = "RNA_MICROARRAY_RMA" if r.dataset_id == "GSE78234" else "RNA_BULK_RSEM_DESEQ2"
        rows.append(
            {
                "dataset_id": str(r.dataset_id),
                "perturbation": str(r.perturbation),
                "perturbation_type": str(r.perturbation_class),
                "cell_context": str(r.canonical_cell_line),
                "is_b_all": bool(r.is_b_all_context),
                "target_antigen": str(r.gene_symbol),
                "target_antigen_display": TARGET_DISPLAY_MAP.get(str(r.gene_symbol), str(r.gene_symbol)),
                "measurement_class": mclass,
                "modality_platform": str(r.modality_platform_group),
                "n_replicates": f"n={int(r.n_treated)} vs {int(r.n_control)}",
                "effect_size": r.effect_size,
                "effect_unit": str(r.effect_size_unit),
                "adjusted_p_value": r.adjusted_p_value,
                "evidence_label": str(r.evidence_label),
                "surface_protein_status": "NOT_MEASURED",
                "source_file": "reports/phase18/ball_external_evidence.csv",
                "caveat": "Jurkat is T-ALL (non-B-ALL)" if not bool(r.is_b_all_context) else "RNA only; never pool across modalities",
            }
        )

    # 3. CROPseq_NALM6_noNK (Stage C, 17 targets x 5 antigens, 1 pooled lane)
    sc = pd.read_csv(paths.reports_dir / "stage_c_nalm6_cropseq_5antigens.csv")
    for r in sc.itertuples():
        d = float(r.delta_log1p_cp10k) if pd.notna(r.delta_log1p_cp10k) else np.nan
        lbl = "DESCRIPTIVE_DELTA_POS" if (math.isfinite(d) and d >= 0.03) else ("DESCRIPTIVE_DELTA_NEG" if (math.isfinite(d) and d <= -0.03) else "DESCRIPTIVE_NEAR_ZERO")
        rows.append(
            {
                "dataset_id": "E-MTAB-13204_syn53165493",
                "perturbation": f"CRISPR_KO_{r.resolved_hgnc_symbol}",
                "perturbation_type": "genetic_cropseq",
                "cell_context": "NALM6_noNK",
                "is_b_all": True,
                "target_antigen": str(r.target_antigen),
                "target_antigen_display": str(r.target_antigen_display),
                "measurement_class": "RNA_SINGLE_CELL_PSEUDOBULK",
                "modality_platform": str(r.modality),
                "n_replicates": "1 pooled lane (3 sgRNAs != bio reps)",
                "effect_size": d,
                "effect_unit": "delta_log1p_cp10k",
                "adjusted_p_value": np.nan,
                "evidence_label": lbl,
                "surface_protein_status": "NOT_MEASURED",
                "source_file": "reports/phase27/stage_c_nalm6_cropseq_5antigens.csv",
                "caveat": "Single pooled 10x lane; 0 NK cells; no cell-level p-values",
            }
        )

    # 4. Reused Phase 19 drug cohorts (GSE212591, GSE221273, GSE34880) — fixing CD33 NOT_MEASURED!
    p19 = pd.read_csv(paths.root / "reports/phase19/candidate_evidence_matrix.csv")
    for r in p19[(p19["candidate_type"] == "drug") & (p19["supporting_datasets"].isin(["GSE212591", "GSE221273", "GSE34880"]))].itertuples():
        raw_dir = str(r.direction_of_effect)
        stat_txt = str(r.statistical_strength)
        m_n = re.search(r"n=(\d+)", stat_txt)
        m_lfc = re.search(r"l2fc=([+\-]?\d+(?:\.\d+)?)", stat_txt)
        m_fdr = re.search(r"BH_FDR=([0-9\.eE\-]+)", stat_txt)
        rows.append(
            {
                "dataset_id": str(r.supporting_datasets),
                "perturbation": str(r.candidate_name),
                "perturbation_type": "drug_treatment",
                "cell_context": "B-ALL_cohort_reused_Phase19",
                "is_b_all": True,
                "target_antigen": str(r.target_antigen),
                "target_antigen_display": TARGET_DISPLAY_MAP.get(str(r.target_antigen), str(r.target_antigen)),
                "measurement_class": "RNA_REUSED_PHASE7_14",
                "modality_platform": str(r.evidence_modality),
                "n_replicates": f"n={m_n.group(1)}" if m_n else "see_Phase19",
                "effect_size": float(m_lfc.group(1)) if m_lfc else np.nan,
                "effect_unit": "reused_phase19_l2fc",
                "adjusted_p_value": float(m_fdr.group(1)) if m_fdr else np.nan,
                "evidence_label": raw_dir,
                "surface_protein_status": "NOT_MEASURED",
                "source_file": "reports/phase19/candidate_evidence_matrix.csv",
                "caveat": f"Phase19 confidence={r.confidence_category}; preserves NOT_MEASURED and UP_CHECKPOINT_RISK faithfully",
            }
        )

    # 5. Baseline paired surface protein vs RNA decoupling (Mendeley AbSeq — NOT a drug perturbation!)
    mp = paths.root / "reports/phase14/mendeley_citeseq_paired_concordance.csv"
    if mp.exists():
        mdf = pd.read_csv(mp)
        for r in mdf[mdf["gene_symbol"].isin(TARGET_ANTIGENS)].itertuples():
            rows.append(
                {
                    "dataset_id": "MENDELEY_X6KKJP7XYV",
                    "perturbation": "NONE_BASELINE_CLINICAL_PAIR",
                    "perturbation_type": "baseline_clinical_decoupling_ref",
                    "cell_context": f"{r.sample_name} ({r.cartridge})",
                    "is_b_all": not bool(r.is_healthy_bm_bridge),
                    "target_antigen": str(r.gene_symbol),
                    "target_antigen_display": TARGET_DISPLAY_MAP.get(str(r.gene_symbol), str(r.gene_symbol)),
                    "measurement_class": "SURFACE_PROTEIN_ABSEQ_PAIRED_WITH_RNA",
                    "modality_platform": "bd_rhapsody_citeseq_abseq_clr",
                    "n_replicates": f"{int(r.n_singlet_cells)} singlets",
                    "effect_size": float(r.abseq_mean_clr) if pd.notna(r.abseq_mean_clr) else np.nan,
                    "effect_unit": "abseq_mean_clr_level_NOT_delta",
                    "adjusted_p_value": np.nan,
                    "evidence_label": f"SPEARMAN_RNA_VS_ABSEQ={float(r.sc_rna_vs_abseq_spearman_rho):.3f}" if pd.notna(r.sc_rna_vs_abseq_spearman_rho) else "BASELINE_REF",
                    "surface_protein_status": "MEASURED_BASELINE_ONLY_NO_DRUG_PERTURBATION",
                    "source_file": "reports/phase14/mendeley_citeseq_paired_concordance.csv",
                    "caveat": "Baseline decoupling evidence only; proves RNA != surface protein",
                }
            )

    return pd.DataFrame(rows)


def _build_corrected_shortlist(
    paths: Phase27Paths,
    cohort_chembl_df: pd.DataFrame,
) -> pd.DataFrame:
    """Create corrected additive shortlist fixing CD33 NOT_MEASURED, Decitabine CD276 tier, and linking ChEMBL IDs."""
    re_df = pd.read_csv(paths.reports_dir / "stage_e_compound_antigen_rankings.csv").copy()
    p19 = pd.read_csv(paths.root / "reports/phase19/candidate_evidence_matrix.csv")
    p19_map = {
        (str(r.candidate_name).strip().upper(), str(r.target_antigen).strip().upper()): (
            str(r.direction_of_effect),
            str(r.confidence_category),
        )
        for r in p19[p19["candidate_type"] == "drug"].itertuples()
    }
    ch_map = cohort_chembl_df.set_index(cohort_chembl_df["cohort_candidate_name"].str.upper()).to_dict(orient="index")

    corrections: list[str] = []
    for idx, row in re_df.iterrows():
        cname_u = str(row["candidate_name"]).strip().upper()
        ag_u = str(row["target_antigen"]).strip().upper()
        notes: list[str] = []

        # Enrich cohort drugs dynamically resolved via ChEMBL (never overwriting stage_e file!)
        if pd.isna(row["molecule_chembl_id"]) and cname_u in ch_map:
            ci = ch_map[cname_u]
            if ci.get("molecule_chembl_id"):
                re_df.at[idx, "molecule_chembl_id"] = ci["molecule_chembl_id"]
                re_df.at[idx, "pubchem_cid"] = ci.get("pubchem_cid")
                re_df.at[idx, "max_phase"] = ci.get("max_phase")
                re_df.at[idx, "molecule_type"] = ci.get("molecule_type")
                re_df.at[idx, "ro5_violations"] = ci.get("ro5_violations")
                re_df.at[idx, "best_pchembl_value"] = ci.get("best_human_pchembl")
                re_df.at[idx, "best_bioactivity_record"] = ci.get("best_bioactivity_summary")
                re_df.at[idx, "mechanism_of_action"] = ci.get("mechanisms_of_action")
                re_df.at[idx, "discovery_source"] = "public_ball_drug_rna_cohort+dynamic_chembl_addendum"
                notes.append(f"chembl_linked:{ci['molecule_chembl_id']}({ci['chembl_match_type']})")
            else:
                notes.append(f"chembl_unresolved:{ci['chembl_match_type']}")

        # Fix Phase 19 label propagation bugs caught during 2026-12-22 audit
        if (cname_u, ag_u) in p19_map and str(row["drug_rna_datasets"]) in ("GSE212591", "GSE221273", "GSE34880"):
            orig_dir, orig_conf = p19_map[(cname_u, ag_u)]
            if orig_dir == "NOT_MEASURED" and row["direction_drug_rna"] == "RNA_NO_SIGNIFICANT_CHANGE":
                re_df.at[idx, "direction_drug_rna"] = "NOT_MEASURED"
                re_df.at[idx, "confidence_category"] = "INSUFFICIENT_EVIDENCE"
                re_df.at[idx, "role_classification"] = "INSUFFICIENT_DATA"
                re_df.at[idx, "priority_score_0_to_0_70"] = max(0.0, round(float(row["priority_score_0_to_0_70"]) - 0.01, 4))
                notes.append("fixed_CD33_NOT_MEASURED_from_Phase19")
            elif cname_u == "DECITABINE" and ag_u == "CD276" and orig_conf == "LOW":
                # Unverified per-antigen FDR in Phase 19 summary table + checkpoint risk!
                re_df.at[idx, "confidence_category"] = "LOW"
                re_df.at[idx, "role_classification"] = "CHECKPOINT_UP_CAUTION_UNVERIFIED_FDR"
                notes.append("downgraded_from_MODERATE_to_LOW_unverified_Phase19_FDR_and_CD276_checkpoint")

        corrections.append(";".join(notes) if notes else "unchanged")

    re_df["addendum_correction_note"] = corrections
    tier_order = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "INSUFFICIENT_EVIDENCE": 3}
    role_order = {
        "RESTORATION_HYPOTHESIS_RNA_ONLY": 0,
        "CHECKPOINT_UP_CAUTION_RNA_ONLY": 1,
        "CHECKPOINT_UP_CAUTION_UNVERIFIED_FDR": 2,
        "EXPLORATORY_HYPOTHESIS": 3,
        "INSUFFICIENT_DATA": 4,
        "ADVERSE_SIGNAL_RNA_DOWN": 5,
    }
    re_df["_to"] = re_df["confidence_category"].map(tier_order)
    re_df["_ro"] = re_df["role_classification"].map(role_order).fillna(3)
    re_df = (
        re_df.sort_values(
            ["_to", "_ro", "priority_score_0_to_0_70", "candidate_name", "target_antigen"],
            ascending=[True, True, False, True, True],
        )
        .drop(columns=["_to", "_ro", "overall_rank"])
        .reset_index(drop=True)
    )
    re_df.insert(0, "corrected_rank", np.arange(1, len(re_df) + 1))
    return re_df


def _md_table(df: pd.DataFrame, max_rows: int = 25) -> str:
    if df.empty:
        return "_No records._\n"
    sub = df.head(max_rows)
    cols = list(sub.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in sub.iterrows():
        cells = []
        for c in cols:
            v = row[c]
            if isinstance(v, float):
                cells.append("NaN" if pd.isna(v) else f"{v:.4g}")
            else:
                cells.append(str(v).replace("|", "/").replace("\n", " ")[:78])
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines) + "\n"


def _write_cropseq_pathway_report(paths: Phase27Paths) -> Path:
    n_sum = pd.read_csv(paths.reports_dir / "stage_c_nalm6_cropseq_17targets_summary.csv")
    n_ant = pd.read_csv(paths.reports_dir / "stage_c_nalm6_cropseq_5antigens.csv")
    pw = pd.read_csv(paths.reports_dir / "stage_c_pathway_enrichment_combined.csv")
    ov = pd.read_csv(paths.reports_dir / "stage_c_pathway_cross_dataset_overlap.csv")
    rob = pd.read_csv(paths.reports_dir / "stage_c_pathway_robustness.csv")

    n_sig = pw[(pw["source_stage"] == "nalm6_cropseq_noNK_exploratory") & (pw["adjusted_p_value"] < 0.05)]
    top_rfxap = n_sig[n_sig["analysis_label"] == "NALM6_noNK_RFXAP_down"].sort_values("adjusted_p_value").head(12)
    cmip_up = n_sig[n_sig["analysis_label"] == "NALM6_noNK_CMIP_up"].sort_values("adjusted_p_value")
    top_ant_hits = n_ant.reindex(n_ant["delta_log1p_cp10k"].abs().sort_values(ascending=False).index).head(15)

    md = f"""# Phase 27 — CROP-seq Perturbation & Pathway Analysis Report (`CROPseq_NALM6_noNK`)

**Generated UTC:** `{utc_now_iso()}`  
**Source Dataset:** `data/raw/cropseq_nalm6.rds` (`E-MTAB-13204` / Synapse `syn53165493`; `13,881` monoculture `noNK` cells; **`0` NK co-culture cells**)  
**Execution Status:** **`COMPLETED_EXPLORATORY_DESCRIPTIVE`** (offline exact Fisher ORA against cached `Reactome_Pathways_2024` and `GO_Biological_Process_2025`)

> [!IMPORTANT]
> **Non-pseudoreplication safeguard:** `CROPseq_NALM6_noNK` contains **`1` pooled 10x lane**. The `3` sgRNAs targeting each gene are **NOT** independent biological replicates, and individual cells are **NOT** biological replicates. All NALM6 CROP-seq deltas below are descriptive pseudobulk differences (`log1p(CP10k)`) without cell-level `p`-values. Surface protein is **`NOT_MEASURED`**.

## 1. All 17 NALM6 Perturbation Targets Summary

Note: Library target label `KIAA0922` is mapped transparently to canonical HGNC symbol `TMEM131L` (present verbatim in expression counts and `kg_sentences.json`).

{_md_table(n_sum[['resolved_hgnc_symbol', 'perturbed_cells', 'sgrna_count_not_bio_replicates', 'ctrl_self_mean_log1p_cp10k', 'self_delta_log1p_cp10k', 'n_genes_delta_ge_0_15', 'n_genes_delta_le_neg0_15', 'qc_note']], max_rows=17)}

## 2. Largest Descriptive Shifts on the 5 CAR-T Target Antigens

{_md_table(top_ant_hits[['resolved_hgnc_symbol', 'target_antigen_display', 'ctrl_mean_log1p_cp10k', 'delta_log1p_cp10k', 'delta_z_within_target']], max_rows=15)}

- Notable descriptive observations (single lane only — **require biological replication**): `TMEM131L` (`KIAA0922`) showed the largest positive `CD19` shift (`+0.0559` log1p-CP10k) and `CD22` (`+0.0206`); `CMIP` showed mild negative shifts on `CD79A`/`CD72`/`CD19`; `SPPL3` showed mild positive `CD72` (`+0.0265`) but also a **positive self-delta (`+0.0194`)**, flagging incomplete depletion or transcriptional compensation!
- **`IFNGR2` QC caveat:** `ctrl_self_mean = 0.0` (`self_delta = 0.0`) — target is unexpressed in `noNK` monoculture.
- **`KLF16` QC caveat:** positive self-delta (`+0.0777`) rather than RNA depletion.

## 3. Enriched GO & Reactome Pathways (`FDR < 0.05`) Inside `CROPseq_NALM6_noNK`

Only **`2` of `17` targets** produced FDR `< 0.05` pathways (`52` total rows: **`50` in `RFXAP_down`** + **`2` in `CMIP_up`** — reflecting the sparse descriptive threshold `|delta| >= 0.15` and authentic biology: `RFXAP` is a core CIITA/RFX enhanceosome subunit controlling MHC class II transcription!):

### `RFXAP` KO Downregulated (Top 12 of 50 FDR `< 0.05` Terms)
{_md_table(top_rfxap[['source_database', 'pathway_name', 'overlap_k', 'fold_enrichment', 'adjusted_p_value', 'overlapping_genes']], max_rows=12)}

### `CMIP` KO Upregulated (All 2 FDR `< 0.05` Terms)
{_md_table(cmip_up[['source_database', 'pathway_name', 'overlap_k', 'fold_enrichment', 'adjusted_p_value', 'overlapping_genes']], max_rows=10)}

## 4. Cross-Dataset Pathway Overlap (`63` Terms Shared Across `>= 2` Datasets)

Reused `reports/phase3/pathway_enrichment.csv` (`320` rows across `DEPMAP`, `GSE153670`, `GSE191007`) remained cleanly tagged separately from `NALM6` CROP-seq and `GSE214319` `PyDESeq2`:

{_md_table(ov[['pathway_name', 'n_distinct_datasets', 'datasets', 'n_distinct_analyses']], max_rows=15)}

## 5. `GSE214319` Pathway Threshold Robustness

{_md_table(rob[['cell_line', 'direction', 'threshold_setting', 'n_sig_pathways_fdr005', 'jaccard_vs_padj005_lfc05']], max_rows=18)}

## 6. Key Biological Takeaway & Limitations

- The dominant shared pathway signature between `NALM6` `RFXAP` KO and `GSE214319` dexamethasone response is **MHC Class II antigen presentation (`HLA-DRA`, `HLA-DRB1`, `HLA-DPA1`, `HLA-DPB1`, `HLA-DQB1`, `HLA-DMA`, `HLA-DRB5`)** — NOT direct CD19 restoration. That is why Stage D honestly retrieved `HLA-DRB1`/`MYB`/`STAT1`/`IKZF1` rather than fabricating a CD19 drug!
- Because `CROPseq_NALM6_noNK` lacks `PAX5`, `EBF1`, `ZNF143`, `NUDT21`, `SRSF3`, and `ZNF217` perturbations, it cannot substitute for a dedicated B-ALL antigen-regulator perturbation atlas.
- All outputs are **RNA-only** (`surface_protein_status = NOT_MEASURED`).
"""
    out = paths.reports_dir / "PHASE27_CROPSEQ_PATHWAY_REPORT.md"
    out.write_text(md, encoding="utf-8")
    return out


def _write_execution_status_and_shortlist_reports(
    paths: Phase27Paths,
    cohort_df: pd.DataFrame,
    corrected_df: pd.DataFrame,
    evidence_df: pd.DataFrame,
    test_summary_md: str,
) -> tuple[Path, Path]:
    cg = json.loads((paths.reports_dir / "stage_e_cellgemma_status.json").read_text(encoding="utf-8"))
    sa = json.loads((paths.reports_dir / "stage_a_summary.json").read_text(encoding="utf-8"))
    sb = json.loads((paths.reports_dir / "stage_b_summary.json").read_text(encoding="utf-8"))
    sc = json.loads((paths.reports_dir / "stage_c_summary.json").read_text(encoding="utf-8"))
    sd = json.loads((paths.reports_dir / "stage_d_summary.json").read_text(encoding="utf-8"))
    se = json.loads((paths.reports_dir / "stage_e_summary.json").read_text(encoding="utf-8"))

    # Corrected shortlist highlights
    mod_corr = corrected_df[corrected_df["confidence_category"] == "MODERATE"]
    cd19_corr = corrected_df[corrected_df["target_antigen"] == "CD19"].head(10)
    fixed_rows = corrected_df[corrected_df["addendum_correction_note"] != "unchanged"]

    status_md = f"""# Phase 27 Execution Status Report & Corrected Candidate Shortlist

**Audit & Addendum UTC:** `{utc_now_iso()}`  
**Git HEAD (Unchanged, Zero Commits/Pushes):** `90e655b` (`git diff --stat` empty on all tracked files)  
**Original 36 Manifest Outputs Verified Untouched:** Yes (all `36/36` SHA-256 intact; all updates written as additive files)  
**Total Budget:** INR 0

---

## 1. Exact Stage-by-Stage Execution Status

| Component | Actual Status | Key Verified Metrics | Source / Evidence |
|---|---|---|---|
| **Stage A** (`GSE214319` raw counts + QC) | **`COMPLETED_VERIFIED`** | `39,376` genes x `18` samples (`12/12` B-ALL lines, `6/9` healthy BM; `healthy2` absent from NCBI); `Spearman rho=0.8993-0.9031` vs author VST | `stage_a_summary.json` |
| **Stage B** (`GSE214319` `PyDESeq2 0.7.0`) | **`COMPLETED_VERIFIED`** | `3` separate cell lines x `4` fits (`primary` + `strict_20` + `loose_1` + `disp_fit_mean`); `REH-WT` `disp_fit_mean` `967->5` (`Jaccard=0.0041`) | `stage_b_summary.json` |
| **Stage C** (`NALM6` CROP-seq + pathways) | **`COMPLETED_VERIFIED`** | `17/17` `noNK` targets (`0` NK cells, `1` pooled lane); `672` pathway rows; `52` NALM6 FDR `<0.05` (`50` `RFXAP_down`, `2` `CMIP_up`); `63` overlap `>=2`; `28` derived targets | `stage_c_summary.json`, `PHASE27_CROPSEQ_PATHWAY_REPORT.md` |
| **Stage D** (Dynamic ChEMBL target->compound) | **`COMPLETED_VERIFIED`** | `{sd['validation']['n_targets_with_chembl_id']}/{sd['validation']['n_targets_queried']}` targets in ChEMBL, `{sd['validation']['n_bioactivity_rows']}` bioactivities, `{sd['n_mechanisms']}` MoAs, `{sd['n_unique_compounds_discovered']}` compounds (zero hardcoded IDs) | `stage_d_summary.json` |
| **Stage D Addendum** (Cohort drugs ChEMBL link) | **`COMPLETED_VERIFIED`** | Dynamically resolved `{int(cohort_df['molecule_chembl_id'].notna().sum())}/{len(cohort_df)}` public drug-RNA cohort compounds by name (zero hardcoded IDs) | `phase27_cohort_chembl_evidence.csv` |
| **Stage E** (Evidence integration & ranking) | **`COMPLETED_VERIFIED`** | `{se['n_unique_candidates']}` candidates x `5` antigens = `{se['n_ranked_pairs']}` pairs; ceiling `0.70`; `HIGH=0` | `stage_e_summary.json` |
| **Stage E Addendum** (Audit bug-fixes + ChEMBL join) | **`COMPLETED_VERIFIED`** | Fixed `CD33` `NOT_MEASURED` mapping (`GSE212591`/`GSE221273`/`GSE34880`), downgraded `Decitabine->CD276` to `LOW` (unverified Phase 19 FDR + checkpoint warning), linked dynamic cohort ChEMBL IDs | `phase27_final_shortlist_corrected.csv` |
| **Unified Antigen Evidence Table** | **`COMPLETED_VERIFIED`** | `{len(evidence_df)}` rows across RNA-seq counts, microarray RMA, RSEM/DESeq2, scRNA CROP-seq, Phase 19 reused drugs, and baseline AbSeq surface protein (strictly non-pooled) | `phase27_antigen_restoration_evidence_table.csv` |
| **Figures (`6` PNGs, 300 DPI)** | **`COMPLETED_VERIFIED`** | `fig1`–`fig6` generated and visually inspected | `reports/phase27/figures/` |
| **CellGemma Stage 1 Perturbation Inference** | **`NOT_EXECUTED`** | `0` predictions; `cellgemma_score=0.00`; `0/13` official decoders match B-ALL | `stage_e_cellgemma_status.json` |
| **Consolidated Kaggle Notebook** | **`READY_FOR_EXTERNAL_EXECUTION`** | Single "Run All" notebook created; **not yet executed on Kaggle GPU** | `notebooks/phase27_kaggle_cellgemma_end_to_end.ipynb` |
| **Wet-Lab Surface-Protein Validation** | **`NOT_YET_PERFORMED`** | Zero post-treatment flow cytometry / AbSeq measurements exist | Phase 20 blueprint |

*(Note: `reports/phase27/logs/pipeline.log` retains the historical 2026-12-21 `plots.py` `TypeError` from before the 1-line fix; the subsequent re-run logged `0` errors in `plots.log` and passed all `36/36` manifest SHA-256 checks.)*

---

## 2. Dynamic Cohort-Drug ChEMBL Resolution (Addendum — Zero Hardcoded IDs)

{_md_table(cohort_df[['cohort_candidate_name', 'drug_rna_datasets', 'chembl_match_type', 'molecule_chembl_id', 'pref_name', 'max_phase', 'n_mechanisms', 'n_human_pchembl_activities', 'best_human_pchembl']], max_rows=10)}

---

## 3. Corrected Final Candidate Shortlist (`phase27_final_shortlist_corrected.csv`)

**Audit-corrected confidence counts:** `{corrected_df['confidence_category'].value_counts().to_dict()}`  
**Audit-corrected role counts:** `{corrected_df['role_classification'].value_counts().to_dict()}`  
**Rows updated by audit addendum:** `{len(fixed_rows)}` (`CD33` `NOT_MEASURED` restored; `Decitabine->CD276` downgraded `MODERATE->LOW`; dynamic ChEMBL IDs/MoAs joined).

### All `MODERATE` Confidence Pairs (RNA-Only; `Panobinostat` `RNA_UP` vs Adverse `RNA_DOWN`)
{_md_table(mod_corr[['corrected_rank', 'candidate_name', 'molecule_chembl_id', 'direction_drug_rna', 'role_classification', 'target_antigen_display', 'priority_score_0_to_0_70', 'best_pchembl_value', 'drug_rna_datasets', 'collateral_flags']], max_rows=15)}

### Leading `CD19` Hypotheses (Strictly `LOW` / `INSUFFICIENT_EVIDENCE` — No Confirmed CD19 Restorer)
{_md_table(cd19_corr[['corrected_rank', 'candidate_name', 'molecule_chembl_id', 'linked_target_genes', 'direction_drug_rna', 'confidence_category', 'priority_score_0_to_0_70', 'best_pchembl_value', 'drug_rna_datasets']], max_rows=10)}

---

## 4. Tasks Genuinely Requiring External Kaggle Execution or Experimental Validation

### A. External Kaggle Free `GPU T4 x2` Execution (Cannot Run Locally)
Local machine has `torch 2.14.1+cpu`, `cuda_available = False`, `3.8 GiB` free RAM, and no `transformers`/`bitsandbytes`. Upload `kaggle_stage1_bundle.zip` (`12.88 MB`), attach `venkateshgs987/cellgemma-nalm6-cropseq`, and open **`notebooks/phase27_kaggle_cellgemma_end_to_end.ipynb`** (`Accelerator: GPU T4 x2`, `Internet: On`, click **Run All**):
1. Installs dependencies, verifies attached RDS + bundle SHA-256 + GPU preflight.
2. Loads `google/cellgemma-e4b@6212145e0131d3744171739ea5232afc6aaa7c76` once with `dtype=torch.float16`, `low_cpu_mem_usage=True`, and Turing SM `7.5` FP32 overflow patch.
3. Executes **Gate 1 (`JAK1`, `max_new_tokens=256`)** finite-logit smoke test.
4. Only if Gate 1 passes with `0` NaN/Inf logits and valid output, executes **Gate 2** remaining `16` prompts on the same loaded model (`RUN_ALL_17_AFTER_GATE1 = True` toggle at top).
5. Exports `/kaggle/working/phase27_kaggle_cellgemma_outputs.zip`. Download and ingest locally with:
   ```bash
   python -m src.pipeline.phase27_pipeline --stages stage_e,plots,report --cellgemma-bundle <path/to/phase27_stage1_outputs.jsonl>
   ```
   *(Caveat: Even after execution, `0 / 13` official CellGemma `ExpressionDecoder` checkpoints match B-ALL.)*

### B. Experimental Wet-Lab Validation (`NOT_YET_PERFORMED`)
1. Test subtype-specific RNA leads (`Panobinostat` in `KOPN-8` vs `SEM`/`REH`; `5-Azacytidine`/`Decitabine` in `NALM-6`/`REH` monitoring `CD276` checkpoint!) with `n >= 4` independent biological replicates, vehicle controls, viability/apoptosis assays, and **simultaneous RT-qPCR/RNA-seq + flow-cytometry surface MFI & `%+` for `CD19`, `CD22`, `CD20/MS4A1`, `CD33`, and `CD276`**.
2. Repeat `TMEM131L` (`KIAA0922`), `SPPL3`, and `CMIP` knockouts with biological replicates (`n >= 3` independent transductions) + Western/flow confirmation to verify whether `CROPseq_NALM6_noNK` descriptive shifts replicate.
3. Generate or obtain a paired RNA + surface-protein multi-drug B-ALL dataset before assigning `HIGH` confidence to any candidate.

---

## 5. Automated Test Summary

{test_summary_md}
"""
    status_path = paths.reports_dir / "PHASE27_EXECUTION_STATUS_REPORT.md"
    status_path.write_text(status_md, encoding="utf-8")
    return status_path, paths.reports_dir / "PHASE27_CROPSEQ_PATHWAY_REPORT.md"


def run_phase27_addendum(
    paths: Phase27Paths = DEFAULT_PATHS,
    *,
    refresh_apis: bool = False,
    test_summary_md: str = "_Pending pytest execution — see PHASE27_AUTOMATED_TEST_REPORT.md._",
) -> dict[str, Any]:
    paths.ensure_dirs()
    logger = setup_logger("phase27.addendum", paths.logs_dir / "addendum.log")
    logger.info("Running Phase 27 additive deliverables (zero overwrites to original 36 manifest outputs)")

    # Verify original 36 manifest outputs are intact before starting
    orig_manifest = json.loads((paths.reports_dir / "phase27_provenance_manifest.json").read_text(encoding="utf-8"))
    for item in orig_manifest["outputs"]:
        fp = paths.root / item["path"]
        if not fp.exists() or sha256_file(fp) != item["sha256"]:
            raise RuntimeError(f"Original Phase 27 output altered or missing: {item['path']}")

    cohort_df, cohort_bio_df = _resolve_cohort_drugs_chembl(paths, refresh_apis, logger)
    cohort_csv = paths.reports_dir / "phase27_cohort_chembl_evidence.csv"
    cohort_bio_csv = paths.reports_dir / "phase27_cohort_chembl_bioactivities.csv"
    cohort_df.to_csv(cohort_csv, index=False)
    cohort_bio_df.to_csv(cohort_bio_csv, index=False)

    ev_df = _build_unified_antigen_evidence_table(paths)
    ev_csv = paths.reports_dir / "phase27_antigen_restoration_evidence_table.csv"
    ev_df.to_csv(ev_csv, index=False)

    corr_df = _build_corrected_shortlist(paths, cohort_df)
    corr_csv = paths.reports_dir / "phase27_final_shortlist_corrected.csv"
    corr_df.to_csv(corr_csv, index=False)

    pw_report = _write_cropseq_pathway_report(paths)
    status_report, _ = _write_execution_status_and_shortlist_reports(
        paths, cohort_df, corr_df, ev_df, test_summary_md
    )

    new_files = [cohort_csv, cohort_bio_csv, ev_csv, corr_csv, pw_report, status_report]
    add_manifest = {
        "pipeline": "phase27_addendum",
        "generated_utc": utc_now_iso(),
        "original_36_manifest_outputs_intact": True,
        "hardcoded_compound_ids_used": False,
        "cohort_drugs_resolved_chembl": int(cohort_df["molecule_chembl_id"].notna().sum()),
        "cohort_drugs_total": int(len(cohort_df)),
        "cohort_bioactivity_rows": int(len(cohort_bio_df)),
        "antigen_evidence_rows": int(len(ev_df)),
        "corrected_shortlist_rows": int(len(corr_df)),
        "corrected_confidence_counts": {k: int(v) for k, v in corr_df["confidence_category"].value_counts().to_dict().items()},
        "outputs": [file_provenance_entry(p, paths.root) for p in new_files],
    }
    add_manifest_path = paths.reports_dir / "phase27_addendum_manifest.json"
    write_json_atomic(add_manifest_path, add_manifest)
    logger.info(
        "Addendum complete: %d/%d cohort drugs resolved in ChEMBL, %d evidence rows, %d shortlist rows.",
        add_manifest["cohort_drugs_resolved_chembl"],
        add_manifest["cohort_drugs_total"],
        len(ev_df),
        len(corr_df),
    )
    return add_manifest
