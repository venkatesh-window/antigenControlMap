"""Stage D: Dynamic target-to-compound discovery via UniProt, ChEMBL, and PubChem (zero hardcoded drugs)."""

from __future__ import annotations

import math
import re
import time
from pathlib import Path
from typing import Any
from urllib.parse import quote

import numpy as np
import pandas as pd

from src.pipeline.phase27.common import (
    DEFAULT_PATHS,
    Phase27Paths,
    cached_json_get,
    file_provenance_entry,
    setup_logger,
    utc_now_iso,
    write_json_atomic,
)
from src.validation.phase27.validators import validate_stage_d_outputs

UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
CHEMBL_BASE = "https://www.ebi.ac.uk/chembl/api/data"
PUBCHEM_PROP_BY_IK = (
    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/{ik}/property/"
    "MolecularFormula,MolecularWeight,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount/JSON"
)


def _safe_slug(val: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.\-]+", "_", str(val).strip())


def _safe_float(val: Any) -> float:
    try:
        x = float(val)
        return x if math.isfinite(x) else float("nan")
    except (TypeError, ValueError):
        return float("nan")


def _resolve_uniprot_human(gene_symbol: str, cache_dir: Path, refresh: bool, logger: Any) -> dict[str, Any]:
    sym = gene_symbol.strip().upper()
    cache_path = cache_dir / "uniprot" / f"{_safe_slug(sym)}.json"
    data, from_cache = cached_json_get(
        UNIPROT_SEARCH_URL,
        cache_path,
        params={
            "query": f"gene_exact:{sym} AND organism_id:9606 AND reviewed:true",
            "format": "json",
            "size": "1",
        },
        refresh=refresh,
        timeout=25,
        logger=logger,
    )
    results = data.get("results", []) if isinstance(data, dict) else []
    if not results:
        return {
            "gene_symbol": sym,
            "uniprot_accession": None,
            "uniprot_protein_name": None,
            "uniprot_status": "NOT_FOUND_REVIEWED_HUMAN",
            "uniprot_from_cache": from_cache,
        }
    hit = results[0]
    pname = None
    pdesc = hit.get("proteinDescription", {})
    rec = pdesc.get("recommendedName", {})
    if isinstance(rec, dict) and isinstance(rec.get("fullName"), dict):
        pname = rec["fullName"].get("value")
    return {
        "gene_symbol": sym,
        "uniprot_accession": hit.get("primaryAccession"),
        "uniprot_protein_name": pname,
        "uniprot_status": "RESOLVED",
        "uniprot_from_cache": from_cache,
    }


def _resolve_chembl_target(uniprot_acc: str, cache_dir: Path, refresh: bool, logger: Any) -> dict[str, Any]:
    cache_path = cache_dir / "chembl_targets" / f"{_safe_slug(uniprot_acc)}.json"
    data, from_cache = cached_json_get(
        f"{CHEMBL_BASE}/target.json",
        cache_path,
        params={"target_components__accession": uniprot_acc, "limit": "20"},
        refresh=refresh,
        timeout=30,
        logger=logger,
    )
    targets = data.get("targets", []) if isinstance(data, dict) else []
    human = [t for t in targets if str(t.get("organism", "")).lower() == "homo sapiens"]
    if not human:
        return {
            "chembl_target_id": None,
            "chembl_target_type": None,
            "chembl_target_pref_name": None,
            "chembl_target_organism": None,
            "n_candidate_targets_found": len(targets),
            "target_status": "NO_HUMAN_CHEMBL_TARGET",
            "target_from_cache": from_cache,
        }
    # Prefer SINGLE PROTEIN first, then PROTEIN COMPLEX, then others deterministically
    rank_map = {"SINGLE PROTEIN": 0, "PROTEIN COMPLEX": 1, "PROTEIN COMPLEX GROUP": 2, "PROTEIN FAMILY": 3}
    chosen = sorted(
        human,
        key=lambda t: (rank_map.get(str(t.get("target_type", "")).upper(), 9), str(t.get("target_chembl_id", ""))),
    )[0]
    return {
        "chembl_target_id": chosen.get("target_chembl_id"),
        "chembl_target_type": chosen.get("target_type"),
        "chembl_target_pref_name": chosen.get("pref_name"),
        "chembl_target_organism": chosen.get("organism"),
        "n_candidate_targets_found": len(human),
        "target_status": "RESOLVED",
        "target_from_cache": from_cache,
    }


def _classify_assay_quality(target_type: str | None, organism: str | None, rel: str | None, pchembl: float, assay_type: str | None) -> str:
    is_human = str(organism or "").lower() == "homo sapiens"
    is_single = str(target_type or "").upper() == "SINGLE PROTEIN"
    is_exact = str(rel or "").strip() == "="
    has_pchembl = math.isfinite(pchembl)
    if is_human and is_single and is_exact and has_pchembl and str(assay_type or "").upper() in ("B", "F"):
        return "HIGH_CONFIDENCE_SINGLE_PROTEIN_EXACT"
    if is_human and (is_exact or has_pchembl):
        return "MODERATE_CONFIDENCE"
    return "LOW_CONFIDENCE_OR_NON_EXACT"


def _fetch_target_activities(
    target_chembl_id: str,
    target_type: str | None,
    cache_dir: Path,
    refresh: bool,
    logger: Any,
    limit: int = 80,
) -> tuple[list[dict[str, Any]], str]:
    # Prefer quantitative pChEMBL-bearing standard potency records first (IC50, Ki, Kd, EC50)
    cache_p = cache_dir / "chembl_activities" / f"{_safe_slug(target_chembl_id)}_pchembl.json"
    data, _ = cached_json_get(
        f"{CHEMBL_BASE}/activity.json",
        cache_p,
        params={
            "target_chembl_id": target_chembl_id,
            "standard_type__in": "IC50,Ki,Kd,EC50",
            "pchembl_value__isnull": "false",
            "order_by": "-pchembl_value",
            "limit": str(limit),
        },
        refresh=refresh,
        timeout=35,
        logger=logger,
        allow_404_empty=True,
    )
    acts = data.get("activities", []) if isinstance(data, dict) else []
    mode = "pchembl_filtered"
    if not acts:
        cache_fb = cache_dir / "chembl_activities" / f"{_safe_slug(target_chembl_id)}_all_potency.json"
        data_fb, _ = cached_json_get(
            f"{CHEMBL_BASE}/activity.json",
            cache_fb,
            params={
                "target_chembl_id": target_chembl_id,
                "standard_type__in": "IC50,Ki,Kd,EC50",
                "limit": str(limit),
            },
            refresh=refresh,
            timeout=35,
            logger=logger,
            allow_404_empty=True,
        )
        acts = data_fb.get("activities", []) if isinstance(data_fb, dict) else []
        mode = "fallback_unfiltered_potency"
    if not acts:
        return [], "NO_BIOACTIVITY_RECORDS"

    parsed = []
    for a in acts:
        pc = _safe_float(a.get("pchembl_value"))
        org = a.get("target_organism") or a.get("assay_organism")
        parsed.append(
            {
                "activity_id": a.get("activity_id"),
                "molecule_chembl_id": a.get("molecule_chembl_id"),
                "molecule_pref_name_from_activity": a.get("molecule_pref_name"),
                "target_chembl_id": target_chembl_id,
                "target_type": target_type,
                "standard_type": a.get("standard_type"),
                "standard_relation": a.get("standard_relation"),
                "standard_value": _safe_float(a.get("standard_value")),
                "standard_units": a.get("standard_units"),
                "pchembl_value": pc,
                "assay_chembl_id": a.get("assay_chembl_id"),
                "assay_type": a.get("assay_type"),
                "assay_organism": a.get("target_organism"),
                "assay_description": str(a.get("assay_description") or "")[:240],
                "data_validity_comment": a.get("data_validity_comment"),
                "potential_duplicate": a.get("potential_duplicate"),
                "document_year": a.get("document_year"),
                "assay_quality_tier": _classify_assay_quality(
                    target_type, org, a.get("standard_relation"), pc, a.get("assay_type")
                ),
                "cellular_efficacy_caveat": "BIOCHEMICAL_OR_ASSAY_RECORD_NOT_BALL_CELLULAR_EFFICACY",
            }
        )
    return parsed, mode


def _fetch_target_mechanisms(
    target_chembl_id: str,
    cache_dir: Path,
    refresh: bool,
    logger: Any,
) -> list[dict[str, Any]]:
    cache_p = cache_dir / "chembl_mechanisms" / f"{_safe_slug(target_chembl_id)}.json"
    data, _ = cached_json_get(
        f"{CHEMBL_BASE}/mechanism.json",
        cache_p,
        params={"target_chembl_id": target_chembl_id, "limit": "50"},
        refresh=refresh,
        timeout=30,
        logger=logger,
        allow_404_empty=True,
    )
    mechs = data.get("mechanisms", []) if isinstance(data, dict) else []
    out = []
    for m in mechs:
        out.append(
            {
                "molecule_chembl_id": m.get("molecule_chembl_id"),
                "target_chembl_id": target_chembl_id,
                "action_type": m.get("action_type"),
                "mechanism_of_action": m.get("mechanism_of_action"),
                "direct_interaction": m.get("direct_interaction"),
                "max_phase_for_ind": m.get("max_phase"),
                "disease_efficacy": m.get("disease_efficacy"),
            }
        )
    return out


def _fetch_molecule(
    mol_id: str,
    cache_dir: Path,
    refresh: bool,
    logger: Any,
) -> dict[str, Any]:
    cache_p = cache_dir / "chembl_molecules" / f"{_safe_slug(mol_id)}.json"
    data, _ = cached_json_get(
        f"{CHEMBL_BASE}/molecule/{quote(mol_id)}.json",
        cache_p,
        refresh=refresh,
        timeout=25,
        logger=logger,
        allow_404_empty=True,
    )
    if not isinstance(data, dict) or data.get("_empty"):
        return {"molecule_chembl_id": mol_id, "molecule_status": "NOT_FOUND"}
    struct = data.get("molecule_structures") or {}
    props = data.get("molecule_properties") or {}
    return {
        "molecule_chembl_id": mol_id,
        "pref_name": data.get("pref_name"),
        "max_phase": _safe_float(data.get("max_phase")),
        "molecule_type": data.get("molecule_type"),
        "first_approval": data.get("first_approval"),
        "canonical_smiles": struct.get("canonical_smiles"),
        "standard_inchi_key": struct.get("standard_inchi_key"),
        "mw_freebase": _safe_float(props.get("mw_freebase")),
        "alogp": _safe_float(props.get("alogp")),
        "hba": _safe_float(props.get("hba")),
        "hbd": _safe_float(props.get("hbd")),
        "psa": _safe_float(props.get("psa")),
        "ro5_violations": _safe_float(props.get("num_ro5_violations")),
        "molecule_status": "RESOLVED",
    }


def _enrich_pubchem_by_inchikey(
    inchi_key: str | None,
    cache_dir: Path,
    refresh: bool,
    logger: Any,
) -> dict[str, Any]:
    if not inchi_key or not str(inchi_key).strip():
        return {}
    ik = str(inchi_key).strip()
    cache_p = cache_dir / "pubchem" / f"{_safe_slug(ik)}.json"
    try:
        data, _ = cached_json_get(
            PUBCHEM_PROP_BY_IK.format(ik=quote(ik)),
            cache_p,
            refresh=refresh,
            timeout=20,
            max_retries=2,
            logger=logger,
            allow_404_empty=True,
        )
        props = (data.get("PropertyTable") or {}).get("Properties") or []
        if props:
            p = props[0]
            return {
                "pubchem_cid": p.get("CID"),
                "pubchem_formula": p.get("MolecularFormula"),
                "pubchem_mw": _safe_float(p.get("MolecularWeight")),
                "pubchem_xlogp": _safe_float(p.get("XLogP")),
            }
    except Exception as exc:
        logger.warning("PubChem lookup failed for %s: %s", ik, exc)
    return {}


def run_stage_d(
    paths: Phase27Paths = DEFAULT_PATHS,
    *,
    refresh: bool = False,
    max_molecules_per_target: int = 8,
    max_total_molecule_lookups: int = 100,
    pause_seconds: float = 0.08,
) -> dict[str, Any]:
    """Execute Stage D dynamically starting ONLY from Stage C derived target gene symbols."""
    paths.ensure_dirs()
    logger = setup_logger("phase27.stage_d", paths.logs_dir / "stage_d.log")
    logger.info("Starting Stage D: Dynamic UniProt -> ChEMBL -> PubChem discovery")

    derived_csv = paths.reports_dir / "stage_c_derived_target_genes.csv"
    if not derived_csv.exists():
        raise FileNotFoundError(f"Stage C derived targets table missing: {derived_csv}")
    derived_df = pd.read_csv(derived_csv)
    target_symbols = [str(s).strip().upper() for s in derived_df["gene_symbol"].tolist() if str(s).strip()]

    target_rows: list[dict[str, Any]] = []
    activity_rows: list[dict[str, Any]] = []
    mech_rows: list[dict[str, Any]] = []
    selected_mol_ids_ordered: list[str] = []
    seen_mol_ids: set[str] = set()

    for idx, sym in enumerate(target_symbols, start=1):
        der_info = derived_df.iloc[idx - 1]
        logger.info("[%d/%d] Resolving target %s", idx, len(target_symbols), sym)
        try:
            uni = _resolve_uniprot_human(sym, paths.raw_chembl_dir, refresh, logger)
        except Exception as exc:
            uni = {
                "gene_symbol": sym,
                "uniprot_accession": None,
                "uniprot_protein_name": None,
                "uniprot_status": f"ERROR:{type(exc).__name__}",
            }
            logger.warning("UniProt failed for %s: %s", sym, exc)

        ct = {
            "chembl_target_id": None,
            "chembl_target_type": None,
            "chembl_target_pref_name": None,
            "chembl_target_organism": None,
            "target_status": "SKIPPED_NO_UNIPROT",
        }
        act_mode = "NOT_QUERIED"
        n_acts = 0
        n_mechs = 0
        n_high_conf = 0
        if uni.get("uniprot_accession"):
            try:
                ct = _resolve_chembl_target(uni["uniprot_accession"], paths.raw_chembl_dir, refresh, logger)
            except Exception as exc:
                ct["target_status"] = f"ERROR:{type(exc).__name__}"
                logger.warning("ChEMBL target resolution failed for %s: %s", sym, exc)

        tid = ct.get("chembl_target_id")
        if tid:
            try:
                acts, act_mode = _fetch_target_activities(
                    tid, ct.get("chembl_target_type"), paths.raw_chembl_dir, refresh, logger
                )
                for a in acts:
                    a["target_gene_symbol"] = sym
                    activity_rows.append(a)
                n_acts = len(acts)
                n_high_conf = sum(1 for a in acts if a["assay_quality_tier"] == "HIGH_CONFIDENCE_SINGLE_PROTEIN_EXACT")
            except Exception as exc:
                act_mode = f"ERROR:{type(exc).__name__}"
                logger.warning("ChEMBL activities failed for %s (%s): %s", sym, tid, exc)

            try:
                mechs = _fetch_target_mechanisms(tid, paths.raw_chembl_dir, refresh, logger)
                for m in mechs:
                    m["target_gene_symbol"] = sym
                    mech_rows.append(m)
                n_mechs = len(mechs)
            except Exception as exc:
                logger.warning("ChEMBL mechanisms failed for %s (%s): %s", sym, tid, exc)

            # Pick top dynamic molecules for descriptor lookup (mechanism hits first, then highest pChEMBL)
            m_hits = [m["molecule_chembl_id"] for m in mech_rows if m["target_chembl_id"] == tid and m.get("molecule_chembl_id")]
            a_sub = [a for a in activity_rows if a["target_chembl_id"] == tid and a.get("molecule_chembl_id")]
            a_sub_sorted = sorted(
                a_sub,
                key=lambda x: (
                    0 if x["assay_quality_tier"] == "HIGH_CONFIDENCE_SINGLE_PROTEIN_EXACT" else 1,
                    -(x["pchembl_value"] if math.isfinite(x["pchembl_value"]) else -1.0),
                ),
            )
            a_hits = [a["molecule_chembl_id"] for a in a_sub_sorted]
            picked = 0
            for cid in m_hits + a_hits:
                if picked >= max_molecules_per_target:
                    break
                if cid not in seen_mol_ids:
                    seen_mol_ids.add(cid)
                    selected_mol_ids_ordered.append(cid)
                    picked += 1
        if pause_seconds > 0:
            time.sleep(pause_seconds)

        target_rows.append(
            {
                "gene_symbol": sym,
                "derivation_priority_score": float(der_info["derivation_priority_score"]),
                "derivation_reasons": der_info["derivation_reasons"],
                "uniprot_accession": uni.get("uniprot_accession"),
                "uniprot_protein_name": uni.get("uniprot_protein_name"),
                "uniprot_status": uni.get("uniprot_status"),
                "chembl_target_id": tid,
                "chembl_target_type": ct.get("chembl_target_type"),
                "chembl_target_pref_name": ct.get("chembl_target_pref_name"),
                "chembl_target_organism": ct.get("chembl_target_organism"),
                "target_status": ct.get("target_status"),
                "activity_query_mode": act_mode,
                "n_bioactivity_records": n_acts,
                "n_high_confidence_exact_records": n_high_conf,
                "n_mechanism_records": n_mechs,
            }
        )

    # Fetch molecule structures + descriptors dynamically for discovered compounds
    mol_ids_to_fetch = selected_mol_ids_ordered[:max_total_molecule_lookups]
    logger.info("Fetching ChEMBL/PubChem descriptors for %d dynamically discovered compounds", len(mol_ids_to_fetch))
    mol_rows: list[dict[str, Any]] = []
    for mid in mol_ids_to_fetch:
        try:
            mrow = _fetch_molecule(mid, paths.raw_chembl_dir, refresh, logger)
        except Exception as exc:
            mrow = {"molecule_chembl_id": mid, "molecule_status": f"ERROR:{type(exc).__name__}"}
        if mrow.get("molecule_status") == "RESOLVED" and mrow.get("standard_inchi_key"):
            pc = _enrich_pubchem_by_inchikey(mrow["standard_inchi_key"], paths.raw_pubchem_dir, refresh, logger)
            mrow.update(pc)
        mol_rows.append(mrow)
        if pause_seconds > 0:
            time.sleep(pause_seconds * 0.5)

    target_df = pd.DataFrame(target_rows)
    act_df = pd.DataFrame(activity_rows)
    mech_df = pd.DataFrame(mech_rows)
    mol_df = pd.DataFrame(mol_rows)

    # Join compound properties onto activities and mechanisms cleanly
    if not act_df.empty and not mol_df.empty:
        act_df = act_df.merge(
            mol_df[[c for c in ("molecule_chembl_id", "pref_name", "max_phase", "molecule_type", "mw_freebase", "alogp", "ro5_violations", "canonical_smiles", "standard_inchi_key", "pubchem_cid") if c in mol_df.columns]],
            on="molecule_chembl_id",
            how="left",
        )
    if not mech_df.empty and not mol_df.empty:
        mech_df = mech_df.merge(
            mol_df[[c for c in ("molecule_chembl_id", "pref_name", "max_phase", "molecule_type", "canonical_smiles", "pubchem_cid") if c in mol_df.columns]],
            on="molecule_chembl_id",
            how="left",
        )

    tgt_csv = paths.reports_dir / "stage_d_chembl_targets.csv"
    act_csv = paths.reports_dir / "stage_d_chembl_bioactivities.csv"
    mech_csv = paths.reports_dir / "stage_d_chembl_mechanisms.csv"
    mol_csv = paths.reports_dir / "stage_d_discovered_compounds.csv"

    target_df.to_csv(tgt_csv, index=False)
    act_df.to_csv(act_csv, index=False)
    mech_df.to_csv(mech_csv, index=False)
    mol_df.to_csv(mol_csv, index=False)

    validation = validate_stage_d_outputs(target_df, act_df)
    if not validation["valid"]:
        raise ValueError(f"Stage D validation failed: {validation['errors']}")

    summary = {
        "stage": "stage_d",
        "completed_utc": utc_now_iso(),
        "hardcoded_compound_ids_used": False,
        "validation": validation,
        "n_mechanisms": int(len(mech_df)),
        "n_unique_compounds_discovered": int(len(mol_df)),
        "n_high_confidence_bioactivities": int((act_df["assay_quality_tier"] == "HIGH_CONFIDENCE_SINGLE_PROTEIN_EXACT").sum()) if not act_df.empty else 0,
        "targets_without_chembl_target": target_df.loc[target_df["chembl_target_id"].isna(), "gene_symbol"].tolist(),
        "outputs": [file_provenance_entry(p, paths.root) for p in (tgt_csv, act_csv, mech_csv, mol_csv)],
    }
    write_json_atomic(paths.reports_dir / "stage_d_summary.json", summary)
    logger.info(
        "Stage D complete: %d/%d targets mapped in ChEMBL, %d bioactivities, %d mechanisms, %d compounds fetched.",
        validation["n_targets_with_chembl_id"],
        validation["n_targets_queried"],
        len(act_df),
        len(mech_df),
        len(mol_df),
    )
    return summary
