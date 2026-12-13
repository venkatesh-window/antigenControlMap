"""Drug-target mapping via ChEMBL UniProt verification and mechanistic directionality audit."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd
import requests

from config.settings import AppSettings, get_settings

CHEMBL_TARGET_BY_UNIPROT = "https://www.ebi.ac.uk/chembl/api/data/target.json?target_components__accession={uniprot_id}"


def fetch_chembl_target_ids(
    hpa_annotations_df: pd.DataFrame,
    *,
    cache_path: Path | None = None,
    refresh: bool = False,
    timeout: int = 12,
) -> dict[str, dict[str, Any]]:
    """Resolve ChEMBL target IDs for UniProt accessions via ChEMBL REST API with local caching."""
    cache: dict[str, dict[str, Any]] = {}
    if cache_path and cache_path.exists() and not refresh:
        try:
            cache = json.loads(cache_path.read_text(encoding="utf-8"))
        except Exception:
            cache = {}

    if hpa_annotations_df.empty or "uniprot_id" not in hpa_annotations_df.columns:
        return cache

    updated = False
    for _, row in hpa_annotations_df.iterrows():
        gene = str(row["gene_symbol"]).upper()
        uniprot = str(row["uniprot_id"]).strip()
        if not uniprot or uniprot.lower() == "nan":
            continue
        if gene in cache and not refresh:
            continue
        try:
            resp = requests.get(
                CHEMBL_TARGET_BY_UNIPROT.format(uniprot_id=uniprot),
                headers={"Accept": "application/json"},
                timeout=timeout,
            )
            if resp.status_code == 200:
                targets = resp.json().get("targets", [])
                human_single = [t for t in targets if t.get("organism") == "Homo sapiens" and t.get("target_type") == "SINGLE PROTEIN"]
                pick = human_single[0] if human_single else (targets[0] if targets else {})
                cache[gene] = {
                    "uniprot_id": uniprot,
                    "chembl_target_id": pick.get("target_chembl_id", "NOT_FOUND"),
                    "pref_name": pick.get("pref_name", ""),
                    "status": "resolved" if targets else "no_chembl_single_protein_target",
                }
            else:
                cache[gene] = {"uniprot_id": uniprot, "chembl_target_id": "", "status": f"http_{resp.status_code}"}
        except Exception as exc:
            cache[gene] = {"uniprot_id": uniprot, "chembl_target_id": "", "status": f"error:{type(exc).__name__}"}
        updated = True

    if cache_path and updated:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(json.dumps(cache, indent=2), encoding="utf-8")
    return cache


def assess_drug_target_evidence(
    registry_df: pd.DataFrame,
    pillar2_df: pd.DataFrame,
    *,
    settings: AppSettings | None = None,
    refresh_apis: bool = False,
) -> dict[str, Any]:
    """Evaluate mechanism alignment, UniProt/ChEMBL verification, and KO-vs-drug equivalence cautions."""
    cfg = settings or get_settings()
    p4_dir = cfg.reports_dir / "phase4"
    p4_dir.mkdir(parents=True, exist_ok=True)
    cache_dir = cfg.raw_data_dir / "reference" / "drug_apis"

    hpa_ann_p = cfg.processed_data_dir / "protein" / "HPA_ANTIGEN_PANEL" / "hpa_target_gene_annotations.csv"
    hpa_ann = pd.read_csv(hpa_ann_p) if hpa_ann_p.exists() else pd.DataFrame()
    chembl_map = fetch_chembl_target_ids(hpa_ann, cache_path=cache_dir / "chembl_targets_cache.json", refresh=refresh_apis)

    p2_map = pillar2_df.set_index("gene_symbol").to_dict(orient="index") if not pillar2_df.empty else {}

    rows: list[dict[str, Any]] = []
    for _, r in registry_df.iterrows():
        tgt = str(r["target_gene"]).upper()
        cname = str(r["compound_name"])
        itype = str(r.get("interaction_types", "")).lower()
        dir_str = str(r.get("directionality", "")).upper()
        p2 = p2_map.get(tgt, {})
        reg_dir = str(p2.get("direction_of_effect", "context_target"))
        c_info = chembl_map.get(tgt, {})

        # Classify mechanistic plausibility vs CD19 biology & guard against false equivalence
        if tgt in {"CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"}:
            role_cat = "direct_surface_biologic_or_antigen_binder"
            plausibility = "NOT_UPREGULATION_HYPOTHESIS (binds/targets the surface antigen directly; does not restore CD19 expression for CART19)"
            mech_align = "NOT_RESTORATION_MODALITY"
        elif any(tox in cname.upper() for tox in ("TCDD", "DIOXIN", "BENZO", "ARSENIC")):
            role_cat = "toxicant_or_disqualified"
            plausibility = "DISQUALIFIED_TOXICANT (known carcinogen/environmental toxicant; unsafe and unvalidated)"
            mech_align = "DISQUALIFIED"
        elif tgt == "ZNF143":
            role_cat = "intracellular_regulator_modulator"
            plausibility = (
                "DISCORDANT_DIRECTION_CAUTION (GSE191007 ZNF143 KO reduces CD19 RNA; inhibiting ZNF143/CHK1 is expected to oppose CD19 unless pathway-specific activation is shown)"
            )
            mech_align = "DISCORDANT_IF_INHIBITORY"
        elif tgt == "EZH2" or "hdac" in itype or "inhibitor" in itype and tgt in {"EZH2", "BTK", "SYK", "RHOA"}:
            role_cat = "epigenetic_or_bcell_signaling_agent"
            plausibility = (
                "Mechanistic hypothesis supported by target pathway annotation & ChEMBL/DGIdb binding; experimental B-ALL surface CD19 restoration remains UNTESTED here"
            )
            mech_align = "PLAUSIBLE_MECHANISTIC_HYPOTHESIS"
        elif "proteasome" in itype or "hdac" in itype:
            role_cat = "epigenetic_or_bcell_signaling_agent"
            plausibility = "Pathway-level chromatin/proteostasis modulator from Tahoe-100M; B-ALL CD19 antigen restoration requires experimental validation"
            mech_align = "EXPLORATORY_PATHWAY_HYPOTHESIS"
        else:
            role_cat = "pathway_or_context_compound"
            plausibility = "Target interaction documented in public DB; knockout phenotype != small-molecule pharmacology; requires wet-lab testing"
            mech_align = "HYPOTHESIS_ONLY_UNVALIDATED"

        rows.append(
            {
                "compound_name": cname,
                "target_gene": tgt,
                "uniprot_id": c_info.get("uniprot_id", ""),
                "chembl_target_id": c_info.get("chembl_target_id", ""),
                "compound_role_category": role_cat,
                "regulator_direction_in_phase3": reg_dir,
                "interaction_directionality": dir_str,
                "mechanism_alignment": mech_align,
                "ko_vs_pharmacology_caveat": "KO != small-molecule inhibition/activation; target binding does NOT prove CD19 surface restoration.",
                "mechanistic_plausibility_note": plausibility,
            }
        )

    out_df = pd.DataFrame(rows)
    csv_path = p4_dir / "drug_target_evidence.csv"
    out_df.to_csv(csv_path, index=False)
    return {"target_evidence_df": out_df, "chembl_map": chembl_map, "csv_path": str(csv_path)}
