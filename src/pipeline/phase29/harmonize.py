"""Explicit gene, antigen, cell-line, and compound identifier harmonization for Phase 29."""

from __future__ import annotations

from typing import Any

import pandas as pd

from src.pipeline.phase29.inventory import CORE_5_ANTIGENS, EXTENDED_5_ANTIGENS, PRIORITY_REGULATORS

# Explicit, auditable alias maps (no silent fuzzy matching anywhere)
GENE_ALIASES: dict[str, str] = {
    "KIAA0922": "TMEM131L",
    "CD20": "MS4A1",
    "CD20/MS4A1": "MS4A1",
    "CD20|MS4A1|AHS0008|PABO": "MS4A1",
    "CD19|CD19|AHS0161|PABO": "CD19",
    "CD38|CD38|AHS0022|PABO": "CD38",
}

CELL_LINE_MAP: dict[str, dict[str, Any]] = {
    "NALM6": {"canonical_cell_line": "NALM6", "is_b_all": True, "is_healthy_control": False, "context_note": "BCP-ALL cell line"},
    "NALM-6": {"canonical_cell_line": "NALM6", "is_b_all": True, "is_healthy_control": False, "context_note": "BCP-ALL cell line"},
    "NALM6_NONK": {"canonical_cell_line": "NALM6", "is_b_all": True, "is_healthy_control": False, "context_note": "BCP-ALL monoculture single pooled lane (n=1)"},
    "KOPN8": {"canonical_cell_line": "KOPN-8", "is_b_all": True, "is_healthy_control": False, "context_note": "KMT2A-r B-ALL cell line"},
    "KOPN-8": {"canonical_cell_line": "KOPN-8", "is_b_all": True, "is_healthy_control": False, "context_note": "KMT2A-r B-ALL cell line"},
    "REH": {"canonical_cell_line": "REH", "is_b_all": True, "is_healthy_control": False, "context_note": "ETV6-RUNX1 B-ALL cell line"},
    "REH-WT": {"canonical_cell_line": "REH", "is_b_all": True, "is_healthy_control": False, "context_note": "Wild-type parental REH B-ALL"},
    "REH-GCR": {"canonical_cell_line": "REH-GCR", "is_b_all": True, "is_healthy_control": False, "context_note": "Glucocorticoid-resistant subline; kept strictly distinct from REH"},
    "SEM": {"canonical_cell_line": "SEM", "is_b_all": True, "is_healthy_control": False, "context_note": "KMT2A-r B-ALL cell line"},
    "RS411": {"canonical_cell_line": "RS4;11", "is_b_all": True, "is_healthy_control": False, "context_note": "KMT2A-r B-ALL cell line"},
    "SUP": {"canonical_cell_line": "SUP-B15", "is_b_all": True, "is_healthy_control": False, "context_note": "BCR-ABL1 B-ALL cell line (PXD016800 label SUP)"},
    "TOM": {"canonical_cell_line": "TOM-1", "is_b_all": True, "is_healthy_control": False, "context_note": "BCR-ABL1 B-ALL cell line (PXD016800 label TOM)"},
    "BEL1": {"canonical_cell_line": "BEL-1", "is_b_all": True, "is_healthy_control": False, "context_note": "KMT2A-r B-ALL cell line (PXD016800 label BEL1)"},
    "BV": {"canonical_cell_line": "BV-173", "is_b_all": True, "is_healthy_control": False, "context_note": "B-ALL/CML lymphoid blast line (PXD016800 label BV)"},
    "JURKAT": {"canonical_cell_line": "Jurkat", "is_b_all": False, "is_healthy_control": False, "context_note": "T-ALL comparator ONLY; excluded from B-ALL support counts"},
    "BCELL": {"canonical_cell_line": "Normal_B_cell", "is_b_all": False, "is_healthy_control": True, "context_note": "Healthy normal B-cell reference; NOT malignant B-ALL"},
    "BM17492": {"canonical_cell_line": "BM17492", "is_b_all": False, "is_healthy_control": True, "context_note": "Healthy bone-marrow bridge; excluded from malignant relapse deltas"},
}

COMPOUND_SYNONYMS: dict[str, str] = {
    "PANOBINOSTAT": "PANOBINOSTAT",
    "LBH589": "PANOBINOSTAT",
    "DEXAMETHASONE": "DEXAMETHASONE",
    "DECITABINE": "DECITABINE",
    "5-AZACYTIDINE": "AZACITIDINE",
    "AZACITIDINE": "AZACITIDINE",
    "VORINOSTAT": "VORINOSTAT",
    "MALT1-MI2": "MALT1-MI2",
}

UNRESOLVED_COMPOUNDS: dict[str, str] = {
    "MALT1-MI2": "NO_EXACT_MATCH_REJECTED_FUZZY:CHEMBL4568735(NVS-MALT1)",
}


def harmonize_gene_symbol(raw_symbol: str) -> tuple[str, bool]:
    """Return (canonical_hgnc_symbol, alias_applied) without fuzzy matching."""
    cleaned = str(raw_symbol or "").strip().upper()
    if cleaned in GENE_ALIASES:
        return GENE_ALIASES[cleaned], True
    return cleaned, False


def harmonize_cell_line(raw_label: str) -> dict[str, Any]:
    """Canonicalize cell-line names while keeping REH-GCR, Jurkat, and healthy controls separate."""
    key = str(raw_label or "").strip().upper()
    if key in CELL_LINE_MAP:
        return dict(CELL_LINE_MAP[key])
    # Patient/panel labels default to B-ALL unknown subline unless explicitly tagged healthy/non-B-ALL
    is_healthy = key.startswith("BM") or "HEALTHY" in key
    is_non_ball = "JURKAT" in key or "T-ALL" in key
    return {
        "canonical_cell_line": str(raw_label or "").strip(),
        "is_b_all": (not is_healthy and not is_non_ball and bool(key)),
        "is_healthy_control": is_healthy,
        "context_note": "Patient or panel label preserved verbatim",
    }


def harmonize_compound_name(raw_name: str) -> str:
    """Normalize compound synonym spelling while keeping Malt1-Mi2 strictly unresolved."""
    key = str(raw_name or "").strip().upper()
    return COMPOUND_SYNONYMS.get(key, key)


def build_identifier_harmonization_table(
    *,
    gene_map_df: pd.DataFrame,
    chembl_targets_df: pd.DataFrame,
    visibility_df: pd.DataFrame,
    cohort_chembl_df: pd.DataFrame,
) -> list[dict[str, Any]]:
    """Build the auditable cross-source identifier harmonization table."""
    rows: list[dict[str, Any]] = []

    gmap = gene_map_df.dropna(subset=["hgnc_symbol"]).copy()
    gmap["hgnc_upper"] = gmap["hgnc_symbol"].astype(str).str.strip().str.upper()
    gmap_idx = gmap.drop_duplicates("hgnc_upper").set_index("hgnc_upper")

    ct = chembl_targets_df.copy()
    ct["gene_upper"] = ct["gene_symbol"].astype(str).str.strip().str.upper()
    ct_idx = ct.drop_duplicates("gene_upper").set_index("gene_upper")

    vis = visibility_df.copy()
    vis["gene_upper"] = vis["gene"].astype(str).str.strip().str.upper()
    vis_idx = vis.drop_duplicates("gene_upper").set_index("gene_upper")

    panel_genes = sorted(
        set(CORE_5_ANTIGENS)
        | set(EXTENDED_5_ANTIGENS)
        | set(PRIORITY_REGULATORS)
        | set(ct["gene_upper"].tolist())
    )
    alias_rev: dict[str, list[str]] = {}
    for raw_a, canon in GENE_ALIASES.items():
        alias_rev.setdefault(canon, []).append(raw_a)

    for g in panel_genes:
        if g in CORE_5_ANTIGENS:
            panel_role = "CORE_5_ANTIGEN"
        elif g in EXTENDED_5_ANTIGENS:
            panel_role = "EXTENDED_5_ANTIGEN"
        elif g in PRIORITY_REGULATORS:
            panel_role = "PRIORITY_REGULATOR"
        else:
            panel_role = "STAGE_C_DERIVED_TARGET"

        entrez = str(int(gmap_idx.loc[g, "entrez_id"])) if (g in gmap_idx.index and pd.notna(gmap_idx.loc[g, "entrez_id"])) else ""
        ensembl = str(gmap_idx.loc[g, "ensembl_id"]) if (g in gmap_idx.index and pd.notna(gmap_idx.loc[g, "ensembl_id"])) else ""
        uniprot = str(ct_idx.loc[g, "uniprot_accession"]) if (g in ct_idx.index and pd.notna(ct_idx.loc[g, "uniprot_accession"])) else ""
        chembl_t = str(ct_idx.loc[g, "chembl_target_id"]) if (g in ct_idx.index and pd.notna(ct_idx.loc[g, "chembl_target_id"])) else ""
        t_status = str(ct_idx.loc[g, "target_status"]) if g in ct_idx.index else "NOT_IN_STAGE_D_QUERY"
        tok_id = str(int(vis_idx.loc[g, "tokenizer_token_id"])) if (g in vis_idx.index and pd.notna(vis_idx.loc[g, "tokenizer_token_id"])) else ""
        in_top1k = str(bool(vis_idx.loc[g, "visible_top1000_tok_source"])) if g in vis_idx.index else "NOT_AUDITED"

        rows.append(
            {
                "entity_type": "GENE_OR_ANTIGEN",
                "raw_identifiers": ";".join(sorted(alias_rev.get(g, [g]))),
                "canonical_id": g,
                "panel_role": panel_role,
                "entrez_id": entrez,
                "ensembl_id": ensembl,
                "uniprot_accession": uniprot,
                "chembl_id": chembl_t,
                "resolution_status": t_status,
                "tokenizer_token_id": tok_id,
                "visible_top1000_tok_source": in_top1k,
                "harmonization_rule": "exact_hgnc_or_explicit_alias_table",
                "notes": "Alias applied from CROP-seq/AbSeq label" if g in alias_rev else "Canonical HGNC symbol",
            }
        )

    for raw_c, meta in sorted(CELL_LINE_MAP.items()):
        rows.append(
            {
                "entity_type": "CELL_LINE_CONTEXT",
                "raw_identifiers": raw_c,
                "canonical_id": meta["canonical_cell_line"],
                "panel_role": "HEALTHY_CONTROL" if meta["is_healthy_control"] else ("B_ALL_MODEL" if meta["is_b_all"] else "NON_B_ALL_COMPARATOR"),
                "entrez_id": "",
                "ensembl_id": "",
                "uniprot_accession": "",
                "chembl_id": "",
                "resolution_status": "VERIFIED_LINEAGE_MAP",
                "tokenizer_token_id": "",
                "visible_top1000_tok_source": "",
                "harmonization_rule": "explicit_cell_line_map_no_subline_merge",
                "notes": meta["context_note"],
            }
        )

    for r in cohort_chembl_df.itertuples():
        raw_name = str(r.cohort_candidate_name)
        norm_name = harmonize_compound_name(raw_name)
        cid = str(r.molecule_chembl_id) if pd.notna(r.molecule_chembl_id) and str(r.molecule_chembl_id).strip() else ""
        res_status = "UNRESOLVED_CHEMBL_ID" if not cid else "EXACT_CHEMBL_MATCH"
        rows.append(
            {
                "entity_type": "COHORT_COMPOUND",
                "raw_identifiers": raw_name,
                "canonical_id": cid if cid else f"UNRESOLVED::{norm_name}",
                "panel_role": "COHORT_DRUG",
                "entrez_id": "",
                "ensembl_id": "",
                "uniprot_accession": "",
                "chembl_id": cid,
                "resolution_status": res_status,
                "tokenizer_token_id": "",
                "visible_top1000_tok_source": "",
                "harmonization_rule": "exact_synonym_match_fuzzy_rejected",
                "notes": str(r.chembl_match_type),
            }
        )
    return rows
