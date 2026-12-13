"""Public drug candidate registry querying DGIdb GraphQL, Tahoe-100M metadata, and PubChem PUG-REST."""

from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any
from urllib.parse import quote

import pandas as pd
import requests

from config.settings import AppSettings, get_settings

DGIDB_GRAPHQL_URL = "https://dgidb.org/api/graphql"
PUBCHEM_PROPERTY_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}/property/CanonicalSMILES,ConnectivitySMILES,MolecularFormula,MolecularWeight/JSON"

DGIDB_QUERY = """
query($names: [String!]!) {
  genes(names: $names) {
    nodes {
      name
      interactions {
        interactionScore
        interactionTypes {
          type
          directionality
        }
        drug {
          name
          conceptId
          approved
          immunotherapy
          antiNeoplastic
        }
        sources {
          sourceDbName
        }
      }
    }
  }
}
"""

TARGET_QUERY_GENES = [
    "ZNF143", "NUDT21", "PAX5", "SRSF3", "SPPL3",
    "EBF1", "IKZF1", "TCF3", "CUL1", "CD81", "RHOA", "EZH2", "BTK", "SYK",
    "CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276",
]


def query_dgidb_interactions(
    genes: list[str] | None = None,
    *,
    cache_path: Path | None = None,
    refresh: bool = False,
    timeout: int = 30,
) -> dict[str, Any]:
    """Query DGIdb GraphQL for documented gene-drug interactions with local JSON caching."""
    gene_list = genes or TARGET_QUERY_GENES
    if cache_path and cache_path.exists() and not refresh:
        try:
            cached = json.loads(cache_path.read_text(encoding="utf-8"))
            if isinstance(cached, dict) and "nodes" in cached:
                cached["cache_hit"] = True
                return cached
        except Exception:
            pass

    payload = {"query": DGIDB_QUERY, "variables": {"names": gene_list}}
    try:
        resp = requests.post(
            DGIDB_GRAPHQL_URL,
            json=payload,
            headers={"Content-Type": "application/json", "User-Agent": "CellGemmaAntigenControlMap/0.4"},
            timeout=timeout,
        )
        resp.raise_for_status()
        data = resp.json()
        nodes = data.get("data", {}).get("genes", {}).get("nodes", [])
        result = {
            "source": "DGIdb GraphQL API v5",
            "url": DGIDB_GRAPHQL_URL,
            "queried_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "queried_genes": gene_list,
            "http_status": resp.status_code,
            "cache_hit": False,
            "nodes": nodes,
        }
        if cache_path:
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            cache_path.write_text(json.dumps(result, indent=2), encoding="utf-8")
        return result
    except Exception as exc:
        return {
            "source": "DGIdb GraphQL API v5",
            "url": DGIDB_GRAPHQL_URL,
            "queried_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "queried_genes": gene_list,
            "http_status": None,
            "cache_hit": False,
            "error": str(exc),
            "nodes": [],
        }


def lookup_pubchem_properties(
    compound_names: list[str],
    *,
    cache_path: Path | None = None,
    refresh: bool = False,
    timeout: int = 12,
) -> dict[str, dict[str, Any]]:
    """Resolve CID, SMILES, formula, and molecular weight from PubChem PUG-REST (free public API)."""
    cache: dict[str, dict[str, Any]] = {}
    if cache_path and cache_path.exists():
        try:
            cache = json.loads(cache_path.read_text(encoding="utf-8"))
        except Exception:
            cache = {}

    updated = False
    for name in compound_names:
        key = str(name).strip().upper()
        if not key or (key in cache and not refresh):
            continue
        url = PUBCHEM_PROPERTY_URL.format(name=quote(str(name).strip()))
        try:
            resp = requests.get(url, timeout=timeout)
            if resp.status_code == 200:
                props = resp.json().get("PropertyTable", {}).get("Properties", [{}])[0]
                smiles = props.get("CanonicalSMILES") or props.get("ConnectivitySMILES") or props.get("SMILES") or ""
                cache[key] = {
                    "pubchem_cid": props.get("CID"),
                    "canonical_smiles": smiles,
                    "molecular_formula": props.get("MolecularFormula"),
                    "molecular_weight": props.get("MolecularWeight"),
                    "pubchem_status": "resolved",
                }
            else:
                cache[key] = {"pubchem_cid": None, "pubchem_status": f"http_{resp.status_code}"}
        except Exception as exc:
            cache[key] = {"pubchem_cid": None, "pubchem_status": f"error:{type(exc).__name__}"}
        updated = True

    if cache_path and updated:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(json.dumps(cache, indent=2), encoding="utf-8")
    return cache


def load_tahoe_metadata_relevant_compounds(
    settings: AppSettings,
    target_genes: list[str],
) -> pd.DataFrame:
    """Extract compounds from locally cached Tahoe-100M drug_metadata.parquet matching panel targets or epigenetic MoAs."""
    tahoe_p = settings.raw_data_dir / "tahoe_100m" / "drug_metadata.parquet"
    if not tahoe_p.exists():
        return pd.DataFrame()
    df = pd.read_parquet(tahoe_p)
    target_set = {g.upper() for g in target_genes}

    import re as _re

    def _matches(row: pd.Series) -> bool:
        raw_t = row.get("targets")
        if pd.notna(raw_t) and str(raw_t).strip():
            tokens = {tok.strip().upper() for tok in _re.split(r"[,;\s/|]+", str(raw_t)) if tok.strip()}
            if tokens & target_set:
                return True
        moa = f"{row.get('moa-broad', '')} {row.get('moa-fine', '')}".lower()
        return any(k in moa for k in ("hdac", "histone", "methyltransferase", "proteasome", "btk", "syk", "ezh2", "bromodomain"))

    sub = df[df.apply(_matches, axis=1)].copy()
    sub["source_catalog"] = "TAHOE_100M_DRUG_METADATA"
    return sub.reset_index(drop=True)


def build_drug_candidate_registry(
    *,
    settings: AppSettings | None = None,
    target_genes: list[str] | None = None,
    refresh_apis: bool = False,
    max_per_gene: int = 8,
    enrich_pubchem_limit: int = 35,
) -> dict[str, Any]:
    """Assemble candidate compounds from DGIdb + cached Tahoe-100M + PubChem into a curated registry table."""
    cfg = settings or get_settings()
    api_cache_dir = cfg.raw_data_dir / "reference" / "drug_apis"
    p4_dir = cfg.reports_dir / "phase4"
    p4_dir.mkdir(parents=True, exist_ok=True)

    genes = target_genes or TARGET_QUERY_GENES
    dgidb_res = query_dgidb_interactions(
        genes,
        cache_path=api_cache_dir / "dgidb_interactions_cache.json",
        refresh=refresh_apis,
    )

    records: list[dict[str, Any]] = []
    gene_counts: dict[str, int] = {g: 0 for g in genes}
    seen_pairs: set[tuple[str, str]] = set()

    for node in dgidb_res.get("nodes", []):
        gname = str(node.get("name", "")).upper()
        inter_list = sorted(
            node.get("interactions", []) or [],
            key=lambda x: float(x.get("interactionScore") or 0.0),
            reverse=True,
        )
        gene_counts[gname] = len(inter_list)
        for inter in inter_list[:max_per_gene]:
            drug = inter.get("drug") or {}
            dname = str(drug.get("name", "")).strip()
            if not dname or (dname.upper(), gname) in seen_pairs:
                continue
            seen_pairs.add((dname.upper(), gname))
            itypes = [str(it.get("type") or "") for it in (inter.get("interactionTypes") or []) if it.get("type")]
            dirs = [str(it.get("directionality") or "") for it in (inter.get("interactionTypes") or []) if it.get("directionality")]
            sources = [str(s.get("sourceDbName") or "") for s in (inter.get("sources") or []) if s.get("sourceDbName")]
            records.append(
                {
                    "compound_name": dname,
                    "target_gene": gname,
                    "source_catalog": "DGIdb_v5",
                    "concept_id": str(drug.get("conceptId") or ""),
                    "approved_flag": bool(drug.get("approved")),
                    "immunotherapy_flag": bool(drug.get("immunotherapy")),
                    "antineoplastic_flag": bool(drug.get("antiNeoplastic")),
                    "interaction_score": float(inter.get("interactionScore") or 0.0),
                    "interaction_types": "; ".join(sorted(set(itypes))) or "unspecified_interaction",
                    "directionality": "; ".join(sorted(set(dirs))) or "UNSPECIFIED",
                    "source_databases": "; ".join(sorted(set(sources))[:5]),
                    "tahoe_100m_present": False,
                    "pubchem_cid": "",
                    "canonical_smiles": "",
                    "molecular_formula": "",
                }
            )

    tahoe_df = load_tahoe_metadata_relevant_compounds(cfg, genes)
    tahoe_names = set(tahoe_df["drug"].astype(str).str.upper().tolist()) if not tahoe_df.empty else set()
    for r in records:
        if r["compound_name"].upper() in tahoe_names:
            r["tahoe_100m_present"] = True

    if not tahoe_df.empty:
        for _, tr in tahoe_df.iterrows():
            dname = str(tr["drug"]).strip()
            raw_tgts = tr.get("targets")
            if pd.isna(raw_tgts) or not str(raw_tgts).strip():
                continue
            tgts = str(raw_tgts).strip()
            first_tgt = tgts.split(",")[0].strip().upper()
            raw_cid = tr.get("pubchem_cid")
            cid_str = ""
            if pd.notna(raw_cid) and str(raw_cid).strip():
                try:
                    cid_str = str(int(float(raw_cid)))
                except Exception:
                    cid_str = str(raw_cid).strip()
            if (dname.upper(), first_tgt) not in seen_pairs and len(records) < 180:
                seen_pairs.add((dname.upper(), first_tgt))
                records.append(
                    {
                        "compound_name": dname,
                        "target_gene": first_tgt,
                        "source_catalog": "Tahoe-100M",
                        "concept_id": "",
                        "approved_flag": str(tr.get("human-approved", "")).lower() in {"yes", "true", "approved"},
                        "immunotherapy_flag": False,
                        "antineoplastic_flag": "cancer" in str(tr.get("gpt-notes-approval", "")).lower(),
                        "interaction_score": float("nan"),
                        "interaction_types": f"{tr.get('moa-broad', '')} | {tr.get('moa-fine', '')}".strip(" |"),
                        "directionality": "INHIBITORY" if "inhibitor" in str(tr.get("moa-fine", "")).lower() else "UNSPECIFIED",
                        "source_databases": "Tahoe-100M_drug_metadata",
                        "tahoe_100m_present": True,
                        "pubchem_cid": cid_str,
                        "canonical_smiles": "" if pd.isna(tr.get("canonical_smiles")) else str(tr.get("canonical_smiles")).strip(),
                        "molecular_formula": "",
                    }
                )

    reg_df = pd.DataFrame(records)
    if not reg_df.empty:
        top_names = reg_df["compound_name"].drop_duplicates().head(enrich_pubchem_limit).tolist()
        pub_map = lookup_pubchem_properties(
            top_names,
            cache_path=api_cache_dir / "pubchem_compounds_cache.json",
            refresh=refresh_apis,
        )
        for idx, row in reg_df.iterrows():
            pinfo = pub_map.get(str(row["compound_name"]).upper())
            if pinfo:
                if not row["pubchem_cid"] and pinfo.get("pubchem_cid"):
                    reg_df.loc[idx, "pubchem_cid"] = str(int(pinfo["pubchem_cid"]))
                if not row["canonical_smiles"] and pinfo.get("canonical_smiles"):
                    reg_df.loc[idx, "canonical_smiles"] = str(pinfo["canonical_smiles"])
                if not row["molecular_formula"] and pinfo.get("molecular_formula"):
                    reg_df.loc[idx, "molecular_formula"] = str(pinfo["molecular_formula"])

    csv_path = p4_dir / "drug_candidate_registry.csv"
    reg_df.to_csv(csv_path, index=False)

    return {
        "registry_df": reg_df,
        "gene_interaction_counts": gene_counts,
        "dgidb_status": dgidb_res.get("http_status", "cached" if dgidb_res.get("cache_hit") else "error"),
        "csv_path": str(csv_path),
    }
