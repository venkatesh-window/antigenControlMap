"""Pathway enrichment analysis using GSEApy and cached official Reactome / GO gene-set libraries."""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Any

import gseapy as gp
import pandas as pd

from config.settings import AppSettings, get_settings

logger = logging.getLogger(__name__)

# Domain-relevant biological theme keywords from Part C Section 10
RELEVANT_PATHWAY_KEYWORDS = (
    "b cell",
    "b-cell",
    "bcr",
    "immunoglobulin",
    "lymphocyte",
    "leukocyte",
    "antigen",
    "transcription",
    "chromatin",
    "mrna",
    "rna",
    "splicing",
    "polyadenylation",
    "glycosylation",
    "n-linked",
    "trafficking",
    "golgi",
    "endoplasmic reticulum",
    "ubiquitin",
    "proteasome",
    "degradation",
    "signaling",
    "nf-kb",
    "pi3k",
    "btk",
)


def load_or_cache_enrichr_library(
    library_name: str,
    *,
    cache_dir: Path,
    organism: str = "Human",
) -> tuple[dict[str, list[str]], str]:
    """Download an official Enrichr GMT library once and cache it locally for reproducibility."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    safe_name = library_name.replace("/", "_")
    cache_path = cache_dir / f"{safe_name}.json"

    if cache_path.exists() and cache_path.stat().st_size > 0:
        data = json.loads(cache_path.read_text(encoding="utf-8"))
        return data, f"cached:{cache_path}"

    gene_sets = gp.get_library(name=library_name, organism=organism)
    if not isinstance(gene_sets, dict) or not gene_sets:
        raise ValueError(f"Empty or invalid Enrichr library returned for {library_name!r}")
    cache_path.write_text(json.dumps(gene_sets, indent=2) + "\n", encoding="utf-8")
    return gene_sets, f"fetched_and_cached:{cache_path}"


def resolve_enrichr_libraries(cache_dir: Path) -> dict[str, tuple[dict[str, list[str]], str]]:
    """Load Reactome and GO Biological Process libraries with fallback library version names."""
    candidates = {
        "Reactome": ["Reactome_Pathways_2024", "Reactome_2022"],
        "GO_Biological_Process": ["GO_Biological_Process_2025", "GO_Biological_Process_2023", "GO_Biological_Process_2021"],
    }
    available_names: set[str] | None = None
    loaded: dict[str, tuple[dict[str, list[str]], str]] = {}

    for db_label, name_options in candidates.items():
        # First check local cache
        found_local = False
        for opt in name_options:
            local_p = cache_dir / f"{opt}.json"
            if local_p.exists() and local_p.stat().st_size > 0:
                loaded[db_label] = load_or_cache_enrichr_library(opt, cache_dir=cache_dir)
                found_local = True
                break
        if found_local:
            continue

        if available_names is None:
            try:
                available_names = set(gp.get_library_name(organism="Human"))
            except Exception as exc:
                logger.warning("Could not fetch Enrichr library index: %s", exc)
                available_names = set()

        chosen = next((opt for opt in name_options if opt in available_names), None)
        if chosen is None and available_names:
            prefix = "Reactome" if db_label == "Reactome" else "GO_Biological_Process"
            matches = sorted((n for n in available_names if n.startswith(prefix)), reverse=True)
            chosen = matches[0] if matches else None

        if chosen:
            try:
                loaded[db_label] = load_or_cache_enrichr_library(chosen, cache_dir=cache_dir)
            except Exception as exc:
                logger.warning("Failed to load Enrichr library %s: %s", chosen, exc)

    return loaded


def run_overrepresentation_enrichment(
    gene_list: list[str],
    *,
    gene_sets: dict[str, list[str]],
    background: list[str] | int | None,
    source_database: str,
    analysis_label: str,
    dataset_accession: str,
    padj_threshold: float = 0.25,
    top_n: int = 40,
) -> pd.DataFrame:
    """Execute hypergeometric ORA via gseapy.enrich and standardize required columns."""
    clean_genes = sorted({str(g).strip().upper() for g in gene_list if g and str(g).strip()})
    if len(clean_genes) < 5:
        return pd.DataFrame()

    enr = gp.enrich(
        gene_list=clean_genes,
        gene_sets=gene_sets,
        background=background,
        outdir=None,
        no_plot=True,
        verbose=False,
    )
    res_df = enr.results
    if res_df is None or res_df.empty:
        return pd.DataFrame()

    out = pd.DataFrame(
        {
            "analysis_label": analysis_label,
            "dataset_accession": dataset_accession,
            "source_database": source_database,
            "pathway_name": res_df["Term"],
            "overlap": res_df["Overlap"],
            "overlapping_genes": res_df["Genes"],
            "p_value": pd.to_numeric(res_df["P-value"], errors="coerce"),
            "adjusted_p_value": pd.to_numeric(res_df["Adjusted P-value"], errors="coerce"),
            "odds_ratio": pd.to_numeric(res_df["Odds Ratio"], errors="coerce"),
            "enrichment_score": pd.to_numeric(res_df["Combined Score"], errors="coerce"),
            "input_gene_count": len(clean_genes),
        }
    )
    out["domain_relevant_topic"] = out["pathway_name"].astype(str).str.lower().apply(
        lambda t: any(kw in t for kw in RELEVANT_PATHWAY_KEYWORDS)
    )
    out = out.sort_values(by=["adjusted_p_value", "p_value", "enrichment_score"], ascending=[True, True, False])
    sig = out[out["adjusted_p_value"] <= padj_threshold]
    return (sig if len(sig) >= 5 else out).head(top_n).reset_index(drop=True)


def run_phase3_pathway_enrichment(settings: AppSettings | None = None) -> pd.DataFrame:
    """Run Reactome & GO Biological Process enrichment on Phase 3 DE and correlation signatures."""
    cfg = settings or get_settings()
    ref_cache = cfg.raw_data_dir / "reference" / "enrichr"
    libs = resolve_enrichr_libraries(ref_cache)
    if not libs:
        return pd.DataFrame(
            [
                {
                    "analysis_label": "pathway_enrichment_unavailable",
                    "dataset_accession": "NONE",
                    "source_database": "Enrichr/Reactome",
                    "pathway_name": "Enrichment libraries could not be fetched or loaded offline.",
                    "overlap": "",
                    "overlapping_genes": "",
                    "p_value": float("nan"),
                    "adjusted_p_value": float("nan"),
                    "odds_ratio": float("nan"),
                    "enrichment_score": float("nan"),
                    "input_gene_count": 0,
                    "domain_relevant_topic": False,
                }
            ]
        )

    de_dir = cfg.reports_dir / "phase3" / "de_tables"
    corr_dir = cfg.reports_dir / "phase3" / "correlations"
    frames: list[pd.DataFrame] = []

    # Define candidate gene lists derived purely from Phase 3 real DE & correlation outputs
    gene_set_inputs: list[tuple[str, str, list[str], list[str]]] = []

    # 1. GSE191007 sgNUDT21 upregulated & downregulated signatures
    p_nudt = de_dir / "GSE191007_sgNUDT21_vs_sgROSA.csv"
    if p_nudt.exists():
        df_n = pd.read_csv(p_nudt)
        bg = df_n["gene_symbol"].dropna().astype(str).tolist()
        sig_up = df_n[(df_n["adj_p_value"] < 0.05) & (df_n["log2_fc"] > 0.5)]["gene_symbol"].tolist()
        if len(sig_up) < 15:
            sig_up = df_n[df_n["log2_fc"] > 0].sort_values("p_value").head(150)["gene_symbol"].tolist()
        else:
            sig_up = sig_up[:250]
        gene_set_inputs.append(("GSE191007_sgNUDT21_upregulated", "GSE191007", sig_up, bg))

    # 2. GSE191007 sgZNF143 downregulated signature
    p_znf = de_dir / "GSE191007_sgZNF143_vs_sgROSA.csv"
    if p_znf.exists():
        df_z = pd.read_csv(p_znf)
        bg = df_z["gene_symbol"].dropna().astype(str).tolist()
        sig_dn = df_z[(df_z["adj_p_value"] < 0.05) & (df_z["log2_fc"] < -0.5)]["gene_symbol"].tolist()
        if len(sig_dn) < 15:
            sig_dn = df_z[df_z["log2_fc"] < 0].sort_values("p_value").head(150)["gene_symbol"].tolist()
        else:
            sig_dn = sig_dn[:250]
        gene_set_inputs.append(("GSE191007_sgZNF143_downregulated", "GSE191007", sig_dn, bg))

    # 3. GSE153670 top positive CD19 correlates (pre-CART19 B-ALL patients)
    p_corr153 = corr_dir / "GSE153670_cd19_spearman_correlations.csv"
    if p_corr153.exists():
        df_c = pd.read_csv(p_corr153)
        bg = df_c["gene_symbol"].dropna().astype(str).tolist()
        pos = df_c[(df_c["spearman_r"] > 0) & (df_c["adj_p_value"] < 0.05)]["gene_symbol"].head(200).tolist()
        if len(pos) < 20:
            pos = df_c[df_c["spearman_r"] > 0].head(150)["gene_symbol"].tolist()
        gene_set_inputs.append(("GSE153670_CD19_positive_correlates", "GSE153670", pos, bg))

    # 4. DepMap Lymphoid positive CD19 correlates
    p_corrdm = corr_dir / "DEPMAP_lymphoid_cd19_spearman_correlations.csv"
    if p_corrdm.exists():
        df_d = pd.read_csv(p_corrdm)
        bg = df_d["gene_symbol"].dropna().astype(str).tolist()
        pos_dm = df_d[(df_d["spearman_r"] > 0) & (df_d["adj_p_value"] < 0.05)]["gene_symbol"].head(200).tolist()
        if len(pos_dm) < 20:
            pos_dm = df_d[df_d["spearman_r"] > 0].head(150)["gene_symbol"].tolist()
        gene_set_inputs.append(("DEPMAP_lymphoid_CD19_positive_correlates", "DEPMAP_24Q4_PUBLIC", pos_dm, bg))

    for label, acc, genes, bg in gene_set_inputs:
        for db_label, (gsets, db_origin) in libs.items():
            try:
                res = run_overrepresentation_enrichment(
                    genes,
                    gene_sets=gsets,
                    background=bg,
                    source_database=f"{db_label} ({Path(db_origin.split(':', 1)[-1]).stem})",
                    analysis_label=label,
                    dataset_accession=acc,
                )
                if not res.empty:
                    frames.append(res)
            except Exception as exc:
                logger.warning("Enrichment failed for %s / %s: %s", label, db_label, exc)

    combined = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    out_csv = cfg.reports_dir / "phase3" / "pathway_enrichment.csv"
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    combined.to_csv(out_csv, index=False)
    return combined
