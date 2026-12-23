"""Stage A: Programmatic GSE214319 NCBI RNA-seq count retrieval, mapping, and VST cross-check."""

from __future__ import annotations

import gzip
import re
from pathlib import Path
from typing import Any

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

from src.pipeline.phase27.common import (
    DEFAULT_PATHS,
    TARGET_ANTIGENS,
    Phase27Paths,
    download_binary_cached,
    file_provenance_entry,
    setup_logger,
    utc_now_iso,
    write_json_atomic,
)
from src.validation.phase27.validators import validate_stage_a_outputs

GSE_ID = "GSE214319"
NCBI_URLS: dict[str, str] = {
    "raw_counts": (
        "https://www.ncbi.nlm.nih.gov/geo/download/"
        "?type=rnaseq_counts&acc=GSE214319&format=file"
        "&file=GSE214319_raw_counts_GRCh38.p13_NCBI.tsv.gz"
    ),
    "tpm": (
        "https://www.ncbi.nlm.nih.gov/geo/download/"
        "?type=rnaseq_counts&acc=GSE214319&format=file"
        "&file=GSE214319_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz"
    ),
    "fpkm": (
        "https://www.ncbi.nlm.nih.gov/geo/download/"
        "?type=rnaseq_counts&acc=GSE214319&format=file"
        "&file=GSE214319_norm_counts_FPKM_GRCh38.p13_NCBI.tsv.gz"
    ),
    "geo_gsm_soft": (
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
        "?acc=GSE214319&targ=gsm&form=text&view=brief"
    ),
}

AUTHOR_VST_REL = Path("data/raw/geo/phase18/GSE214319_VST_data_cell_lines.xlsx")
GENE_INFO_REL = Path("data/raw/reference/Homo_sapiens.gene_info.gz")


def _classify_gsm(title: str, source_name: str, characteristics: list[str]) -> dict[str, Any]:
    """Derive canonical cell line/population, condition, and replicate strictly from GEO SOFT fields."""
    joined = " | ".join([title, source_name] + characteristics)
    low = joined.lower()

    rep_match = re.search(r"(?:rep(?:licate)?|donor|healthy)\s*[_\- ]?(\d+)", low)
    replicate = int(rep_match.group(1)) if rep_match else None

    if "dexamethasone" in low or re.search(r"\bdex\b", low):
        condition = "dexamethasone"
    elif "vehicle" in low or "ethanol" in low or re.search(r"\bveh\b", low):
        condition = "vehicle"
    else:
        condition = "untreated"

    if "nalm6" in low or "nalm-6" in low:
        sample_group = "NALM6"
        sample_class = "b_all_cell_line"
        is_ball = True
    elif "reh" in low and "gcr" in low:
        sample_group = "REH-GCR"
        sample_class = "b_all_cell_line"
        is_ball = True
    elif "reh" in low:
        sample_group = "REH-WT"
        sample_class = "b_all_cell_line"
        is_ball = True
    elif "pre-pro-b" in low or "pre_pro_b" in low or "pre pro b" in low:
        sample_group = "Healthy_BM_Pre-pro-B"
        sample_class = "healthy_donor_bm_b_cell"
        is_ball = False
    elif "pro-b" in low or "pro_b" in low or "pro b" in low:
        sample_group = "Healthy_BM_Pro-B"
        sample_class = "healthy_donor_bm_b_cell"
        is_ball = False
    elif "pre-b" in low or "pre_b" in low or "pre b" in low:
        sample_group = "Healthy_BM_Pre-B"
        sample_class = "healthy_donor_bm_b_cell"
        is_ball = False
    else:
        sample_group = "UNCLASSIFIED"
        sample_class = "unknown"
        is_ball = False

    return {
        "sample_group": sample_group,
        "sample_class": sample_class,
        "is_b_all_cell_line": is_ball,
        "condition": condition,
        "replicate": replicate,
    }


def parse_geo_gsm_soft(soft_path: Path) -> pd.DataFrame:
    """Parse GEO brief GSM SOFT text into a structured sample metadata table."""
    records: list[dict[str, Any]] = []
    cur: dict[str, Any] | None = None
    for raw_line in soft_path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw_line.strip()
        if line.startswith("^SAMPLE = "):
            if cur is not None:
                records.append(cur)
            cur = {
                "gsm_id": line.split("=", 1)[1].strip(),
                "title": "",
                "platform_id": "",
                "source_name": "",
                "characteristics": [],
                "treatment_protocol": "",
            }
        elif cur is None:
            continue
        elif line.startswith("!Sample_title = "):
            cur["title"] = line.split("=", 1)[1].strip()
        elif line.startswith("!Sample_platform_id = "):
            cur["platform_id"] = line.split("=", 1)[1].strip()
        elif line.startswith("!Sample_source_name_ch1 = "):
            cur["source_name"] = line.split("=", 1)[1].strip()
        elif line.startswith("!Sample_characteristics_ch1 = "):
            cur["characteristics"].append(line.split("=", 1)[1].strip())
        elif line.startswith("!Sample_treatment_protocol_ch1 = "):
            cur["treatment_protocol"] = line.split("=", 1)[1].strip()
    if cur is not None:
        records.append(cur)

    rows: list[dict[str, Any]] = []
    for rec in records:
        cls = _classify_gsm(rec["title"], rec["source_name"], rec["characteristics"])
        rows.append(
            {
                "gsm_id": rec["gsm_id"],
                "platform_id": rec["platform_id"],
                "title": rec["title"],
                "source_name": rec["source_name"],
                "characteristics_joined": " ; ".join(rec["characteristics"]),
                "sample_group": cls["sample_group"],
                "sample_class": cls["sample_class"],
                "is_b_all_cell_line": cls["is_b_all_cell_line"],
                "condition": cls["condition"],
                "replicate": cls["replicate"],
            }
        )
    df = pd.DataFrame(rows).sort_values(["sample_group", "condition", "replicate", "gsm_id"]).reset_index(drop=True)
    return df


def load_entrez_to_hgnc_map(gene_info_path: Path, entrez_ids: list[str]) -> pd.DataFrame:
    """Map human Entrez GeneIDs to HGNC symbols and Ensembl IDs using NCBI gene_info.gz."""
    wanted = {str(e) for e in entrez_ids}
    found: dict[str, dict[str, str]] = {}
    with gzip.open(gene_info_path, "rt", encoding="utf-8") as fh:
        header = fh.readline().lstrip("#").rstrip("\n").split("\t")
        idx_tax = header.index("tax_id")
        idx_gid = header.index("GeneID")
        idx_sym = header.index("Symbol")
        idx_xref = header.index("dbXrefs")
        idx_chr = header.index("chromosome")
        idx_type = header.index("type_of_gene")
        idx_desc = header.index("description")
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= idx_desc or parts[idx_tax] != "9606":
                continue
            gid = parts[idx_gid]
            if gid not in wanted:
                continue
            ens = ""
            for x in parts[idx_xref].split("|"):
                if x.startswith("Ensembl:"):
                    ens = x.split("Ensembl:", 1)[1].strip()
                    break
            found[gid] = {
                "hgnc_symbol": parts[idx_sym].strip(),
                "ensembl_id": ens,
                "chromosome": parts[idx_chr].strip(),
                "type_of_gene": parts[idx_type].strip(),
                "description": parts[idx_desc].strip(),
            }

    rows = []
    for eid in entrez_ids:
        s = str(eid)
        info = found.get(s)
        if info:
            rows.append({"entrez_id": s, "mapped": True, **info})
        else:
            rows.append(
                {
                    "entrez_id": s,
                    "mapped": False,
                    "hgnc_symbol": None,
                    "ensembl_id": None,
                    "chromosome": None,
                    "type_of_gene": None,
                    "description": None,
                }
            )
    return pd.DataFrame(rows)


def _load_author_vst_sheet(xlsx_path: Path) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Read author-provided GSE214319 VST Excel sheets without silently altering metadata."""
    wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
    sheet_names = list(wb.sheetnames)
    wb.close()

    sheet1 = pd.read_excel(xlsx_path, sheet_name="VST_data_annotated_prism")
    sheet2 = pd.read_excel(xlsx_path, sheet_name="VST_data_log2foldchange")
    extra_cols_sheet1 = [c for c in sheet1.columns if "gres" in str(c).lower()]
    lfc_non_null = int(sheet1["log2FoldChange"].notna().sum()) if "log2FoldChange" in sheet1.columns else 0

    meta_info = {
        "sheet_names": sheet_names,
        "sheet1_shape": [int(x) for x in sheet1.shape],
        "sheet2_shape": [int(x) for x in sheet2.shape],
        "sheet1_undocumented_gres_columns": [str(c) for c in extra_cols_sheet1],
        "sheet1_log2FoldChange_non_null": lfc_non_null,
    }
    return sheet2, meta_info


def _build_vst_column_map(meta_df: pd.DataFrame, vst_df: pd.DataFrame) -> dict[str, str]:
    """Match author Excel VST_data_log2foldchange sample columns to GEO GSM IDs."""
    col_map: dict[str, str] = {}
    cell_meta = meta_df[meta_df["is_b_all_cell_line"]]
    for _, row in cell_meta.iterrows():
        grp = row["sample_group"]
        cond = "veh" if row["condition"] == "vehicle" else "dex"
        rep = row["replicate"]
        if grp == "NALM6":
            prefix = "NALM6"
        elif grp == "REH-GCR":
            prefix = "REH GCR"
        elif grp == "REH-WT":
            prefix = "REH wt"
        else:
            continue
        col_name = f"{prefix}_Rep{rep}_{cond}"
        if col_name in vst_df.columns:
            col_map[row["gsm_id"]] = col_name
    return col_map


def _compare_ncbi_vs_author_vst(
    tpm_df: pd.DataFrame,
    gene_map_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    vst_df: pd.DataFrame,
    col_map: dict[str, str],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compare NCBI log2(TPM+1) vs author DESeq2 VST per sample and per target antigen."""
    vst = vst_df.copy()
    vst["ensembl_clean"] = vst["gene.name"].astype(str).str.split(".").str[0].str.strip()
    vst["sym_clean"] = vst["Gene_symbol"].astype(str).str.strip().str.upper()

    gm = gene_map_df.copy()
    gm["ensembl_clean"] = gm["ensembl_id"].fillna("").astype(str).str.split(".").str[0].str.strip()
    gm["sym_clean"] = gm["hgnc_symbol"].fillna("").astype(str).str.strip().str.upper()

    # Align by Ensembl ID first (unique 1-to-1 only to avoid ambiguous duplicates).
    gm_ens = gm[gm["ensembl_clean"] != ""].drop_duplicates(subset=["ensembl_clean"], keep="first")
    vst_ens = vst[vst["ensembl_clean"] != ""].drop_duplicates(subset=["ensembl_clean"], keep="first")
    merged = gm_ens[["entrez_id", "hgnc_symbol", "ensembl_clean"]].merge(
        vst_ens[["ensembl_clean"] + list(col_map.values())],
        on="ensembl_clean",
        how="inner",
    )
    eids = merged["entrez_id"].tolist()

    sample_rows: list[dict[str, Any]] = []
    meta_idx = meta_df.set_index("gsm_id")
    for gsm_id, vst_col in sorted(col_map.items()):
        x = np.log2(tpm_df.loc[eids, gsm_id].to_numpy(dtype=np.float64) + 1.0)
        y = pd.to_numeric(merged[vst_col], errors="coerce").to_numpy(dtype=np.float64)
        ok = np.isfinite(x) & np.isfinite(y)
        r_p = float(stats.pearsonr(x[ok], y[ok]).statistic) if ok.sum() > 2 else float("nan")
        r_s = float(stats.spearmanr(x[ok], y[ok]).statistic) if ok.sum() > 2 else float("nan")
        sample_rows.append(
            {
                "gsm_id": gsm_id,
                "author_vst_column": vst_col,
                "sample_group": str(meta_idx.loc[gsm_id, "sample_group"]),
                "condition": str(meta_idx.loc[gsm_id, "condition"]),
                "replicate": int(meta_idx.loc[gsm_id, "replicate"]),
                "n_genes_matched_ensembl": int(ok.sum()),
                "pearson_r_log2tpm_vs_vst": round(r_p, 6),
                "spearman_rho_log2tpm_vs_vst": round(r_s, 6),
            }
        )

    # Target antigen delta concordance (dex - veh in log2(TPM+1) vs author VST)
    antigen_rows: list[dict[str, Any]] = []
    for sym in TARGET_ANTIGENS:
        sub_m = merged[merged["hgnc_symbol"].str.upper() == sym]
        if sub_m.empty:
            continue
        eid = str(sub_m.iloc[0]["entrez_id"])
        for grp in ("NALM6", "REH-WT", "REH-GCR"):
            g_meta = meta_df[meta_df["sample_group"] == grp]
            veh_gsms = g_meta[g_meta["condition"] == "vehicle"]["gsm_id"].tolist()
            dex_gsms = g_meta[g_meta["condition"] == "dexamethasone"]["gsm_id"].tolist()
            veh_tpm = float(np.mean(np.log2(tpm_df.loc[eid, veh_gsms].to_numpy(dtype=np.float64) + 1.0)))
            dex_tpm = float(np.mean(np.log2(tpm_df.loc[eid, dex_gsms].to_numpy(dtype=np.float64) + 1.0)))
            veh_vst = float(np.mean([float(sub_m.iloc[0][col_map[g]]) for g in veh_gsms]))
            dex_vst = float(np.mean([float(sub_m.iloc[0][col_map[g]]) for g in dex_gsms]))
            d_tpm = dex_tpm - veh_tpm
            d_vst = dex_vst - veh_vst
            antigen_rows.append(
                {
                    "cell_line": grp,
                    "hgnc_symbol": sym,
                    "entrez_id": eid,
                    "ncbi_mean_veh_log2tpm1": round(veh_tpm, 4),
                    "ncbi_mean_dex_log2tpm1": round(dex_tpm, 4),
                    "ncbi_delta_log2tpm1": round(d_tpm, 4),
                    "author_mean_veh_vst": round(veh_vst, 4),
                    "author_mean_dex_vst": round(dex_vst, 4),
                    "author_delta_vst": round(d_vst, 4),
                    "same_direction": bool(np.sign(d_tpm) == np.sign(d_vst)) if (d_tpm != 0 and d_vst != 0) else None,
                }
            )
    return pd.DataFrame(sample_rows), pd.DataFrame(antigen_rows)


def run_stage_a(
    paths: Phase27Paths = DEFAULT_PATHS,
    *,
    refresh: bool = False,
) -> dict[str, Any]:
    """Execute Stage A end-to-end with caching, validation, and provenance."""
    paths.ensure_dirs()
    logger = setup_logger("phase27.stage_a", paths.logs_dir / "stage_a.log")
    logger.info("Starting Stage A: GSE214319 NCBI raw-count retrieval and validation")

    downloaded: dict[str, dict[str, Any]] = {}
    local_files = {
        "raw_counts": paths.raw_geo_dir / "GSE214319_raw_counts_GRCh38.p13_NCBI.tsv.gz",
        "tpm": paths.raw_geo_dir / "GSE214319_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz",
        "fpkm": paths.raw_geo_dir / "GSE214319_norm_counts_FPKM_GRCh38.p13_NCBI.tsv.gz",
        "geo_gsm_soft": paths.raw_geo_dir / "GSE214319_gsm_brief.soft.txt",
    }
    for key, url in NCBI_URLS.items():
        dest, from_cache = download_binary_cached(
            url, local_files[key], refresh=refresh, timeout=90, logger=logger
        )
        downloaded[key] = {
            **file_provenance_entry(dest, paths.root),
            "url": url,
            "from_cache": from_cache,
        }
        logger.info("%s: %s (%d bytes, cache=%s)", key, dest.name, dest.stat().st_size, from_cache)

    meta_df = parse_geo_gsm_soft(local_files["geo_gsm_soft"])
    counts_df = pd.read_csv(local_files["raw_counts"], sep="\t", dtype={"GeneID": str}).set_index("GeneID")
    tpm_df = pd.read_csv(local_files["tpm"], sep="\t", dtype={"GeneID": str}).set_index("GeneID")
    fpkm_df = pd.read_csv(local_files["fpkm"], sep="\t", dtype={"GeneID": str}).set_index("GeneID")

    gene_info_path = paths.root / GENE_INFO_REL
    gene_map_df = load_entrez_to_hgnc_map(gene_info_path, counts_df.index.astype(str).tolist())

    validation = validate_stage_a_outputs(counts_df, meta_df, gene_map_df)
    if not validation["valid"]:
        raise ValueError(f"Stage A validation failed: {validation['errors']}")

    # Cross-check NCBI TPM/counts against author VST Excel
    author_vst_path = paths.root / AUTHOR_VST_REL
    vst_df, vst_meta = _load_author_vst_sheet(author_vst_path)
    col_map = _build_vst_column_map(meta_df, vst_df)
    sample_corr_df, antigen_cmp_df = _compare_ncbi_vs_author_vst(tpm_df, gene_map_df, meta_df, vst_df, col_map)

    # Save library-size & zero-fraction QC per sample (preserving absent healthy-donor GSMs honestly)
    present_gsms = [g for g in meta_df["gsm_id"] if g in counts_df.columns]
    lib_sizes = counts_df[present_gsms].sum(axis=0)
    detected = (counts_df[present_gsms] > 0).sum(axis=0)
    meta_qc = meta_df.copy()
    meta_qc["present_in_ncbi_counts"] = meta_qc["gsm_id"].isin(counts_df.columns)
    meta_qc["total_raw_counts"] = meta_qc["gsm_id"].map(lib_sizes)
    meta_qc["detected_genes_gt0"] = meta_qc["gsm_id"].map(detected)
    meta_qc["author_vst_column"] = meta_qc["gsm_id"].map(col_map)

    # Identify duplicated HGNC symbols explicitly (for transparent reporting)
    dup_mask = gene_map_df["hgnc_symbol"].notna() & gene_map_df["hgnc_symbol"].duplicated(keep=False)
    dup_genes_df = gene_map_df[dup_mask].sort_values(["hgnc_symbol", "entrez_id"])

    # Persist processed outputs inside Phase 27 directories only
    meta_csv = paths.processed_dir / "gse214319_sample_metadata.csv"
    gene_map_csv = paths.processed_dir / "gse214319_gene_mapping.csv"
    counts_pq = paths.processed_dir / "gse214319_raw_counts.parquet"
    tpm_pq = paths.processed_dir / "gse214319_tpm.parquet"
    fpkm_pq = paths.processed_dir / "gse214319_fpkm.parquet"
    dup_csv = paths.reports_dir / "stage_a_duplicate_hgnc_symbols.csv"
    vst_sample_csv = paths.reports_dir / "stage_a_ncbi_vs_author_vst_samples.csv"
    vst_antigen_csv = paths.reports_dir / "stage_a_ncbi_vs_author_vst_antigens.csv"
    sample_qc_csv = paths.reports_dir / "stage_a_gse214319_sample_qc.csv"

    meta_qc.to_csv(meta_csv, index=False)
    meta_qc.to_csv(sample_qc_csv, index=False)
    gene_map_df.to_csv(gene_map_csv, index=False)
    counts_df.to_parquet(counts_pq)
    tpm_df.to_parquet(tpm_pq)
    fpkm_df.to_parquet(fpkm_pq)
    dup_genes_df.to_csv(dup_csv, index=False)
    sample_corr_df.to_csv(vst_sample_csv, index=False)
    antigen_cmp_df.to_csv(vst_antigen_csv, index=False)

    same_dir_valid = antigen_cmp_df["same_direction"].dropna()
    summary = {
        "stage": "stage_a",
        "gse_id": GSE_ID,
        "completed_utc": utc_now_iso(),
        "validation": validation,
        "author_vst_metadata": vst_meta,
        "vst_matched_cell_line_samples": int(len(sample_corr_df)),
        "vst_min_spearman_rho": round(float(sample_corr_df["spearman_rho_log2tpm_vs_vst"].min()), 6) if not sample_corr_df.empty else None,
        "vst_max_spearman_rho": round(float(sample_corr_df["spearman_rho_log2tpm_vs_vst"].max()), 6) if not sample_corr_df.empty else None,
        "vst_min_pearson_r": round(float(sample_corr_df["pearson_r_log2tpm_vs_vst"].min()), 6) if not sample_corr_df.empty else None,
        "vst_antigen_same_direction_count": int(same_dir_valid.sum()),
        "vst_antigen_comparable_count": int(len(same_dir_valid)),
        "raw_downloads": downloaded,
        "reference_inputs": [
            file_provenance_entry(author_vst_path, paths.root),
            file_provenance_entry(gene_info_path, paths.root),
        ],
        "outputs": [
            file_provenance_entry(p, paths.root)
            for p in (meta_csv, gene_map_csv, counts_pq, tpm_pq, fpkm_pq, dup_csv, vst_sample_csv, vst_antigen_csv, sample_qc_csv)
        ],
    }
    write_json_atomic(paths.reports_dir / "stage_a_summary.json", summary)
    logger.info(
        "Stage A complete: %d genes x %d samples, VST min Spearman rho=%.4f, antigen dir match=%d/%d",
        validation["n_genes_raw"],
        validation["n_samples_matched"],
        summary["vst_min_spearman_rho"],
        summary["vst_antigen_same_direction_count"],
        summary["vst_antigen_comparable_count"],
    )
    return summary
