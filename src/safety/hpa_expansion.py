"""Expand HPA healthy-tissue, immune-cell, and IHC evidence across all 20 panel genes."""

from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any
import zipfile

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings
from src.data.download_manager import DownloadManager
from src.data.proteomics_downloader import download_hpa_antigen_panel

HPA_20_GENES: dict[str, str] = {
    "PAX5": "ENSG00000196092",
    "EBF1": "ENSG00000164330",
    "ZNF143": "ENSG00000166478",
    "NUDT21": "ENSG00000167005",
    "SRSF3": "ENSG00000112081",
    "SPPL3": "ENSG00000157837",
    "CD81": "ENSG00000110651",
    "CD19": "ENSG00000177455",
    "CD22": "ENSG00000012124",
    "CD79A": "ENSG00000105369",
    "CD72": "ENSG00000137101",
    "MS4A1": "ENSG00000156738",
    "CD276": "ENSG00000103855",
    "BTK": "ENSG00000010671",
    "SYK": "ENSG00000165025",
    "EZH2": "ENSG00000106462",
    "RHOA": "ENSG00000067560",
    "CUL1": "ENSG00000055130",
    "TCF3": "ENSG00000071564",
    "IKZF1": "ENSG00000185811",
}

LYMPHOID_TISSUES = {"lymph node", "tonsil", "spleen", "appendix", "bone marrow"}


def _read_zip_tsv_filtered(zip_path: Path, genes: set[str]) -> pd.DataFrame:
    if not zip_path.exists():
        return pd.DataFrame()
    with zipfile.ZipFile(zip_path) as zf:
        with zf.open(zf.namelist()[0]) as handle:
            df = pd.read_csv(handle, sep="\t", low_memory=False)
    col = "Gene name" if "Gene name" in df.columns else ("Gene" if "Gene" in df.columns else None)
    if not col:
        return pd.DataFrame()
    return df[df[col].astype(str).str.upper().isin(genes)].copy()


def build_expanded_hpa_safety_evidence(
    *,
    settings: AppSettings | None = None,
    allow_download: bool = True,
) -> dict[str, Any]:
    """Assemble normal-tissue RNA, immune-cell RNA, IHC staining, and missingness across 20 genes."""
    cfg = settings or get_settings()
    hpa_raw = cfg.raw_data_dir / "hpa"
    proc_p5 = cfg.processed_data_dir / "protein" / "HPA_ANTIGEN_PANEL_P5"
    p5_dir = cfg.reports_dir / "phase5"
    proc_p5.mkdir(parents=True, exist_ok=True)
    p5_dir.mkdir(parents=True, exist_ok=True)

    if allow_download:
        dm = DownloadManager(settings=cfg, max_file_size_mb=550.0)
        download_hpa_antigen_panel(
            download_manager=dm,
            genes=HPA_20_GENES,
            include_bulk_tsvs=True,
            settings=cfg,
        )

    gene_set = set(HPA_20_GENES.keys())
    tis_df = _read_zip_tsv_filtered(hpa_raw / "rna_tissue_consensus.tsv.zip", gene_set)
    imm_df = _read_zip_tsv_filtered(hpa_raw / "rna_immune_cell.tsv.zip", gene_set)
    ihc_df = _read_zip_tsv_filtered(hpa_raw / "normal_ihc_data.tsv.zip", gene_set)

    if not tis_df.empty:
        tis_df.to_csv(proc_p5 / "hpa_20gene_tissue_rna_consensus.csv", index=False)
    if not imm_df.empty:
        imm_df.to_csv(proc_p5 / "hpa_20gene_immune_cell_rna.csv", index=False)
    if not ihc_df.empty:
        ihc_df.to_csv(proc_p5 / "hpa_20gene_normal_ihc.csv", index=False)

    # Also read per-gene JSON annotations for UniProt, reliability, subcellular localization
    json_meta: dict[str, dict[str, Any]] = {}
    for sym, ensg in HPA_20_GENES.items():
        jp = hpa_raw / f"{ensg}_{sym}.json"
        if jp.exists():
            try:
                raw_j = json.loads(jp.read_text(encoding="utf-8"))
                json_meta[sym] = {
                    "uniprot_id": ", ".join(raw_j.get("Uniprot", [])) if isinstance(raw_j.get("Uniprot"), list) else str(raw_j.get("Uniprot") or ""),
                    "subcellular_location": "; ".join(raw_j.get("Subcellular location", [])) if isinstance(raw_j.get("Subcellular location"), list) else str(raw_j.get("Subcellular location") or ""),
                    "rna_tissue_specificity": str(raw_j.get("RNA tissue specificity") or ""),
                    "reliability_ih": str(raw_j.get("Reliability (IH)") or ""),
                }
            except Exception:
                pass

    rows: list[dict[str, Any]] = []
    imm_summary_rows: list[dict[str, Any]] = []

    for sym, ensg in HPA_20_GENES.items():
        jm = json_meta.get(sym, {})

        # Normal tissue consensus RNA
        max_non_lymph = float("nan")
        top_non_lymph = "MISSING"
        n_tissues_ge_10 = None
        n_tissues_measured = 0
        if not tis_df.empty:
            gt = tis_df[tis_df["Gene name"].astype(str).str.upper() == sym].copy()
            gt["nTPM"] = pd.to_numeric(gt["nTPM"], errors="coerce")
            gt = gt[gt["nTPM"].notna()]
            n_tissues_measured = int(len(gt))
            non_l = gt[~gt["Tissue"].astype(str).str.lower().isin(LYMPHOID_TISSUES)]
            if not non_l.empty:
                idx = non_l["nTPM"].idxmax()
                max_non_lymph = float(non_l.loc[idx, "nTPM"])
                top_non_lymph = f"{non_l.loc[idx, 'Tissue']} ({max_non_lymph:.1f} nTPM)"
                n_tissues_ge_10 = int((non_l["nTPM"] >= 10.0).sum())

        # Immune cell RNA (B-cell vs T-cell/NK vs Monocyte/Granulocyte)
        b_cell_max = float("nan")
        t_nk_max = float("nan")
        myeloid_max = float("nan")
        if not imm_df.empty:
            gi = imm_df[imm_df["Gene name"].astype(str).str.upper() == sym].copy()
            gi["nTPM"] = pd.to_numeric(gi["nTPM"], errors="coerce")
            gi = gi[gi["nTPM"].notna()]
            ic_col = gi["Immune cell"].astype(str).str.lower()
            b_sub = gi[ic_col.str.contains("b-cell", na=False)]
            t_sub = gi[ic_col.str.contains("t-cell|treg|mait|nk-cell", na=False)]
            m_sub = gi[ic_col.str.contains("monocyte|neutrophil|eosinophil|basophil|dendritic", na=False)]
            if not b_sub.empty:
                b_cell_max = float(b_sub["nTPM"].max())
            if not t_sub.empty:
                t_nk_max = float(t_sub["nTPM"].max())
            if not m_sub.empty:
                myeloid_max = float(m_sub["nTPM"].max())

            imm_summary_rows.append(
                {
                    "gene_symbol": sym,
                    "b_cell_max_ntpm": b_cell_max,
                    "t_nk_cell_max_ntpm": t_nk_max,
                    "myeloid_dc_max_ntpm": myeloid_max,
                    "b_to_t_nk_ratio": round(b_cell_max / max(t_nk_max, 0.1), 2) if (np.isfinite(b_cell_max) and np.isfinite(t_nk_max)) else float("nan"),
                    "immune_selectivity_note": (
                        "B-cell enriched vs T/NK"
                        if (np.isfinite(b_cell_max) and np.isfinite(t_nk_max) and b_cell_max > 3.0 * max(t_nk_max, 1.0))
                        else ("High T/NK cell RNA (>20 nTPM; fratricide/T-cell toxicity risk)" if np.isfinite(t_nk_max) and t_nk_max > 20.0 else "Moderate/low immune lineage contrast")
                    ),
                }
            )

        # Normal IHC protein (strictly distinguish missing genes from Negative staining!)
        ihc_measured_count = 0
        ihc_high_med_non_lymph = None
        ihc_status_note = "NOT_IN_HPA_IHC_TSV (missing IHC cannot imply protein absence)"
        if not ihc_df.empty:
            ip = ihc_df[ihc_df["Gene name"].astype(str).str.upper() == sym].copy()
            if not ip.empty:
                ihc_measured_count = int(len(ip))
                non_l_ip = ip[~ip["Tissue"].astype(str).str.lower().isin(LYMPHOID_TISSUES)]
                ihc_high_med_non_lymph = int(non_l_ip["Level"].astype(str).str.lower().isin({"high", "medium"}).sum())
                ihc_status_note = f"{ihc_measured_count} IHC tissue-cell records; {ihc_high_med_non_lymph} non-lymphoid High/Med"

        warnings: list[str] = []
        if n_tissues_ge_10 is not None and n_tissues_ge_10 >= 25:
            warnings.append(f"UBIQUITOUS_NORMAL_TISSUE_RNA ({n_tissues_ge_10} non-lymphoid tissues >=10 nTPM)")
        if np.isfinite(t_nk_max) and t_nk_max > 20.0:
            warnings.append(f"EXPRESSED_IN_T_NK_CELLS ({t_nk_max:.1f} nTPM)")
        if ihc_high_med_non_lymph is not None and ihc_high_med_non_lymph >= 20:
            warnings.append(f"BROAD_IHC_PROTEIN_STAINING ({ihc_high_med_non_lymph} non-lymphoid High/Med entries)")
        if ihc_measured_count == 0:
            warnings.append("MISSING_IHC_DATA (never infer absent protein)")

        rows.append(
            {
                "gene_symbol": sym,
                "ensembl_id": ensg,
                "uniprot_id": jm.get("uniprot_id", ""),
                "subcellular_location": jm.get("subcellular_location", ""),
                "rna_tissue_specificity": jm.get("rna_tissue_specificity", ""),
                "hpa_tissues_measured": n_tissues_measured,
                "hpa_non_lymphoid_tissues_ge_10ntpm": n_tissues_ge_10,
                "hpa_max_non_lymphoid_ntpm": max_non_lymph,
                "hpa_top_non_lymphoid_tissue": top_non_lymph,
                "hpa_b_cell_max_ntpm": b_cell_max,
                "hpa_t_nk_cell_max_ntpm": t_nk_max,
                "hpa_myeloid_dc_max_ntpm": myeloid_max,
                "hpa_ihc_records_count": ihc_measured_count,
                "hpa_ihc_non_lymphoid_high_med": ihc_high_med_non_lymph,
                "ihc_missingness_note": ihc_status_note,
                "computational_safety_warnings": "; ".join(warnings) if warnings else "Restricted non-lymphoid normal tissue profile (computational indicator only)",
            }
        )

    out_df = pd.DataFrame(rows)
    imm_sum_df = pd.DataFrame(imm_summary_rows)

    out_df.to_csv(proc_p5 / "hpa_20gene_expanded_evidence.csv", index=False)
    ev_csv = p5_dir / "phase5_hpa_expanded_evidence.csv"
    imm_csv = p5_dir / "phase5_hpa_immune_expression.csv"
    out_df.to_csv(ev_csv, index=False)
    imm_sum_df.to_csv(imm_csv, index=False)

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    md_lines = [
        "# Phase 5 Expanded Human Protein Atlas (20-Gene) Safety & Selectivity Report",
        "",
        f"- **Generated UTC:** {now_utc}",
        f"- **Coverage:** Expanded from 11 genes in Phase 4 to **all {len(out_df)} target/regulator/pathway genes** (`rna_tissue_consensus.tsv.zip`, `rna_immune_cell.tsv.zip`, `normal_ihc_data.tsv.zip`, + official HPA Ensembl JSONs).",
        "- **Scientific Guardrails:** Missing IHC records are NEVER interpreted as absent protein, low RNA never implies absent surface protein, and computational selectivity indicators are NOT clinical toxicology or safety proof.",
        "",
        "## 20-Gene Healthy Tissue & Immune Summary",
        "",
        "| Gene | Non-Lymph >=10 nTPM | Top Non-Lymph Tissue | B-cell Max nTPM | T/NK Max nTPM | IHC Non-Lymph High/Med | Safety Warning |",
        "| --- | ---: | --- | ---: | ---: | --- | --- |",
    ]
    for _, r in out_df.iterrows():
        t_cnt = str(int(r["hpa_non_lymphoid_tissues_ge_10ntpm"])) if pd.notna(r["hpa_non_lymphoid_tissues_ge_10ntpm"]) else "NA"
        b_s = f"{r['hpa_b_cell_max_ntpm']:.1f}" if np.isfinite(r["hpa_b_cell_max_ntpm"]) else "NA"
        t_s = f"{r['hpa_t_nk_cell_max_ntpm']:.1f}" if np.isfinite(r["hpa_t_nk_cell_max_ntpm"]) else "NA"
        ihc_s = str(int(r["hpa_ihc_non_lymphoid_high_med"])) if pd.notna(r["hpa_ihc_non_lymphoid_high_med"]) else "MISSING_TSV"
        md_lines.append(
            f"| `{r['gene_symbol']}` | {t_cnt} | {r['hpa_top_non_lymphoid_tissue']} | {b_s} | {t_s} | {ihc_s} | {r['computational_safety_warnings']} |"
        )
    rep_md = p5_dir / "phase5_hpa_expansion_report.md"
    rep_md.write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    return {
        "expanded_df": out_df,
        "immune_df": imm_sum_df,
        "evidence_csv": str(ev_csv),
        "immune_csv": str(imm_csv),
        "report_md": str(rep_md),
    }
