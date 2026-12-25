"""Isolated, memory-safe baseline preprocessing for GSE302493 BD Rhapsody WTA + AbSeq.

Produces strictly baseline, unperturbed PDX surface-vs-RNA concordance tables for the
two paired PDLTC-CR mouse libraries (GSM9104967 / M72 and GSM9104969 / M73; n=1 human donor).
Never modifies Phase 0-29 tables and never represents baseline PDX abundance as
post-treatment antigen restoration.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

PANEL_GENE_ORDER: tuple[str, ...] = ("CD19", "CD22", "CD33", "CD38", "CD81", "CD44")
ABSENT_PANEL_GENES: tuple[str, ...] = ("MS4A1", "CD276", "CD79A", "CD72", "GPNMB")

SAMPLE_ARCHIVES: tuple[dict[str, str], ...] = (
    {
        "gsm": "GSM9104967",
        "sample_label": "ALL-CR-72",
        "mouse_id": "M72",
        "donor_pdx": "PDLTC-CR",
        "filename": "GSM9104967_ALL-CR-72_RSEC_MolsPerCell.csv.gz",
    },
    {
        "gsm": "GSM9104969",
        "sample_label": "ALL-CR-73",
        "mouse_id": "M73",
        "donor_pdx": "PDLTC-CR",
        "filename": "GSM9104969_ALL-CR-73_RSEC_MolsPerCell.csv.gz",
    },
)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _parse_single_rsec(gz_path: Path, meta: dict[str, str]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Stream one BD Rhapsody RSEC CSV.GZ using constant memory beyond panel vectors."""
    pabo_indices: list[int] = []
    panel_ab_cols: list[tuple[int, str, str]] = []  # (col_idx, gene_symbol, full_epitope_col)
    rna_indices: list[int] = []
    panel_rna_idx: dict[str, int] = {}

    header: list[str] = []
    comment_lines: list[str] = []
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("#"):
                comment_lines.append(line.strip())
                continue
            header = next(csv.reader([line]))
            break

        if not header:
            raise ValueError(f"No header found in {gz_path}")

        for idx, col in enumerate(header):
            if idx == 0:
                continue  # Cell_Index
            if col.endswith("|pAbO"):
                pabo_indices.append(idx)
                parts = col.split("|")
                gene_sym = parts[1].strip().upper() if len(parts) >= 2 else ""
                if gene_sym in PANEL_GENE_ORDER:
                    panel_ab_cols.append((idx, gene_sym, col))
            elif not col.startswith("SampleTag") and not col.startswith("ClonTracer"):
                rna_indices.append(idx)
                c_up = col.strip().upper()
                if c_up in PANEL_GENE_ORDER:
                    panel_rna_idx[c_up] = idx

        pabo_idx_arr = np.asarray(pabo_indices, dtype=np.int32)
        pabo_pos_map = {col_i: pos for pos, col_i in enumerate(pabo_indices)}
        panel_ab_pos = [(pabo_pos_map[col_i], gene, full) for col_i, gene, full in panel_ab_cols]
        rna_idx_arr = np.asarray(rna_indices, dtype=np.int32)

        n_pabo = len(pabo_indices)
        ab_clr_store: dict[str, list[float]] = {full: [] for _, _, full in panel_ab_cols}
        ab_raw_store: dict[str, list[int]] = {full: [] for _, _, full in panel_ab_cols}
        rna_log1p_store: dict[str, list[float]] = {g: [] for g in panel_rna_idx}
        rna_raw_store: dict[str, list[int]] = {g: [] for g in panel_rna_idx}
        total_umi_list: list[int] = []
        n_cells = 0

    pabo_pos_0 = pabo_idx_arr - 1
    rna_pos_0 = rna_idx_arr - 1
    expected_n = len(header) - 1
    with gzip.open(gz_path, "rb") as fh:
        for raw_b in fh:
            if not raw_b.startswith(b"#"):
                break  # skip header line
        for raw_b in fh:
            if not raw_b.strip():
                continue
            comma = raw_b.find(b",")
            if comma < 0:
                continue
            vals = np.fromstring(raw_b[comma + 1 :].decode("ascii"), dtype=np.float32, sep=",")
            if vals.size != expected_n:
                continue
            p_vals = vals[pabo_pos_0]
            log_p = np.log1p(p_vals)
            clr_mean = float(log_p.mean()) if n_pabo > 0 else 0.0
            for pos, _gene, full in panel_ab_pos:
                ab_clr_store[full].append(float(log_p[pos] - clr_mean))
                ab_raw_store[full].append(int(p_vals[pos]))

            tot_umi = float(vals[rna_pos_0].sum())
            total_umi_list.append(int(tot_umi))
            scale = (10000.0 / tot_umi) if tot_umi > 0.0 else 0.0
            for gene, col_i in panel_rna_idx.items():
                rv = float(vals[col_i - 1])
                rna_raw_store[gene].append(int(rv))
                rna_log1p_store[gene].append(float(np.log1p(rv * scale)))
            n_cells += 1

    rows: list[dict[str, Any]] = []
    for _pos, gene, full in panel_ab_pos:
        ab_clr = np.asarray(ab_clr_store[full], dtype=np.float64)
        ab_raw = np.asarray(ab_raw_store[full], dtype=np.int64)
        has_rna = gene in rna_log1p_store
        rna_arr = np.asarray(rna_log1p_store[gene], dtype=np.float64) if has_rna else None
        rna_raw = np.asarray(rna_raw_store[gene], dtype=np.int64) if has_rna else None

        rho = float("nan")
        pval = float("nan")
        if rna_arr is not None and np.std(rna_arr) > 0 and np.std(ab_clr) > 0:
            sp = spearmanr(rna_arr, ab_clr)
            rho = float(sp.statistic)
            pval = float(sp.pvalue)

        rows.append(
            {
                "dataset_id": "GSE302493",
                "gsm_accession": meta["gsm"],
                "sample_label": meta["sample_label"],
                "mouse_id": meta["mouse_id"],
                "donor_pdx": meta["donor_pdx"],
                "n_human_donors": 1,
                "n_cells": n_cells,
                "gene_symbol": gene,
                "abseq_epitope_col": full,
                "n_pabo_tags_in_clr": n_pabo,
                "abseq_clr_mean": round(float(ab_clr.mean()), 4),
                "abseq_clr_median": round(float(np.median(ab_clr)), 4),
                "abseq_pct_nonzero": round(float((ab_raw > 0).mean() * 100.0), 2),
                "rna_present_in_wta": has_rna,
                "rna_log1p_cp10k_mean": round(float(rna_arr.mean()), 4) if rna_arr is not None else float("nan"),
                "rna_pct_nonzero": round(float((rna_raw > 0).mean() * 100.0), 2) if rna_raw is not None else float("nan"),
                "single_cell_spearman_rho": round(rho, 4) if np.isfinite(rho) else float("nan"),
                "single_cell_spearman_p": float(f"{pval:.3e}") if np.isfinite(pval) else float("nan"),
                "modality_platform": "bd_rhapsody_citeseq_abseq_clr_baseline_pdx",
                "treatment_condition": "UNPERTURBED_BASELINE_PDX",
                "is_post_treatment_restoration_assay": False,
                "post_treatment_surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
                "source_file": f"data/raw/geo/phase6/{meta['filename']}",
            }
        )

    sample_meta = {
        **meta,
        "bytes": gz_path.stat().st_size,
        "sha256": _sha256(gz_path),
        "n_cells": n_cells,
        "n_header_cols": len(header),
        "n_pabo_tags": n_pabo,
        "n_wta_mrna_cols": len(rna_indices),
        "median_mrna_umi_per_cell": round(float(np.median(total_umi_list)), 1) if total_umi_list else 0.0,
        "panel_rna_genes_found": sorted(panel_rna_idx.keys()),
        "panel_abseq_epitopes_found": [full for _, _, full in panel_ab_pos],
    }
    return rows, sample_meta


def run_gse302493_baseline_prep(raw_dir: Path, out_dir: Path) -> dict[str, Any]:
    """Process GSM9104967 and GSM9104969 into isolated Phase 34 baseline outputs."""
    out_dir.mkdir(parents=True, exist_ok=True)
    all_rows: list[dict[str, Any]] = []
    samples_meta: list[dict[str, Any]] = []

    for meta in SAMPLE_ARCHIVES:
        gz_path = raw_dir / meta["filename"]
        if not gz_path.exists():
            raise FileNotFoundError(f"Missing required GSE302493 RSEC matrix: {gz_path}")
        rows, smeta = _parse_single_rsec(gz_path, meta)
        all_rows.extend(rows)
        samples_meta.append(smeta)

    bulk_path = raw_dir / "GSE302493_Matrix_all_samples.csv.gz"
    bulk_info: dict[str, Any] = {"present": bulk_path.exists()}
    if bulk_path.exists():
        with gzip.open(bulk_path, "rt", encoding="utf-8", errors="ignore") as fh:
            hdr = fh.readline().strip().split(";")
            n_bulk_rows = sum(1 for _ in fh)
        bulk_info.update({
            "bytes": bulk_path.stat().st_size,
            "sha256": _sha256(bulk_path),
            "n_semicolon_cols": len(hdr),
            "n_gene_rows": n_bulk_rows,
            "sample_cols": hdr[-6:],
            "note": "Sorted CD44-neg vs CD44-pos PDLTC-CR bulk RNA-seq (mice #60/#62/#63); baseline hierarchy, not drug perturbation.",
        })

    df_out = pd.DataFrame(all_rows)
    csv_path = out_dir / "gse302493_baseline_abseq_rna_concordance.csv"
    df_out.to_csv(csv_path, index=False)

    summary = {
        "phase": "phase34",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "dataset_id": "GSE302493",
        "disease_context": "Adult BCP-ALL PDX (PDLTC-CR, 1 human donor, 2 NSG mice M72/M73)",
        "is_post_treatment_restoration_assay": False,
        "post_treatment_surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
        "absent_panel_abseq_genes": list(ABSENT_PANEL_GENES),
        "samples": samples_meta,
        "bulk_cd44_sorted_matrix": bulk_info,
        "output_csv": {
            "path": "reports/phase34/gse302493_baseline_abseq_rna_concordance.csv",
            "rows": int(len(df_out)),
            "bytes": csv_path.stat().st_size,
            "sha256": _sha256(csv_path),
        },
        "caveat": (
            "Strictly unperturbed baseline PDX surface-vs-RNA concordance (n=1 human donor across 2 mice). "
            "Cells are NOT independent biological replicates. Excluded from Phase 29 scoring."
        ),
    }
    json_path = out_dir / "gse302493_baseline_summary.json"
    json_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    project_root = Path(__file__).resolve().parents[3]
    res = run_gse302493_baseline_prep(
        project_root / "data/raw/geo/phase6",
        project_root / "reports/phase34",
    )
    print(json.dumps({"rows": res["output_csv"]["rows"], "samples": [(s["gsm"], s["n_cells"]) for s in res["samples"]]}, indent=2))
