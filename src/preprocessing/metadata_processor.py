"""Sample metadata standardization preserving donor, treatment, time point, and replicate info."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import pandas as pd

from src.data.geo_downloader import parse_gsm_brief_soft


STANDARD_METADATA_COLUMNS = [
    "sample_id",
    "dataset_accession",
    "donor_or_patient",
    "cell_type_or_line",
    "cancer_type",
    "treatment",
    "time_point",
    "perturbation_target",
    "perturbation_type",
    "replicate_id",
    "response_group",
    "measurement_type",
]


def parse_gse191007_sample_labels(sample_columns: list[str], gsm_brief_path: Path | None = None) -> pd.DataFrame:
    """Parse cell line, sgRNA perturbation, and replicate metadata for GSE191007 RNA-seq columns."""
    gsm_records = parse_gsm_brief_soft(gsm_brief_path) if gsm_brief_path and gsm_brief_path.exists() else []
    gsm_by_title = {r.get("title", "").strip(): r for r in gsm_records if r.get("title")}

    rows: list[dict[str, Any]] = []
    for col in sample_columns:
        parts = col.split("_")
        # Example pattern: Reh_ROSA_rep1 or NALM6-B11_rep1 or 697_sgNUDT21_1
        upper = col.upper()
        cell_line = None
        for known in ("NALM6", "REH", "697", "HG3", "TMD8"):
            if known in upper:
                cell_line = "Reh" if known == "REH" else known
                break

        if "ROSA" in upper or "CONTROL" in upper or "B11" in upper:
            pert_target = "ROSA26 (control)"
            pert_type = "control_sgRNA"
            treatment = "sgROSA_control"
        elif "NUDT21" in upper or "C8" in upper or "C9" in upper:
            pert_target = "NUDT21"
            pert_type = "CRISPR_KO"
            treatment = "sgNUDT21"
        elif "ZNF143" in upper or "B5" in upper or "B6" in upper:
            pert_target = "ZNF143"
            pert_type = "CRISPR_KO"
            treatment = "sgZNF143"
        else:
            pert_target = None
            pert_type = None
            treatment = parts[1] if len(parts) > 1 else None

        cancer_type = (
            "BCP-ALL"
            if cell_line in {"Reh", "NALM6", "697"}
            else ("CLL" if cell_line == "HG3" else ("B-cell lymphoma" if cell_line == "TMD8" else None))
        )
        rep_match = re.search(r"(?:rep|r)?(\d+)$", col, re.IGNORECASE)
        gsm_info = gsm_by_title.get(col, {})

        rows.append(
            {
                "sample_id": col,
                "gsm_id": gsm_info.get("gsm_id"),
                "dataset_accession": "GSE191007",
                "donor_or_patient": cell_line,
                "cell_type_or_line": cell_line,
                "cancer_type": cancer_type,
                "treatment": treatment,
                "time_point": None,
                "perturbation_target": pert_target,
                "perturbation_type": pert_type,
                "replicate_id": rep_match.group(1) if rep_match else col,
                "response_group": pert_type,
                "measurement_type": "Bulk RNA-seq raw counts",
            }
        )
    return pd.DataFrame(rows)


def parse_gse153670_metadata(sample_columns: list[str], gsm_brief_path: Path | None = None) -> pd.DataFrame:
    """Align GSE153670 pre-CART19 clinical trial patient metadata (CR vs NR) from GSM SOFT."""
    gsm_records = parse_gsm_brief_soft(gsm_brief_path) if gsm_brief_path and gsm_brief_path.exists() else []
    gsm_lookup: dict[str, dict[str, Any]] = {}
    for rec in gsm_records:
        title = rec.get("title", "").strip()
        if title:
            gsm_lookup[title] = rec
        gsm_id = rec.get("gsm_id", "").strip()
        if gsm_id:
            gsm_lookup[gsm_id] = rec

    rows: list[dict[str, Any]] = []
    for col in sample_columns:
        rec = gsm_lookup.get(col)
        if rec is None:
            # Fuzzy prefix match when matrix column omits suffix or prefix
            rec = next(
                (r for r in gsm_records if col in r.get("title", "") or r.get("title", "") in col),
                {},
            )
        chars_text = " | ".join(rec.get("characteristics", []))
        title_text = rec.get("title", col)
        combined = f"{col} {title_text} {chars_text}".upper()

        response = None
        if re.search(r"\bCR\b|COMPLETE RESPONSE|RESPONDER", combined) and "NON" not in combined and "NO RESPONSE" not in combined:
            response = "CR"
        elif re.search(r"\bNR\b|NO RESPONSE|NON-?RESPONDER", combined):
            response = "NR"

        rows.append(
            {
                "sample_id": col,
                "gsm_id": rec.get("gsm_id"),
                "dataset_accession": "GSE153670",
                "donor_or_patient": col,
                "cell_type_or_line": "Bone marrow pre-CART19 sample",
                "cancer_type": "B-ALL",
                "treatment": "Pre-tisagenlecleucel (ENSIGN/ELIANA)",
                "time_point": "Pre-infusion",
                "perturbation_target": None,
                "perturbation_type": None,
                "replicate_id": col,
                "response_group": response,
                "measurement_type": "Bulk RNA-seq count matrix",
                "raw_characteristics": chars_text or None,
            }
        )
    return pd.DataFrame(rows)


def parse_gse255306_metadata(sample_names: list[str], gsm_brief_path: Path | None = None) -> pd.DataFrame:
    """Standardize parental vs. CD19-immunotoxin-resistant REH B-ALL metadata for GSE255306."""
    gsm_records = parse_gsm_brief_soft(gsm_brief_path) if gsm_brief_path and gsm_brief_path.exists() else []
    rows: list[dict[str, Any]] = []
    for idx, name in enumerate(sample_names):
        upper = name.upper()
        gsm_rec = gsm_records[idx] if idx < len(gsm_records) else {}
        combined = f"{upper} {gsm_rec.get('title', '').upper()} {' '.join(gsm_rec.get('characteristics', [])).upper()}"
        if "RESIST" in combined or "CD19LOW" in combined or "TREAT" in combined:
            state = "resistant_CD19low_CD22low"
        elif "PARENT" in combined or "WT" in combined or "CTRL" in combined or "CONTROL" in combined:
            state = "parental_CD19high"
        else:
            state = None

        rows.append(
            {
                "sample_id": name,
                "gsm_id": gsm_rec.get("gsm_id"),
                "dataset_accession": "GSE255306",
                "donor_or_patient": "REH",
                "cell_type_or_line": "REH (B-ALL)",
                "cancer_type": "B-ALL",
                "treatment": "Chronic anti-CD19 immunotoxin" if state == "resistant_CD19low_CD22low" else "Parental untreated",
                "time_point": "Post-selection" if state == "resistant_CD19low_CD22low" else "Baseline",
                "perturbation_target": "CD19-immunotoxin selection",
                "perturbation_type": "Drug/immunotoxin adaptive resistance",
                "replicate_id": name,
                "response_group": state,
                "measurement_type": "Bulk RNA-seq",
            }
        )
    return pd.DataFrame(rows)


def build_depmap_hematologic_metadata(model_df: pd.DataFrame) -> pd.DataFrame:
    """Filter and standardize DepMap Model.csv annotations highlighting B-cell malignancies."""
    df = model_df.copy()
    lineage_col = next((c for c in df.columns if c.lower() in {"oncotreelineage", "lineage"}), None)
    subtype_col = next((c for c in df.columns if c.lower() in {"oncotreesubtype", "oncotreeprimarydisease", "disease"}), None)
    id_col = next((c for c in df.columns if c.lower() in {"modelid", "depmap_id"}), df.columns[0])
    name_col = next((c for c in df.columns if c.lower() in {"celllinename", "strippedcelllinename", "name"}), None)

    out = pd.DataFrame(
        {
            "sample_id": df[id_col].astype(str),
            "cell_line_name": df[name_col].astype(str) if name_col else df[id_col].astype(str),
            "oncotree_lineage": df[lineage_col].astype(str) if lineage_col else pd.NA,
            "oncotree_subtype": df[subtype_col].astype(str) if subtype_col else pd.NA,
        }
    )
    if "OncotreePrimaryDisease" in df.columns:
        out["primary_disease"] = df["OncotreePrimaryDisease"].astype(str)
    else:
        out["primary_disease"] = out["oncotree_subtype"]

    out["is_lymphoid_lineage"] = out["oncotree_lineage"].astype(str).str.contains("Lymphoid", case=False, na=False)
    out["is_b_all_or_b_lymphoma"] = (
        out["primary_disease"].astype(str).str.contains("B-Lymphoblastic|B-Cell|Burkitt|Diffuse Large B|Chronic Lymphocytic|Mantle Cell|Follicular", case=False, na=False)
        | out["oncotree_subtype"].astype(str).str.contains("B-Lymphoblastic|B-ALL|BALL|Diffuse Large B|Burkitt|CLL", case=False, na=False)
    )
    return out
