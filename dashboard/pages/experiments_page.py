"""Section 5 — Experiments: 7-step guided workflow & unified 5-category data upload."""

from __future__ import annotations

import hashlib
import io
import json
import tempfile
from pathlib import Path
from typing import Any

import pandas as pd
import streamlit as st

from dashboard.ui_components import (
    empty_state_panel,
    page_header,
    scientific_disclaimer,
    workflow_timeline,
)
from src.pipeline.phase37.schemas import INPUT_FILE_SCHEMAS
from src.pipeline.phase38.deseq2_adapter import validate_bulk_rnaseq_inputs
from src.pipeline.phase50.cart_and_ingestion import evaluate_cart_with_carryover_controls, validate_phase50_lab_upload
from src.pipeline.phase50.flow_cytometry import fit_mesf_bead_calibration, parse_fcs_file, validate_compensation_matrix
from src.pipeline.phase50.rna_protein_and_washout import classify_washout_durability_outcome

_REPO_ROOT = Path(__file__).resolve().parents[2]
_TPL_DIR = _REPO_ROOT / "reports" / "phase50" / "templates"

_CATEGORIES: dict[str, dict[str, str]] = {
    "Gene expression": {
        "formats": "CSV or TSV (raw integer counts + sample metadata)",
        "purpose": "Check biological replicates, sample matching, and gene-level raw count quality before differential expression.",
    },
    "RT-qPCR": {
        "formats": "CSV (rna_rtqpcr_results.csv)",
        "purpose": "Verify technical replicate consistency (SD <= 0.3 Cq) and sample completeness for target-gene qPCR.",
    },
    "Flow cytometry": {
        "formats": "FCS 2.0/3.0/3.1 (.fcs) or CSV (calibration beads / washout)",
        "purpose": "Inspect cytometer files, validate spillover compensation, fit MESF bead calibration, or check washout durability.",
    },
    "Cell health": {
        "formats": "CSV (cell_health_results.csv)",
        "purpose": "Check cell viability (gate >= 70%), apoptosis fractions, and proliferation ratio versus vehicle control.",
    },
    "CAR-T functional data": {
        "formats": "CSV (cart_carryover_coculture_template.csv)",
        "purpose": "Evaluate donor-replicated CAR-T killing while separating direct toxicity, KO-NEG susceptibility, and drug carryover.",
    },
}


def _header_csv_bytes(columns: tuple[str, ...]) -> bytes:
    return (",".join(columns) + "\n").encode("utf-8")


def _safe_read_table(raw: bytes, filename: str) -> tuple[pd.DataFrame | None, str | None]:
    if not raw:
        return None, "The uploaded file is empty."
    ext = Path(filename).suffix.lower()
    if ext not in {".csv", ".tsv"}:
        return None, f"Unsupported file format '{ext}'. Please upload a CSV or TSV file."
    try:
        sep = "\t" if ext == ".tsv" else ","
        df = pd.read_csv(io.BytesIO(raw), sep=sep)
        if df.empty:
            return None, "The table contains column headers but zero data rows."
        return df, None
    except Exception as exc:
        return None, f"Could not read table: {exc}"


def _check_synthetic_marker(raw: bytes, filename: str, prov_class: str) -> str | None:
    if prov_class != "REAL_EXPERIMENTAL_DATA":
        return None
    head = raw[:4096].decode("latin-1", errors="replace").upper()
    if any(m in filename.upper() for m in ("SYNTHETIC", "MOCK_DATA", "FIXTURE")):
        return "Rejected: synthetic or mock filename cannot be uploaded as real experimental data."
    if any(m in head for m in ("SYNTHETIC TEST FIXTURE", "MOCK_DATA", "NOT EXPERIMENTAL DATA")):
        return "Rejected: synthetic watermark detected inside file contents."
    return None


def _render_template_download(category: str, flow_mode: str = "FCS file") -> None:
    if category == "Gene expression":
        c1, c2 = st.columns(2)
        c1.download_button(
            "Download counts template",
            data=_header_csv_bytes(("gene_symbol", "VEH_rep1", "VEH_rep2", "VEH_rep3", "TRT_rep1", "TRT_rep2", "TRT_rep3")),
            file_name="bulk_rnaseq_counts_template.csv",
            mime="text/csv",
            key="exp_tpl_counts",
        )
        c2.download_button(
            "Download metadata template",
            data=_header_csv_bytes(("sample_id", "condition", "bio_rep_id", "batch", "cell_line", "dose_nM", "time_h")),
            file_name="bulk_rnaseq_metadata_template.csv",
            mime="text/csv",
            key="exp_tpl_meta",
        )
    elif category == "RT-qPCR":
        sc = INPUT_FILE_SCHEMAS["rna_rtqpcr_results"]
        st.download_button("Download RT-qPCR template", data=_header_csv_bytes(sc.mandatory_columns), file_name=sc.filename, mime="text/csv", key="exp_tpl_qpcr")
    elif category == "Cell health":
        sc = INPUT_FILE_SCHEMAS["cell_health_results"]
        st.download_button("Download cell health template", data=_header_csv_bytes(sc.mandatory_columns), file_name=sc.filename, mime="text/csv", key="exp_tpl_ch")
    elif category == "CAR-T functional data":
        fp = _TPL_DIR / "cart_carryover_coculture_template.csv"
        if fp.exists():
            st.download_button("Download CAR-T template", data=fp.read_bytes(), file_name=fp.name, mime="text/csv", key="exp_tpl_cart")
    else:
        name = "calibration_beads_template.csv" if flow_mode == "MESF bead calibration" else ("flow_surface_panel_template.csv" if flow_mode == "Washout surface table" else "fcs_sample_manifest_template.csv")
        fp = _TPL_DIR / name
        if fp.exists():
            st.download_button(f"Download {name}", data=fp.read_bytes(), file_name=fp.name, mime="text/csv", key=f"exp_tpl_{name}")


def _workflow_stages(active_step: int) -> list[dict[str, str]]:
    names = [
        ("Select type", "Choose assay category"),
        ("Upload data", "Attach real file(s)"),
        ("Validate", "Check format & columns"),
        ("Review QC", "Inspect sample checks"),
        ("Run analysis", "Confirm & process"),
        ("Review results", "Read plain summary"),
        ("Export report", "Download JSON / CSV"),
    ]
    out = []
    for i, (t, d) in enumerate(names, start=1):
        if i < active_step:
            out.append({"title": t, "state": "done", "badge": "DONE", "detail": d})
        elif i == active_step:
            out.append({"title": t, "state": "partial", "badge": "ACTIVE", "detail": d})
        else:
            out.append({"title": t, "state": "await", "badge": "PENDING", "detail": d})
    return out


def _render_result_export(result: dict[str, Any], filename: str) -> None:
    st.download_button(
        "Export analysis report (JSON)",
        data=(json.dumps(result, indent=2, default=str) + "\n").encode("utf-8"),
        file_name=filename,
        mime="application/json",
        key=f"exp_dl_{filename}",
    )


def main() -> None:
    page_header(
        "Experiments",
        "Upload laboratory data, verify sample quality, run the right analysis, and export a structured report. No synthetic results are generated.",
    )

    step_slot = st.empty()

    with st.expander("Advanced settings"):
        c_adv1, c_adv2, c_adv3, c_adv4 = st.columns(4)
        prov_class = c_adv1.selectbox("Provenance class", ["REAL_EXPERIMENTAL_DATA", "SYNTHETIC_TEST_FIXTURE"], key="exp_prov")
        max_events = int(c_adv2.number_input("Max FCS events", min_value=1000, max_value=500000, value=50000, step=5000, key="exp_maxev"))
        min_r2 = float(c_adv3.number_input("MESF min R^2", min_value=0.90, max_value=0.999, value=0.98, step=0.005, key="exp_r2"))
        min_ret = float(c_adv4.number_input("Washout retention %", min_value=10.0, max_value=100.0, value=50.0, step=5.0, key="exp_ret"))

    category = st.segmented_control(
        "Experiment type",
        options=list(_CATEGORIES.keys()),
        default="Flow cytometry",
        label_visibility="collapsed",
        key="exp_cat",
    ) or "Flow cytometry"
    info = _CATEGORIES[category]
    st.caption(f"**Supported formats:** {info['formats']}  |  **Used for:** {info['purpose']}")

    flow_mode = "FCS file"
    if category == "Flow cytometry":
        flow_mode = st.radio(
            "Flow assay input",
            ["FCS file", "MESF bead calibration", "Washout surface table"],
            horizontal=True,
            key="exp_flow_mode",
        )

    _render_template_download(category, flow_mode)

    active_step = 2
    valid_ready = False
    qc_summary: dict[str, Any] = {}
    uploaded_payload: dict[str, Any] = {}

    if category == "Gene expression":
        u1, u2 = st.columns(2)
        up_counts = u1.file_uploader("Raw integer counts (CSV/TSV)", type=["csv", "tsv"], key="exp_up_counts")
        up_meta = u2.file_uploader("Sample metadata (CSV/TSV)", type=["csv", "tsv"], key="exp_up_meta")
        if up_counts and up_meta:
            active_step = 3
            bar = st.progress(30, text="Validating uploaded RNA-seq files...")
            raw_c, raw_m = up_counts.getvalue(), up_meta.getvalue()
            syn_err = _check_synthetic_marker(raw_c, up_counts.name, prov_class) or _check_synthetic_marker(raw_m, up_meta.name, prov_class)
            c_df, c_err = _safe_read_table(raw_c, up_counts.name)
            m_df, m_err = _safe_read_table(raw_m, up_meta.name)
            bar.progress(100, text="Validation finished")
            if syn_err or c_err or m_err:
                st.error(syn_err or c_err or m_err)
            elif c_df is not None and m_df is not None:
                st.caption("Preview (first 5 rows of metadata)")
                st.dataframe(m_df.head(5), width="stretch", hide_index=True)
                qc_summary = validate_bulk_rnaseq_inputs(c_df, m_df, filename_hint=up_counts.name)
                if qc_summary.get("valid"):
                    valid_ready = True
                    active_step = 4
                    st.success("Sample metadata and raw count table passed pre-analysis checks.")
                else:
                    st.error("Validation issues detected: " + "; ".join(qc_summary.get("errors", ["Check required columns and biological replicates."])))
                uploaded_payload = {"qc": qc_summary, "counts_sha256": hashlib.sha256(raw_c).hexdigest(), "meta_sha256": hashlib.sha256(raw_m).hexdigest()}
        else:
            empty_state_panel("Waiting for RNA-seq files", "Upload both a raw integer count matrix and matching sample metadata CSV/TSV to begin validation.")

    elif category in {"RT-qPCR", "Cell health"}:
        key_name = "rna_rtqpcr_results" if category == "RT-qPCR" else "cell_health_results"
        schema = INPUT_FILE_SCHEMAS[key_name]
        up = st.file_uploader(f"Upload {schema.filename}", type=["csv", "tsv"], key=f"exp_up_{key_name}")
        if up is not None:
            active_step = 3
            bar = st.progress(40, text=f"Validating {schema.filename}...")
            raw = up.getvalue()
            syn_err = _check_synthetic_marker(raw, up.name, prov_class)
            df, err = _safe_read_table(raw, up.name)
            bar.progress(100, text="Validation finished")
            if syn_err or err:
                st.error(syn_err or err)
            elif df is not None:
                st.caption("Preview (first 10 rows)")
                st.dataframe(df.head(10), width="stretch", hide_index=True)
                missing = [c for c in schema.mandatory_columns if c not in df.columns]
                if missing:
                    st.error(f"Missing required column(s): {', '.join(missing)}. Download the CSV template above to match the exact format.")
                else:
                    valid_ready = True
                    active_step = 4
                    qc_summary = {"file": up.name, "rows": len(df), "sha256": hashlib.sha256(raw).hexdigest(), "missing_values": int(df.isna().sum().sum())}
                    if category == "RT-qPCR" and "sd_cq" in df.columns:
                        sd_vals = pd.to_numeric(df["sd_cq"], errors="coerce")
                        qc_summary["rows_above_sd_0_3"] = int((sd_vals > 0.3).sum())
                    if category == "Cell health" and "annv_neg_7aad_neg_pct" in df.columns:
                        viab = pd.to_numeric(df["annv_neg_7aad_neg_pct"], errors="coerce")
                        qc_summary["rows_below_70pct_viability"] = int((viab < 70.0).sum())
                    st.success("Schema validation passed. Confirm below to run QC summary.")
                    uploaded_payload = {"qc": qc_summary}
        else:
            empty_state_panel(f"Waiting for {category.lower()} CSV", f"Upload `{schema.filename}` using the template above to validate samples and run quality checks.")

    elif category == "Flow cytometry":
        if flow_mode == "FCS file":
            up_fcs = st.file_uploader("Upload flow-cytometry file (.fcs)", type=["fcs"], key="exp_up_fcs")
            if up_fcs is not None:
                active_step = 3
                bar = st.progress(45, text="Inspecting FCS binary header...")
                raw = up_fcs.getvalue()
                chk = validate_phase50_lab_upload(raw, up_fcs.name, "flow", provenance_class=prov_class)
                bar.progress(100, text="Header inspection finished")
                if not chk.get("valid"):
                    st.error(f"File rejected: {chk.get('reason')}")
                else:
                    valid_ready = True
                    active_step = 4
                    qc_summary = chk
                    uploaded_payload = {"raw": raw, "filename": up_fcs.name, "chk": chk}
                    st.success("FCS header verified. Confirm below to parse events and spillover matrix.")
            else:
                empty_state_panel("Waiting for FCS file", "No public post-treatment HDACi B-ALL .fcs datasets exist. Upload a genuine laboratory .fcs file to inspect metadata and channels.")
        elif flow_mode == "MESF bead calibration":
            up_b = st.file_uploader("Upload calibration beads CSV", type=["csv"], key="exp_up_beads")
            if up_b is not None:
                active_step = 3
                raw = up_b.getvalue()
                syn_err = _check_synthetic_marker(raw, up_b.name, prov_class)
                df, err = _safe_read_table(raw, up_b.name)
                if syn_err or err:
                    st.error(syn_err or err)
                elif df is not None:
                    st.dataframe(df.head(10), width="stretch", hide_index=True)
                    if not {"measured_bead_mfi", "certified_mesf_value"}.issubset(df.columns):
                        st.error("Required columns missing: `measured_bead_mfi`, `certified_mesf_value`.")
                    else:
                        valid_ready = True
                        active_step = 4
                        uploaded_payload = {"df": df, "filename": up_b.name}
                        st.success("Bead table ready. Confirm below to run log-log calibration QC.")
            else:
                empty_state_panel("Waiting for calibration beads", "Upload `calibration_beads_template.csv` with at least 3 certified bead populations.")
        else:
            up_w = st.file_uploader("Upload post-washout surface CSV", type=["csv"], key="exp_up_wo")
            if up_w is not None:
                active_step = 3
                raw = up_w.getvalue()
                syn_err = _check_synthetic_marker(raw, up_w.name, prov_class)
                df, err = _safe_read_table(raw, up_w.name)
                if syn_err or err:
                    st.error(syn_err or err)
                elif df is not None:
                    st.dataframe(df.head(10), width="stretch", hide_index=True)
                    valid_ready = True
                    active_step = 4
                    uploaded_payload = {"df": df, "filename": up_w.name}
                    st.success("Washout table loaded. Confirm below to evaluate durability.")
            else:
                empty_state_panel("Waiting for washout measurements", "Upload post-washout surface density measurements (>=24 h drug-free) to test persistence.")

    else:  # CAR-T functional data
        up_cart = st.file_uploader("Upload CAR-T co-culture CSV", type=["csv"], key="exp_up_cart")
        if up_cart is not None:
            active_step = 3
            bar = st.progress(40, text="Validating CAR-T controls & provenance...")
            raw = up_cart.getvalue()
            chk = validate_phase50_lab_upload(raw, up_cart.name, "cart_coculture", provenance_class=prov_class)
            df, err = _safe_read_table(raw, up_cart.name)
            bar.progress(100, text="Validation finished")
            if "REJECTED" in str(chk.get("qc_status")) or err:
                st.error(err or chk.get("reason") or "File rejected.")
            elif df is not None:
                st.dataframe(df.head(10), width="stretch", hide_index=True)
                valid_ready = True
                active_step = 4
                qc_summary = chk
                uploaded_payload = {"df": df, "chk": chk}
                st.success("CAR-T table validated. Confirm below to evaluate carryover-controlled killing.")
        else:
            empty_state_panel("Waiting for CAR-T co-culture data", "Upload donor-replicated cytotoxicity data with UTD, KO-NEG, washout, and carryover controls.")

    if valid_ready:
        st.divider()
        confirm = st.checkbox(
            "I confirm these inputs are genuine and formatted correctly for analysis.",
            key=f"exp_confirm_{category}_{flow_mode}",
        )
        run_btn = st.button("Run analysis", type="primary", disabled=not confirm, key=f"exp_run_{category}_{flow_mode}")
        if confirm and not run_btn:
            active_step = 5
        if run_btn:
            active_step = 7
            pbar = st.progress(25, text="Running analysis...")
            result: dict[str, Any] = {}
            out_name = "experiment_analysis_report.json"

            if category == "Flow cytometry" and flow_mode == "FCS file":
                with tempfile.NamedTemporaryFile(suffix=".fcs", delete=False) as tf:
                    tf.write(uploaded_payload["raw"])
                    tp = Path(tf.name)
                try:
                    parsed = parse_fcs_file(tp, max_events=max_events)
                    pbar.progress(100, text="Analysis complete")
                    c1, c2, c3, c4 = st.columns(4)
                    c1.metric("FCS version", parsed["fcs_version"])
                    c2.metric("Events", f"{parsed['n_events']:,}")
                    c3.metric("Channels", parsed["n_params"])
                    c4.metric("Spillover valid", "Yes" if parsed["spillover_validation"]["valid"] else "No")
                    st.dataframe(parsed["events"].head(15), width="stretch", hide_index=True)
                    result = {k: parsed[k] for k in ("filename", "fcs_version", "n_events", "n_params", "cytometer", "channels", "spillover_validation")}
                    out_name = "fcs_qc_report.json"
                except Exception as exc:
                    pbar.empty()
                    st.error(f"FCS parsing failed: {exc}")
                finally:
                    tp.unlink(missing_ok=True)
            elif category == "Flow cytometry" and flow_mode == "MESF bead calibration":
                bdf = uploaded_payload["df"]
                result = fit_mesf_bead_calibration(bdf["measured_bead_mfi"].tolist(), bdf["certified_mesf_value"].tolist(), min_r2=min_r2)
                pbar.progress(100, text="Analysis complete")
                st.json(result)
                out_name = "mesf_calibration_report.json"
            elif category == "Flow cytometry" and flow_mode == "Washout surface table":
                result = classify_washout_durability_outcome(rna_up_significant=True, post_tx_surface_df=uploaded_payload["df"], min_retention_pct=min_ret)
                pbar.progress(100, text="Analysis complete")
                st.json(result)
                out_name = "washout_durability_report.json"
            elif category == "CAR-T functional data":
                res = evaluate_cart_with_carryover_controls(uploaded_payload["df"])
                pbar.progress(100, text="Analysis complete")
                result = {k: v for k, v in res.items() if k not in ("annotated_rows", "donor_summary")}
                st.json(result)
                if isinstance(res.get("donor_summary"), pd.DataFrame) and not res["donor_summary"].empty:
                    st.dataframe(res["donor_summary"], width="stretch", hide_index=True)
                out_name = "cart_carryover_report.json"
            else:
                result = uploaded_payload.get("qc", qc_summary)
                pbar.progress(100, text="QC summary complete")
                st.json(result)
                out_name = f"{category.lower().replace(' ', '_')}_qc_report.json"

            if result:
                _render_result_export(result, out_name)

    with step_slot.container():
        workflow_timeline(_workflow_stages(active_step))

    with st.expander("Technical details — compensation check & experimental protocol"):
        spill_txt = st.text_area("Check FCS `$SPILLOVER` string directly", value="", placeholder="2,FL1-CD19,FL2-CD22,1.0,0.08,0.0,1.0", key="exp_spill_txt")
        if spill_txt.strip():
            st.json(validate_compensation_matrix(spill_txt))
        prog = _REPO_ROOT / "reports" / "phase50" / "phase50_experimental_program.csv"
        if prog.exists():
            st.markdown("**Pre-registered candidate assay plan**")
            st.dataframe(pd.read_csv(prog), width="stretch", hide_index=True)

    scientific_disclaimer(
        "Missing calibration beads keep flow data as ordinary MFI (never MESF). Synthetic fixtures are blocked when provenance is set to REAL_EXPERIMENTAL_DATA."
    )


main()
