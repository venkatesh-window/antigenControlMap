"""Phase 51 Experimental Validation Studio: interactive FCS flow, MESF, washout & CAR-T workbench."""

from __future__ import annotations

import io
import tempfile
from pathlib import Path

import pandas as pd
import streamlit as st

from dashboard.ui_components import (
    animated_section_header,
    empty_state_panel,
    interactive_data_table,
    research_module_header,
    scientific_disclaimer,
)
from src.pipeline.phase50.cart_and_ingestion import evaluate_cart_with_carryover_controls, validate_phase50_lab_upload
from src.pipeline.phase50.flow_cytometry import (
    fit_mesf_bead_calibration,
    parse_fcs_file,
    validate_compensation_matrix,
)
from src.pipeline.phase50.rna_protein_and_washout import classify_washout_durability_outcome


def main() -> None:
    research_module_header(
        "PHASE 50 EXPERIMENTAL WORKBENCH",
        "Flow Cytometry, MESF Calibration, Washout & CAR-T Studio",
        "Interactive laboratory workbench powered directly by src/pipeline/phase50/. "
        "Zero fabricated fluorescence, washout, or CAR-T killing values are rendered.",
        badges=[
            ("FCS 2.0/3.0/3.1 PARSER", "cyan"),
            ("AWAITING_REAL_EXPERIMENTAL_DATA", "amber"),
            ("ZERO CODE EXECUTION", "emerald"),
        ],
    )
    scientific_disclaimer(
        "Upload only real laboratory CSV/TSV/FCS files. Synthetic fixtures are automatically rejected "
        "when provenance is set to REAL_EXPERIMENTAL_DATA. Missing calibration beads keep values as ordinary MFI."
    )

    tabs = st.tabs([
        "1. FCS Upload & Inspector",
        "2. Compensation & Gating",
        "3. MESF Bead Calibration",
        "4. Washout Durability",
        "5. CAR-T & Carryover Studio",
        "6. Templates & Protocol",
    ])

    with tabs[0]:
        animated_section_header("BINARY FCS ENGINE", "Upload & Inspect `.fcs` Files", "Parses HEADER, TEXT metadata, `$SPILLOVER`, and DATA segments locally in pure Python.")
        up_fcs = st.file_uploader("Upload real `.fcs` file (2.0 / 3.0 / 3.1)", type=["fcs"], key="p51_fcs_up")
        if up_fcs is None:
            empty_state_panel(
                "No FCS file uploaded yet",
                "Attach a genuine laboratory flow-cytometry `.fcs` file to inspect cytometer metadata, channels, spillover matrix validation, and event counts.",
            )
        else:
            raw = up_fcs.getvalue()
            chk = validate_phase50_lab_upload(raw, up_fcs.name, "flow", provenance_class="REAL_EXPERIMENTAL_DATA")
            if not chk.get("valid"):
                st.error(f"FCS validation rejected: {chk.get('reason')}")
            else:
                with tempfile.NamedTemporaryFile(suffix=".fcs", delete=False) as tf:
                    tf.write(raw)
                    tf_path = Path(tf.name)
                try:
                    parsed = parse_fcs_file(tf_path, max_events=50000)
                    c1, c2, c3, c4 = st.columns(4)
                    c1.metric("FCS Version", parsed["fcs_version"])
                    c2.metric("Events", f"{parsed['n_events']:,}")
                    c3.metric("Channels", parsed["n_params"])
                    c4.metric("Spillover Valid", "YES" if parsed["spillover_validation"]["valid"] else "NO")
                    st.json({k: parsed[k] for k in ("filename", "cytometer", "date", "datatype", "channels", "spillover_validation")})
                    st.dataframe(parsed["events"].head(20), width="stretch", hide_index=True)
                except Exception as exc:
                    st.error(f"FCS parsing error: {exc}")
                finally:
                    tf_path.unlink(missing_ok=True)

    with tabs[1]:
        animated_section_header("COMPENSATION QC", "Spillover Matrix Validator", "Verifies square shape, finite entries, diagonal ~1.0, and invertibility (`cond < 1e4`).")
        spill_in = st.text_area(
            "Paste FCS `$SPILLOVER` string (optional dry check)",
            value="",
            placeholder="Example format: 2,FL1-CD19,FL2-CD22,1.0,0.08,0.0,1.0",
            key="p51_spill_txt",
        )
        if not spill_in.strip():
            empty_state_panel(
                "No compensation matrix entered",
                "Paste a real cytometer spillover string above or upload an `.fcs` file containing `$SPILLOVER` to validate invertibility and conditioning.",
                status_badge="COMPENSATION CHECK",
            )
        else:
            res = validate_compensation_matrix(spill_in)
            st.json(res)

    with tabs[2]:
        animated_section_header("QUANTIBRITE / MESF", "Bead Calibration Regression (`R^2 >= 0.98`)", "Converts background-subtracted MFI into calibrated surface-antigen density only when bead QC passes.")
        bead_up = st.file_uploader("Upload `calibration_beads_template.csv`", type=["csv"], key="p51_bead_up")
        if bead_up is None:
            empty_state_panel(
                "No calibration bead table uploaded",
                "Download `calibration_beads_template.csv` in Tab 6, populate >=3 certified Quantibrite/MESF bead populations, and upload here for log-log QC.",
                status_badge="CALIBRATION PENDING",
            )
        else:
            bdf = pd.read_csv(io.BytesIO(bead_up.getvalue()))
            if {"measured_bead_mfi", "certified_mesf_value"}.issubset(bdf.columns):
                cal = fit_mesf_bead_calibration(bdf["measured_bead_mfi"].tolist(), bdf["certified_mesf_value"].tolist())
                st.json(cal)
            else:
                st.error("Required columns missing: `measured_bead_mfi`, `certified_mesf_value`.")

    with tabs[3]:
        animated_section_header("WASHOUT DURABILITY", "5-Class Post-Washout Persistence Classifier", "Requires >=24 h drug-free washout, viability >=70%, MESF log2FC >= +0.585, and >=50% gain retention.")
        wo_up = st.file_uploader("Upload post-washout surface CSV", type=["csv"], key="p51_wo_up")
        if wo_up is None:
            empty_state_panel(
                "No post-washout surface measurements uploaded",
                "Current classification across all candidates remains TRANSIENT_RNA_INDUCTION / INCONCLUSIVE until real post-washout MESF flow data are uploaded.",
            )
        else:
            wdf = pd.read_csv(io.BytesIO(wo_up.getvalue()))
            st.json(classify_washout_durability_outcome(rna_up_significant=True, post_tx_surface_df=wdf))

    with tabs[4]:
        animated_section_header("FUNCTIONAL KILLING", "4-Factor Carryover-Controlled CAR-T Analysis", "Separates target-antigen gain, direct drug toxicity, KO-NEG susceptibility, and conditioned-supernatant carryover.")
        cart_up = st.file_uploader("Upload `cart_carryover_coculture_template.csv`", type=["csv"], key="p51_cart_up")
        if cart_up is None:
            empty_state_panel(
                "No CAR-T co-culture cytotoxicity table uploaded",
                "Zero CAR-T efficacy results are simulated or displayed. Upload donor-replicated cytotoxicity data with UTD, KO-NEG, CAR-T-only, washout, and carryover controls.",
            )
        else:
            raw = cart_up.getvalue()
            chk = validate_phase50_lab_upload(raw, cart_up.name, "cart_coculture")
            if not chk.get("valid") and "REJECTED" in str(chk.get("qc_status")):
                st.error(chk.get("reason"))
            else:
                cdf = pd.read_csv(io.BytesIO(raw))
                res = evaluate_cart_with_carryover_controls(cdf)
                st.json({k: v for k, v in res.items() if k not in ("annotated_rows", "donor_summary")})
                if isinstance(res.get("donor_summary"), pd.DataFrame) and not res["donor_summary"].empty:
                    st.dataframe(res["donor_summary"], width="stretch", hide_index=True)

    with tabs[5]:
        animated_section_header("LABORATORY HANDOFF", "Empty Validated Templates & Executable Protocol", "Download ready-to-fill CSV templates with strict schemas and zero fake values.")
        tpl_dir = Path("reports/phase50/templates")
        if tpl_dir.exists():
            cols = st.columns(2, gap="medium")
            for i, fp in enumerate(sorted(tpl_dir.glob("*.csv"))):
                with cols[i % 2]:
                    st.download_button(f"Download {fp.name}", data=fp.read_bytes(), file_name=fp.name, mime="text/csv", key=f"p51_tpl_{fp.name}")
        p50_prog = Path("reports/phase50/phase50_experimental_program.csv")
        if p50_prog.exists():
            interactive_data_table(pd.read_csv(p50_prog), key="p51_prog", export_name="phase50_experimental_program.csv", search_label="Filter candidate assay plan")


main()
