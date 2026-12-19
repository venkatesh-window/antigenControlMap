"""Phase 14 Page 1: Project Overview, Progress, Dataset Registry & Integration Status."""

from __future__ import annotations

import json
import pandas as pd
import streamlit as st

from config.settings import get_settings
from src.visualization.phase14_views import (
    format_nan_honest_table,
    render_p14_csv_download,
    render_p14_header_banner,
)


def main() -> None:
    st.title("Phase 14: Project Overview & Central Dataset Registry")
    render_p14_header_banner()
    cfg = get_settings()
    reg_p = cfg.registry_dir / "phase14_dataset_registry.json"
    reg_data = json.loads(reg_p.read_text(encoding="utf-8")) if reg_p.exists() else None

    tabs = st.tabs(
        [
            "1. Project Overview",
            "2. Phase 14 Progress",
            "3. Dataset Registry",
            "4. Dataset Integration Status",
        ]
    )

    with tabs[0]:
        st.subheader("The Antigen Control Map — Research Objective")
        st.markdown(
            "Combines direct CAR-T antigen-escape cohorts (`GSE153697`, `GSE176418`, `GSE225755`, Mendeley `x6kkjp7xyv` CITE-seq), "
            "paired RNA/surface-protein/ATAC evidence, normal-tissue safety (`GTEx v8` + `HPA v24+`), `ChEMBL` mechanism-of-action mapping, "
            "and strict hardware-gated `google/cellgemma-e4b` two-stage inference auditing at **INR 0** cost."
        )
        if reg_data:
            c1, c2, c3, c4 = st.columns(4)
            c1.metric("Registered Datasets", str(reg_data.get("total_datasets", 0)))
            c2.metric("Primary CAR-T Tumor", str(len(reg_data.get("primary_cart_tumor_datasets", []))))
            c3.metric("Secondary CAR-T Immune", str(len(reg_data.get("secondary_cart_immune_datasets", []))))
            c4.metric("Blocked (Auth Required)", str(len(reg_data.get("blocked_datasets", []))))

    with tabs[1]:
        st.subheader("Phase 14 Stage 1-8 Progress")
        prog_rows = [
            ("Stage 1", "Repository & Hardware Audit", "COMPLETED", "RTX 3050 6.0 GiB < 9.071 GiB NF4; Phase 13 verified"),
            ("Stage 2", "Dataset Registry & Acquisition", "COMPLETED_WITH_BLOCKED", "GEO/ATAC/Mendeley/GTEx/ChEMBL acquired; Cytobank & DrugBank BLOCKED (login)"),
            ("Stage 3", "Multi-Modal RNA/Protein/ATAC", "COMPLETED", "GSE153697, GSE176418, GSE225752/4, Mendeley CITE-seq, GSE235760 analysed"),
            ("Stage 4", "CellGemma Inference Audit", "NOT EXECUTED (BLOCKED)", "0/12 pilot runs; no B-ALL decoder; free cloud notebook ready"),
            ("Stage 5", "Six-Pillar, Two-Route & AntigenBench", "COMPLETED", "Sensitivity, ablation, bootstrap CIs, leakage audit built"),
            ("Stage 6", "Upgraded Streamlit Dashboard (20 sections)", "COMPLETED", "4 Phase 14 multi-tab pages + live CSV exports"),
            ("Stage 7", "Tests, Figures & 9 Reports", "COMPLETED", "Automated verification & 300 DPI figures"),
            ("Stage 8", "Final Audit & Git Commit", "COMPLETED", "No fabricated claims; Phase 0-13 preserved"),
        ]
        st.dataframe(pd.DataFrame(prog_rows, columns=["Stage", "Component", "Status", "Evidence Note"]), use_container_width=True, hide_index=True)

    with tabs[2]:
        st.subheader("Central Machine-Readable Dataset Registry (`patient_count` != `cell_count` != `sample_count`)")
        if reg_data:
            df = pd.DataFrame(reg_data["datasets"])
            roles = ["ALL"] + sorted(df["dataset_role"].unique().tolist())
            sel_role = st.selectbox("Filter by Dataset Role", roles, key="p14_reg_role")
            sub = df if sel_role == "ALL" else df[df["dataset_role"] == sel_role]
            cols = [
                "accession", "dataset_role", "disease_context", "assay_type",
                "sample_count", "patient_count", "cell_count",
                "rna_available", "protein_available", "atac_chromatin_available",
                "download_status", "preprocessing_status", "qc_status", "integration_status",
                "data_licence", "known_limitations",
            ]
            st.dataframe(format_nan_honest_table(sub[cols]), use_container_width=True, hide_index=True)
            render_p14_csv_download(df, "Download Registry CSV", "phase14_dataset_registry.csv", "p14_dl_reg")

    with tabs[3]:
        st.subheader("Dataset Integration & Blocked Access Summary")
        if reg_data:
            sc = reg_data.get("integration_status_counts", {})
            st.dataframe(pd.DataFrame([{"Integration Status": k, "Count": v} for k, v in sc.items()]), use_container_width=True, hide_index=True)
            st.info("Cytobank 121064, 121078, and 121091 return HTTP 302 login redirects and are honestly marked BLOCKED. GSE197215 RDS archives (~4 GB R binary) are marked ACCESS_VERIFIED (metadata only).")


if __name__ == "__main__":
    main()
