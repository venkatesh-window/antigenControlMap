"""Section 4 — Safety & Evidence: collateral loss, normal-tissue RNA & limitations."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import streamlit as st

from dashboard.ui_components import (
    empty_state_panel,
    glass_panel,
    page_header,
    scientific_chart_container,
    scientific_disclaimer,
)
from src.visualization.phase51_charts import (
    chart_collateral_tradeoff_interactive,
    chart_safety_atlas_10antigens,
)

_REPO_ROOT = Path(__file__).resolve().parents[2]


def main() -> None:
    page_header(
        "Safety & Evidence",
        "Review collateral antigen loss, normal-tissue expression risks, and key scientific limitations. Select a safety lens below to inspect the main finding.",
    )

    view = st.segmented_control(
        "Safety lens",
        options=["Collateral antigen loss", "Normal-tissue risk", "Scientific limitations"],
        default="Collateral antigen loss",
        label_visibility="collapsed",
        key="se_view",
    ) or "Collateral antigen loss"

    if view == "Collateral antigen loss":
        ch = chart_collateral_tradeoff_interactive()
        if ch is not None:
            scientific_chart_container(
                "CD22 RNA gain vs PAX5 B-cell identity shift",
                "Class-I selective HDACi (Entinostat, Romidepsin) largely spare CD19; pan-HDACi carries stronger identity-loss risk in sensitive models.",
                lambda: st.altair_chart(ch, width="stretch"),
            )
        else:
            empty_state_panel("Tradeoff data missing", "phase50_collateral_identity_monitor.csv was not found.", status_badge="MISSING")

        with st.expander("Technical details"):
            fp = _REPO_ROOT / "reports" / "phase50" / "phase50_collateral_identity_monitor.csv"
            if fp.exists():
                st.dataframe(pd.read_csv(fp), width="stretch", hide_index=True)

    elif view == "Normal-tissue risk":
        ch = chart_safety_atlas_10antigens()
        if ch is not None:
            scientific_chart_container(
                "GTEx v8 non-lymphoid RNA breadth (tissues >= 10 TPM, of 51)",
                "RNA breadth indicates potential off-tumor exposure only — not proven clinical toxicity.",
                lambda: st.altair_chart(ch, width="stretch"),
            )
        else:
            empty_state_panel("Safety atlas missing", "phase49_expanded_safety_10antigens.csv was not found.", status_badge="MISSING")

        with st.expander("Technical details"):
            fp = _REPO_ROOT / "reports" / "phase50" / "phase50_four_layer_safety_table.csv"
            if fp.exists():
                st.dataframe(pd.read_csv(fp), width="stretch", hide_index=True)

    else:
        c1, c2 = st.columns(2, gap="medium")
        with c1:
            glass_panel(
                "What computational evidence establishes",
                "<ul>"
                "<li>Reproducible class-I HDACi CD22 RNA increases in NALM6 models.</li>"
                "<li>High heterogeneity across cell lines for panobinostat MS4A1 (KOPN-8 only).</li>"
                "<li>Substantial baseline RNA-to-surface decoupling in GSE302493 AbSeq.</li>"
                "<li>Consistent normal myeloid CD33 expression warranting NO-GO priority risk.</li>"
                "</ul>",
                badge=("COMPLETE", "emerald"),
            )
        with c2:
            glass_panel(
                "What still requires laboratory experiments",
                "<ul>"
                "<li>Post-treatment calibrated surface-antigen density (Quantibrite MESF/ABC).</li>"
                "<li>Durability after at least 24 hours of drug-free washout.</li>"
                "<li>Cytotoxicity, viability, and collateral CD19/PAX5 protein stability.</li>"
                "<li>Donor-replicated CAR-T killing free of direct drug carryover.</li>"
                "</ul>",
                badge=("AWAITING LAB", "amber"),
            )
        scientific_disclaimer(
            "Zero public post-treatment HDACi B-ALL flow cytometry (.fcs/MESF) or CAR-T killing datasets exist today. "
            "No candidate is described as clinically effective or experimentally validated."
        )

    with st.expander("Learn more"):
        st.write(
            "Increasing one antigen is unhelpful if a drug erases another target (such as CD19) or activates toxic off-tumor programs. "
            "This view separates RNA-level normal-tissue breadth, collateral B-cell identity shifts, and unresolved clinical safety gaps."
        )


main()
