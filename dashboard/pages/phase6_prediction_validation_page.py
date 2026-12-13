"""Phase 6 CellGemma Prediction Validation against independent B-ALL cohorts."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase6_views import (
    load_phase6_csv,
    render_p6_csv_download,
    render_phase6_status_banner,
)

st.title("Phase 6: CellGemma Prediction Validation Against B-ALL Data")
st.caption("Compares genuinely executed CellGemma predictions with independent B-ALL cohorts; omits correlation when unexecuted.")

render_phase6_status_banner()
vdf, err = load_phase6_csv("phase6_prediction_validation.csv")
if err:
    st.warning(err)
elif vdf is not None:
    st.dataframe(vdf, use_container_width=True)
    render_p6_csv_download(vdf, "phase6_prediction_validation.csv")
    if (vdf["evaluation_status"] == "not_executed").all():
        st.info("All 5 benchmark pairings remain `not_executed` (`Spearman r`, `MAE`, `RMSE` = `NaN`) because CellGemma GPU inference has not been run yet. Run `notebooks/phase6_colab.ipynb` on a T4 GPU to populate genuine cross-context comparisons.")
