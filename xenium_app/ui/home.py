"""Landing page (choice of profile) and the page for users who prefer code."""
from __future__ import annotations

import json
from pathlib import Path

import streamlit as st

from xenium_pipeline.params import PipelineParams, SampleSpec

from . import state

REPO_ROOT = Path(__file__).resolve().parents[2]
NOTEBOOK = REPO_ROOT / "notebooks" / "xenium_analysis.ipynb"


def render_profile_choice() -> None:
    st.title("Xenium analysis")
    st.markdown("Analysis of **10x Xenium** spatial transcriptomics data: quality control, cell types, spatial "
                "maps, neighbourhood, niches and spatially variable genes.\n\n**How do you want to work?**")
    c1, c2 = st.columns(2)
    with c1, st.container(border=True):
        st.subheader("Guided interface")
        st.markdown("For non-programmers. Load your data and go step by step: each step explains what it does "
                    "and how to read the results. Parameters start from sensible defaults.")
        if st.button("Start with the interface", type="primary", key="choose_gui", width="stretch"):
            st.session_state["profile"] = "gui"
            st.rerun()
    with c2, st.container(border=True):
        st.subheader("From code")
        st.markdown("For bioinformaticians. Jupyter notebook and command line using **the same functions** as "
                    "the interface: results are identical and reproducible.")
        if st.button("Go to the code instructions", key="choose_code", width="stretch"):
            st.session_state["profile"] = "code"
            st.rerun()


def render_code_page() -> None:
    st.title("Analysis from code")
    st.markdown(
        "The whole analysis lives in the Python package `xenium_pipeline` (in this app's repository). "
        "The web interface and the notebook call the same functions.\n\n"
        "**1. Install** (Python ≥ 3.11)")
    st.code("git clone <repository URL>\ncd xenium-app\npip install -r requirements.txt\npip install -e .",
            language="bash")
    st.markdown("**2a. Notebook** – step by step, with plots:")
    if NOTEBOOK.exists():
        st.download_button("Download the notebook", NOTEBOOK.read_bytes(), file_name=NOTEBOOK.name,
                           mime="application/x-ipynb+json")
    st.markdown("**2b. Command line** – the whole analysis from a parameter file:")
    st.code("python -m xenium_pipeline template > params.json   # then edit paths and parameters\n"
            "python -m xenium_pipeline run params.json --out results", language="bash")
    tmpl = PipelineParams(samples=[SampleSpec("sample1", "/path/to/xenium_output_1", "control")])
    st.download_button("Download an example parameter file", json.dumps(tmpl.to_dict(), indent=2),
                       file_name="params.json", mime="application/json")
    st.markdown("**Reproducing an analysis made in the interface:** the exported zip contains `params.json` with "
                "every parameter and the labels chosen by hand; pass it to `python -m xenium_pipeline run`.")
    if st.button("← Back to the choice"):
        st.session_state["profile"] = None
        st.rerun()
    state.init()
