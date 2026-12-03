"""Step 1: choose datasets from the archive, or upload new ones."""
from __future__ import annotations

import shutil
from pathlib import Path

import pandas as pd
import streamlit as st

from xenium_app.storage import SOURCE_SESSION, Dataset, Library, SessionStore, stage_upload
from xenium_pipeline import qc
from xenium_pipeline.io import XeniumInputError, find_files, load_samples, sha256_file, validate_folder
from xenium_pipeline.params import SampleSpec

from . import state


def render(lib: Library, store: SessionStore, max_upload_mb: int) -> None:
    st.header("1. Data")
    with st.expander("How it works", expanded=not state.done("data")):
        st.markdown(
            "The analysis needs two files per sample, both in the Xenium output folder:\n"
            "- `cell_feature_matrix.h5`: how many transcripts of each gene are in each cell;\n"
            "- `cells.parquet` (or `cells.csv.gz`): position, area and quality of each cell.\n\n"
            "You can pick samples already on the server, or upload new ones. "
            "Images and transcript files are **not needed**: do not upload them.")

    tab_pick, tab_up = st.tabs(["Choose samples", "Upload a new sample"])
    with tab_up:
        _upload_form(lib, store, max_upload_mb)
    with tab_pick:
        _picker(lib)


def _all_datasets(lib: Library) -> list[Dataset]:
    return list(st.session_state["session_datasets"]) + lib.entries()


def _picker(lib: Library) -> None:
    datasets = _all_datasets(lib)
    if not datasets:
        st.info("No samples are available yet: upload one in the \"Upload a new sample\" tab.")
        return
    selected_ids = {s["id"] for s in st.session_state.get("selected_meta", [])}
    df = pd.DataFrame([{
        "Use": d.id in selected_ids, "Name": d.name, "Condition": d.condition, "Source": d.source,
        "Added": d.added_at or "", "id": d.id} for d in datasets])
    st.caption("Tick the samples to analyse and set the experimental condition of each one "
               "(e.g. control / treated). Conditions are used for the final comparisons.")
    edited = st.data_editor(
        df, hide_index=True, width="stretch", key="picker_table",
        column_order=["Use", "Name", "Condition", "Source", "Added"],
        column_config={"Use": st.column_config.CheckboxColumn(width="small"),
                       "Name": st.column_config.TextColumn(help="Name used in plots and tables"),
                       "Source": st.column_config.TextColumn(disabled=True),
                       "Added": st.column_config.TextColumn(disabled=True)},
        disabled=["Source", "Added"])
    chosen = edited[edited["Use"]]
    if st.button("Load selected samples", type="primary", disabled=chosen.empty, key="load_selected"):
        by_id = {d.id: d for d in datasets}
        names = [str(n).strip() for n in chosen["Name"]]
        if len(set(n.lower() for n in names)) != len(names) or any(not n for n in names):
            st.error("Each selected sample needs a different, non-empty name.")
            return
        specs = [SampleSpec(name=n, path=by_id[i].path, condition=str(c).strip() or "NA")
                 for n, i, c in zip(names, chosen["id"], chosen["Condition"])]
        try:
            with st.spinner("Reading the data…"):
                adata = load_samples(specs)
                qc_vars = qc.compute_qc(adata)
        except (XeniumInputError, OSError, KeyError, ValueError) as e:
            st.error(f"Cannot read the data: {e}")
            return
        state.invalidate_from("data")
        st.session_state["adata_raw"] = adata
        st.session_state["selected_meta"] = [{"id": i, "name": n} for i, n in zip(chosen["id"], names)]
        state.params().samples = specs
        state.complete("data", qc_vars=qc_vars, n_cells=adata.n_obs, n_genes=adata.n_vars)
        state.goto("qc")
        st.rerun()
    if state.done("data"):
        r = state.res("data")
        st.success(f"Data loaded: {r['n_cells']:,} cells, {r['n_genes']} genes in the panel. "
                   "Continue with \"2. Quality control\".")


def _upload_form(lib: Library, store: SessionStore, max_upload_mb: int) -> None:
    with st.form("upload", clear_on_submit=True):
        files = st.file_uploader(
            "Sample files: the zip of the Xenium folder, or the two separate files",
            type=["zip", "h5", "parquet", "gz", "csv"], accept_multiple_files=True,
            help=f"Maximum size per file: {max_upload_mb} MB. If the zip is too large, "
                 "upload only cell_feature_matrix.h5 and cells.parquet.")
        c1, c2 = st.columns(2)
        name = c1.text_input("Sample name", placeholder="e.g. Mouse3_hippocampus")
        condition = c2.text_input("Condition", placeholder="e.g. control")
        share = st.checkbox(
            "Save to the shared archive (visible to all users)", value=False,
            help="Ticked: the sample stays on the server and everyone can see it; if it is already there, it is "
                 "not duplicated. Not ticked: only you can see it, and it is deleted when your session ends.")
        submitted = st.form_submit_button("Upload", type="primary")
    if not submitted:
        return
    if not files:
        st.error("Select at least one file.")
        return
    if not name.strip():
        st.error("Give the sample a name.")
        return
    raw_dir = store.new_dir("incoming")
    staged = store.new_dir("staged")
    try:
        raw = []
        for f in files:
            p = raw_dir / Path(f.name).name
            with open(p, "wb") as out:
                out.write(f.getbuffer())
            raw.append(p)
        with st.spinner("Checking the files…"):
            folder = stage_upload(raw, staged)
            problems = validate_folder(folder)
        if problems:
            st.error("The files are not valid:\n\n- " + "\n- ".join(problems))
            shutil.rmtree(staged, ignore_errors=True)
            return
        if share:
            with st.spinner("Saving to the shared archive…"):
                ds, created = lib.add(folder, name, condition)
            shutil.rmtree(staged, ignore_errors=True)
            if created:
                st.success(f"\"{ds.name}\" saved to the shared archive: it is now visible to everyone.")
            else:
                st.info(f"This data is already on the server as \"{ds.name}\" ({ds.source}): "
                        "no duplicate was created. Select it from the list.")
        else:
            h5, _ = find_files(folder)
            sha = sha256_file(h5)
            if any(d.sha256 == sha for d in st.session_state["session_datasets"]):
                st.info("You have already uploaded this data in this session.")
                shutil.rmtree(staged, ignore_errors=True)
                return
            existing = lib.find_duplicate(sha, h5.stat().st_size)
            ds = Dataset(id=f"session:{staged.name}", name=name.strip(), path=str(folder), source=SOURCE_SESSION,
                         condition=condition.strip() or "NA", sha256=sha)
            st.session_state["session_datasets"].append(ds)
            msg = f"\"{ds.name}\" uploaded for this session only: it will be deleted when the session ends."
            if existing is not None:
                msg += f" Note: the same data is already in the archive as \"{existing.name}\"."
            st.success(msg)
    except (XeniumInputError, ValueError, OSError) as e:
        shutil.rmtree(staged, ignore_errors=True)
        st.error(str(e))
    finally:
        shutil.rmtree(raw_dir, ignore_errors=True)
