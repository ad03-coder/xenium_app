"""Steps 2-10 of the guided analysis. All computation goes through xenium_pipeline."""
from __future__ import annotations

import pandas as pd
import streamlit as st

from xenium_pipeline import annotation, composition, plotting, processing, qc, spatial
from xenium_pipeline.export import write_results, zip_dir
from xenium_pipeline.params import MARKER_PRESETS, ClusterParams, QCParams

from . import state


def _help(text: str, expanded: bool = False) -> None:
    with st.expander("How to read this step", expanded=expanded):
        st.markdown(text)


def _fig(fig) -> None:
    if fig is not None:
        st.pyplot(fig, clear_figure=False, width="content")


def _table(df: pd.DataFrame, **kw) -> None:
    st.dataframe(df, width="stretch", **kw)


# ----------------------------------------------------------------------------------------------- 2. QC
def render_qc() -> None:
    st.header("2. Quality control")
    _help(
        "Some \"cells\" are actually fragments, empty areas or segmentation errors: they have very few "
        "transcripts, unusual areas or a lot of signal from control probes (noise). This step removes them.\n\n"
        "**How to choose the thresholds:** look at the histograms. The red dashed lines are the thresholds: "
        "they should cut the abnormal tails (usually on the left), not the bulk of the distribution. "
        "If you remove more than 20–30% of the cells, check that it is really justified.",
        expanded=not state.done("qc"))
    adata = st.session_state["adata_raw"]
    qc_vars = state.res("data")["qc_vars"]
    p0 = state.params().qc
    c = st.columns(4)
    min_counts = c[0].number_input("Min. transcripts per cell", 0, 10_000, int(p0.min_counts), 1)
    min_genes = c[1].number_input("Min. genes per cell", 0, 5_000, int(p0.min_genes), 1)
    max_ctrl = c[2].number_input("Max. control fraction", 0.0, 1.0, float(p0.max_control_frac), 0.01,
                                 format="%.2f")
    min_area = c[3].number_input("Min. cell area (µm²)", 0.0, 1_000.0, float(p0.min_cell_area), 1.0)
    max_area, min_cells_gene = p0.max_cell_area, p0.min_cells_per_gene
    if state.advanced():
        c2 = st.columns(4)
        use_max = c2[0].checkbox("Max. cell area limit", value=max_area is not None)
        max_area = c2[1].number_input("Max. cell area (µm²)", 1.0, 100_000.0, float(max_area or 400.0), 10.0) \
            if use_max else None
        min_cells_gene = c2[2].number_input("Min. cells per gene", 0, 1_000, int(min_cells_gene), 1,
                                            help="Genes detected in fewer cells are removed.")
    p = QCParams(min_counts=min_counts, min_genes=min_genes, max_control_frac=max_ctrl, min_cell_area=min_area,
                 max_cell_area=max_area, min_cells_per_gene=min_cells_gene)
    _fig(plotting.qc_histograms(adata, qc_vars, qc.qc_thresholds(p)))
    summary = qc.qc_summary(adata, p)
    _table(summary)
    kept = summary["cells kept"].sum() / max(summary["cells before"].sum(), 1)
    if kept < 0.7:
        st.warning(f"With these thresholds only {kept:.0%} of the cells are kept: check that they are not too strict.")
    if st.button("Apply filters and continue", type="primary"):
        try:
            with st.spinner("Filtering…"):
                filtered = qc.apply_qc(adata, p)
        except ValueError as e:
            st.error(str(e))
            return
        state.invalidate_from("qc")
        state.params().qc = p
        st.session_state["adata_qc"] = filtered
        state.complete("qc", n_cells=filtered.n_obs, n_genes=filtered.n_vars,
                       tables={"qc_summary": summary}, figs={"qc_histograms": plotting.qc_histograms(
                           adata, qc_vars, qc.qc_thresholds(p))})
        state.goto("cluster")
        st.rerun()
    if state.done("qc"):
        r = state.res("qc")
        st.success(f"Filters applied: {r['n_cells']:,} cells and {r['n_genes']} genes are kept.")


# ----------------------------------------------------------------------------------------- 3. clustering
def render_cluster() -> None:
    st.header("3. Clustering")
    _help(
        "Cells are grouped into **clusters** according to how similar their expression profiles are; each "
        "cluster usually corresponds to a cell type or state. The **UMAP** is a 2D map where similar cells sit "
        "close together: it has no units, and distances between far-apart groups should not be interpreted.\n\n"
        "**Resolution:** the higher it is, the more clusters you get. A few clusters too many is better (they can "
        "be merged at annotation by giving them the same name) than different populations merged together.\n\n"
        "**Several samples:** if clusters split by sample instead of by cell type, there is a technical (batch) "
        "effect. The diagnostics below flag it.", expanded=not state.done("cluster"))
    p0 = state.params().cluster
    res_ = st.slider("Resolution", 0.1, 2.0, float(p0.resolution), 0.1)
    n_neighbors, n_pcs, policy = p0.n_neighbors, p0.n_pcs, p0.harmony_policy
    n_samples = st.session_state["adata_qc"].obs["sample"].nunique()
    if state.advanced():
        c = st.columns(3)
        n_neighbors = c[0].number_input("Neighbours in the graph (k)", 5, 100, int(n_neighbors))
        n_pcs = c[1].number_input("Principal components", 5, 100, int(n_pcs))
        if n_samples > 1:
            policy = c[2].selectbox("Harmony integration", ["auto", "on", "off"],
                                    index=["auto", "on", "off"].index(policy),
                                    help="auto: off when each condition has a single sample.")
    p = ClusterParams(resolution=res_, n_neighbors=n_neighbors, n_pcs=n_pcs, harmony_policy=policy, seed=p0.seed)
    if st.button("Run clustering", type="primary"):
        with st.spinner("Normalisation, dimensionality reduction and clustering… (this can take a few minutes)"):
            adata = st.session_state["adata_qc"].copy()
            info = processing.embed_and_cluster(adata, p)
            cmp_ = processing.compare_integration(adata, p)
            figs = {"umap_clusters": plotting.umap(adata, "leiden", legend_loc="on data", title="Cluster")}
            if n_samples > 1:
                figs["umap_samples"] = plotting.umap(adata, "sample", title="Sample")
            tables = {"cluster_sample_composition": processing.cluster_sample_composition(adata)}
            if cmp_:
                tables["integration_crosstab"] = cmp_["crosstab"]
        state.invalidate_from("cluster")
        state.params().cluster = p
        st.session_state["adata"] = adata
        state.complete("cluster", info=info, cmp=cmp_, figs=figs, tables=tables)
        st.rerun()
    if not state.done("cluster"):
        return
    r = state.res("cluster")
    info, cmp_ = r["info"], r["cmp"]
    st.success(f"{info['n_clusters']} clusters found.")
    if n_samples > 1:
        st.info(f"Harmony integration: **{'on' if info['harmony'] else 'off'}** — {info['harmony_reason']}.")
    c = st.columns(2)
    with c[0]:
        _fig(r["figs"]["umap_clusters"])
    with c[1]:
        _fig(r["figs"].get("umap_samples"))
    if cmp_:
        with st.expander("Diagnostics: do clusters depend on the sample?", expanded=cmp_["single_sample_main"] > 0):
            n_single = cmp_["single_sample_main"]
            if n_single:
                st.warning(f"{n_single} cluster(s) are made almost only of one sample. If they express the same "
                           "markers as clusters from other samples, it is a technical effect: try integration "
                           "(advanced mode → Harmony \"on\"). If they are populations present in only one "
                           "condition, it is biology: leave it as it is.")
            else:
                st.write("No cluster is dominated by a single sample.")
            with_h = cmp_["main_rep"] == "X_pca_harmony"
            st.write(f"Comparison with clustering {'without' if with_h else 'with'} Harmony: agreement "
                     f"(ARI) = **{cmp_['ari']:.2f}** (1 = identical); clusters dominated by one sample "
                     f"in the alternative: {cmp_['single_sample_alt']}.")
            _table(processing.single_sample_clusters(st.session_state["adata"]))
    if state.advanced():
        with st.expander("Compare several resolutions"):
            grid = st.multiselect("Resolutions", [0.2, 0.3, 0.5, 0.8, 1.0, 1.2, 1.5, 2.0], [0.3, 0.5, 0.8, 1.2])
            if st.button("Compare") and grid:
                with st.spinner("Clustering at several resolutions…"):
                    a = st.session_state["adata"]
                    tab = processing.resolution_sweep(a, sorted(grid), seed=p.seed)
                    fig = plotting.umap(a, [f"leiden_r{g}" for g in sorted(grid)], ncols=len(grid),
                                        legend_loc="on data", legend_fontsize=7)
                st.session_state["res_sweep"] = (tab, fig)
            if "res_sweep" in st.session_state:
                tab, fig = st.session_state["res_sweep"]
                st.caption("A choice is robust if nearby resolutions give similar partitions (high ARI).")
                _table(tab, hide_index=True)
                _fig(fig)
    if st.button("Continue to annotation"):
        state.goto("annot")
        st.rerun()


# ----------------------------------------------------------------------------------------- 4. annotation
_CT, _MK = "Cell type", "Markers (comma-separated)"


def _markers_to_df(markers: dict) -> pd.DataFrame:
    return pd.DataFrame({_CT: list(markers), _MK: [", ".join(v) for v in markers.values()]})


def _df_to_markers(df: pd.DataFrame) -> dict:
    out = {}
    for _, row in df.iterrows():
        ct = str(row.get(_CT) or "").strip()
        genes = [g.strip() for g in str(row.get(_MK) or "").replace(";", ",").split(",")]
        genes = [g for g in genes if g and g.lower() != "nan"]
        if ct and genes:
            out[ct] = genes
    return out


def render_annot() -> None:
    st.header("4. Annotation")
    _help(
        "Here clusters get a name. For each cell type you list a few **marker genes** (at least 2–3 present in "
        "the panel); the app measures how much each cluster expresses them and proposes a label.\n\n"
        "- **Unassigned**: no type in the list describes it well → a cell type is missing from the list; look at "
        "the cluster's \"top specific genes\".\n"
        "- **TypeA/TypeB?**: two types have similar scores → mixed cluster, doublets or a transitional state.\n\n"
        "**Always check the proposed labels**: you can correct them in the \"Final label\" column. "
        "Different clusters given the same name are merged.", expanded=not state.done("annot"))
    adata = st.session_state["adata"]
    ap = state.params().annotation

    preset = st.selectbox("Start from a marker list", ["(current list)"] + list(MARKER_PRESETS),
                          help="Only a starting point: edit it for your tissue and panel.")
    if preset != "(current list)" and st.button("Use this list"):
        ap.markers = {k: list(v) for k, v in MARKER_PRESETS[preset].items()}
        st.session_state.pop("marker_editor", None)
        st.rerun()
    edited = st.data_editor(_markers_to_df(ap.markers), num_rows="dynamic", width="stretch", hide_index=True,
                            key="marker_editor")
    markers = _df_to_markers(edited)
    cov = annotation.marker_coverage(adata, markers)
    weak = cov.index[cov["markers in panel"] < 2].tolist()
    with st.expander(f"Markers found in the panel ({int((cov['markers in panel'] > 0).sum())}/{len(cov)} types "
                     "covered)", expanded=bool(weak)):
        _table(cov)
    if weak:
        st.warning("Fewer than 2 markers in the panel for: " + ", ".join(weak) +
                   ". Add more markers for these types, or remove them from the list.")
    min_score, ratio = ap.min_score, ap.max_second_ratio
    if state.advanced():
        c = st.columns(2)
        min_score = c[0].number_input("Minimum score", 0.0, 5.0, float(min_score), 0.05,
                                      help="Below this value the cluster is \"Unassigned\".")
        ratio = c[1].number_input("Ambiguity threshold", 0.5, 1.0, float(ratio), 0.05,
                                  help="If the second type reaches this fraction of the first, the cluster is ambiguous.")

    if st.button("Compute scores", type="primary", disabled=not markers):
        try:
            with st.spinner("Cluster markers and scores…"):
                if "markers_df" not in state.res("cluster"):
                    state.res("cluster")["markers_df"] = annotation.rank_markers(adata)
                markers_df = state.res("cluster")["markers_df"]
                scores = annotation.score_clusters(adata, markers)
                calls = annotation.call_labels(scores, min_score, ratio)
                report = annotation.annotation_report(adata, scores, calls, markers_df)
        except ValueError as e:
            st.error(str(e))
            return
        state.invalidate_from("annot")
        ap.markers, ap.min_score, ap.max_second_ratio = markers, min_score, ratio
        st.session_state["annot_scores"] = {"scores": scores, "report": report, "markers": markers}
        st.session_state.pop("label_editor", None)
        st.rerun()

    sc_ = st.session_state.get("annot_scores")
    if not sc_:
        return
    report, scores = sc_["report"], sc_["scores"]
    _fig(plotting.heatmap(scores, "Mean marker score per cluster", "score", cmap="RdBu_r", center=True))
    flagged = report[report["status"] != "ok"]
    if len(flagged):
        st.warning(f"{len(flagged)} cluster(s) to check by hand (status \"low score\" or \"ambiguous\"): look at "
                   "the top specific genes and type the right name in the \"Final label\" column.")
    base = report[["n. cells", "auto label", "status", "top specific genes"]].copy()
    base.insert(2, "Final label", [ap.manual_labels.get(c, a) for c, a in zip(base.index, base["auto label"])])
    labels_df = st.data_editor(base, width="stretch", key="label_editor",
                               disabled=["n. cells", "auto label", "status", "top specific genes"])
    if st.button("Confirm labels", type="primary"):
        final = {str(c): (str(l).strip() or a) for c, l, a in
                 zip(labels_df.index, labels_df["Final label"], labels_df["auto label"])}
        with st.spinner("Applying labels…"):
            annotation.apply_labels(adata, final)
            groups = {k: annotation.resolve_genes(v, adata.var_names)[0] for k, v in sc_["markers"].items()}
            groups = {k: v for k, v in groups.items() if v}
            figs = {"umap_celltype": plotting.umap(adata, "cell_type"),
                    "annotation_scores": plotting.heatmap(scores, "Mean marker score", "score",
                                                          cmap="RdBu_r", center=True),
                    "dotplot_markers": plotting.dotplot(adata, groups, "cell_type")}
        state.invalidate_from("annot")
        ap.manual_labels = {c: l for c, l in final.items() if l != report.loc[c, "auto label"]}
        state.complete("annot", figs=figs, tables={
            "annotation_report": report.assign(**{"final label": pd.Series(final)}),
            "marker_panel_coverage": annotation.marker_coverage(adata, sc_["markers"]),
            "cluster_markers": state.res("cluster")["markers_df"].set_index("group")})
        st.rerun()
    if state.done("annot"):
        r = state.res("annot")
        st.success("Labels applied.")
        c = st.columns(2)
        with c[0]:
            _fig(r["figs"]["umap_celltype"])
        with c[1]:
            _fig(r["figs"]["dotplot_markers"])
        st.caption("In the dot plot: colour = mean expression, size = % of cells expressing the gene. "
                   "Each type should mainly express its own markers.")


# ------------------------------------------------------------------------------------------- 5. maps
def render_maps() -> None:
    st.header("5. Spatial maps")
    _help("Cells in their real position on the slide (coordinates in µm). You can colour them by cell type, "
          "cluster, niche (after step 7) or by the expression of a gene.")
    adata = st.session_state["adata"]
    samples = list(adata.obs["sample"].cat.categories)
    c = st.columns(3)
    sample = c[0].selectbox("Sample", samples)
    options = {"Cell type": "cell_type", "Cluster": "leiden"}
    if "niche" in adata.obs:
        options["Niche"] = "niche"
    options["A gene…"] = None
    what = c[1].selectbox("Colour by", list(options))
    color = options[what]
    if color is None:
        color = c[2].selectbox("Gene", sorted(adata.var_names))
    with st.spinner("Drawing the map…"):
        fig = plotting.spatial(adata, color, sample, title=f"{sample} – {what if options[what] else color}")
    _fig(fig)
    state.complete("maps")


# --------------------------------------------------------------------------------------- 6. neighbourhood
def render_nhood() -> None:
    st.header("6. Neighbourhood between cell types")
    _help(
        "Each cell is linked to the cells it touches (Delaunay graph); random permutations then test which cell "
        "types sit next to each other **more** (red) or **less** (blue) than expected by chance.\n\n"
        "**Reading it:** a z-score > 2 means significant proximity. The diagonal (a type with itself) is almost "
        "always high, because cells of the same type form groups.\n\n"
        "**Maximum distance:** links longer than this are removed (tissue edges, holes). A typical choice is "
        "2–3 times the median distance between neighbouring cells.")
    adata = st.session_state["adata"]
    sp_ = state.params().spatial
    if "nn_stats" not in st.session_state:
        st.session_state["nn_stats"] = spatial.nn_distance_stats(adata)
    nn = st.session_state["nn_stats"]
    suggested = round(2.5 * nn["median_um"])
    st.write(f"Median distance between neighbouring cells: **{nn['median_um']:.1f} µm** "
             f"(95th percentile {nn['p95_um']:.1f} µm). Suggested threshold ≈ {suggested} µm.")
    c = st.columns(2)
    max_edge = c[0].number_input("Maximum link distance (µm)", 5.0, 500.0, float(sp_.delaunay_max_edge_um), 1.0)
    n_perms = sp_.nhood_n_perms
    if state.advanced():
        n_perms = c[1].number_input("Permutations", 50, 5000, int(n_perms), 50)
    if st.button("Compute", type="primary"):
        with st.spinner("Spatial graph and permutations…"):
            g = spatial.build_delaunay(adata, max_edge)
            z = spatial.nhood_enrichment(adata, n_perms=n_perms, seed=sp_.seed)
            inter = spatial.interaction_matrix(adata)
        state.invalidate_from("nhood")
        sp_.delaunay_max_edge_um, sp_.nhood_n_perms = max_edge, n_perms
        state.complete("nhood", graph=g, figs={
            "nhood_enrichment": plotting.heatmap(z, "Neighbourhood enrichment", "z-score", cmap="RdBu_r",
                                                 center=True, fmt=".1f"),
            "interaction_matrix": plotting.heatmap(inter, "Fraction of contacts", "fraction", fmt=".2f")},
            tables={"nhood_enrichment_zscore": z, "interaction_matrix": inter,
                    "spatial_graph": pd.DataFrame({"value": {**nn, **g}})})
        st.rerun()
    if state.done("nhood"):
        r = state.res("nhood")
        g = r["graph"]
        st.write(f"Neighbours per cell (median): {g['median_degree']:.0f}; cells without neighbours: "
                 f"{g['frac_isolated']:.1%}.")
        if g["frac_isolated"] > 0.05:
            st.warning("More than 5% of the cells have no neighbours: the maximum distance is probably too low.")
        c = st.columns(2)
        with c[0]:
            _fig(r["figs"]["nhood_enrichment"])
        with c[1]:
            _fig(r["figs"]["interaction_matrix"])
            st.caption("For each row: fraction of that type's contacts with each other type.")


# -------------------------------------------------------------------------------------------- 7. niches
def render_niches() -> None:
    st.header("7. Cellular niches")
    _help(
        "For each cell, the app looks at which cell types are in its surroundings (within the **radius**); cells "
        "with similar surroundings are grouped into **niches**, i.e. recurring micro-environments (e.g. "
        "\"epithelial area with immune infiltrate\").\n\n"
        "**Radius:** ~20–30 µm = direct contacts; 50–100 µm = tissue compartments.\n\n"
        "**Number of niches:** use \"Evaluate parameters\" to pick a value where separation and stability are "
        "both high.")
    adata = st.session_state["adata"]
    sp_ = state.params().spatial
    c = st.columns(2)
    radius = c[0].number_input("Radius (µm)", 5.0, 500.0, float(sp_.niche_radius_um), 5.0)
    k = c[1].number_input("Number of niches", 2, 30, int(sp_.n_niches), 1)
    with st.expander("Evaluate parameters (recommended the first time)"):
        cc = st.columns(2)
        radii = cc[0].multiselect("Radii to try (µm)", [20, 30, 50, 75, 100, 150], [30, 50, 100])
        ks = cc[1].multiselect("Numbers of niches to try", list(range(2, 21)), [4, 6, 8, 10, 12])
        if st.button("Evaluate") and radii and ks:
            with st.spinner("Trying the combinations on a subset of cells…"):
                tab, ari = spatial.niche_sensitivity(adata, sorted(radii), sorted(ks), int(k), seed=sp_.seed)
            st.session_state["niche_sens"] = (tab, ari, plotting.niche_sensitivity(tab, int(k)))
        if "niche_sens" in st.session_state:
            tab, ari, fig = st.session_state["niche_sens"]
            _fig(fig)
            st.caption(f"Agreement of niches between radii (ARI, k = {int(k)} at evaluation time): "
                       "low values = niches depend strongly on the chosen scale.")
            _table(ari.round(2))
    if st.button("Compute niches", type="primary"):
        with st.spinner("Neighbourhood composition and grouping…"):
            comp = spatial.compute_niches(adata, radius, int(k), seed=sp_.seed)
        state.invalidate_from("niches")
        sp_.niche_radius_um, sp_.n_niches = radius, int(k)
        state.complete("niches", figs={"niche_composition": plotting.heatmap(
            comp, "Mean niche composition", "fraction", fmt=".2f")}, tables={"niche_composition": comp})
        st.rerun()
    if state.done("niches"):
        r = state.res("niches")
        _fig(r["figs"]["niche_composition"])
        st.caption("Each row is a niche: colours show the mean fraction of each cell type in the surroundings "
                   "of its cells.")
        sample = st.selectbox("Niche map for sample", list(adata.obs["sample"].cat.categories))
        _fig(plotting.spatial(adata, "niche", sample, title=f"{sample} – niches"))


# ------------------------------------------------------------------------------------- 8. spatial genes
def render_svg() -> None:
    st.header("8. Spatially variable genes")
    _help(
        "Finds genes whose expression is **organised in space** (patches, gradients, layers) rather than "
        "scattered at random, using **Moran's I** (from 0 = random to 1 = highly organised), computed separately "
        "for each sample.\n\nThe top genes are often markers of cell types that cluster in the tissue: "
        "this is expected.")
    adata = st.session_state["adata"]
    sp_ = state.params().spatial
    n_perms = sp_.moran_n_perms
    if state.advanced():
        n_perms = st.number_input("Permutations (0 = analytic p-values, faster)", 0, 1000, int(n_perms), 50)
    if st.button("Compute", type="primary"):
        with st.spinner("Computing Moran's I for all genes…"):
            if "spatial_connectivities" not in adata.obsp:
                spatial.build_delaunay(adata, sp_.delaunay_max_edge_um)
            moran = spatial.morans_i(adata, n_perms=n_perms, seed=sp_.seed)
        sp_.moran_n_perms = n_perms
        state.complete("svg", tables={"moranI": moran})
        st.rerun()
    if not state.done("svg"):
        return
    moran = state.res("svg")["tables"]["moranI"]
    sample = st.selectbox("Sample", list(adata.obs["sample"].cat.categories))
    t = moran[moran["sample"] == sample].drop(columns="sample")
    _table(t.head(30).round(4))
    genes = st.multiselect("Genes to show on the map", list(t.index), list(t.index[:4]))
    if genes:
        _fig(plotting.spatial(adata, genes, sample, ncols=min(4, len(genes))))


# --------------------------------------------------------------------------------------- 9. composition
def render_comp() -> None:
    st.header("9. Composition per sample")
    adata = st.session_state["adata"]
    d = composition.design_summary(adata.obs)
    _help("Proportions of cell types (and niches) in each sample. They are **descriptive**: to claim that a "
          "condition changes the composition you need biological replicates and a test that uses the sample as "
          "the unit (not single cells, which are not independent).")
    st.info(d["message"])
    prop = composition.proportions(adata, "cell_type")
    figs = {"celltype_proportions": plotting.stacked_bar(prop)}
    tables = {"celltype_proportions": prop}
    _fig(figs["celltype_proportions"])
    _table(prop.round(3))
    if "niche" in adata.obs:
        nprop = composition.proportions(adata, "niche")
        tables["niche_proportions"] = nprop
        figs["niche_proportions"] = plotting.stacked_bar(nprop, "fraction of cells per niche")
        st.subheader("Niches")
        _fig(figs["niche_proportions"])
    state.complete("comp", figs=figs, tables=tables)


# -------------------------------------------------------------------------------------------- 10. export
def render_export(store) -> None:
    st.header("10. Export results")
    st.markdown(
        "Download a zip with figures (PNG), tables (CSV), every parameter used (`params.json`), software "
        "versions and, if you want, the full `.h5ad` object to continue the analysis from code.\n\n"
        "Results are **not kept on the server**: download them before closing the session.")
    done_steps = [state.LABELS[s] for s, _ in state.STEPS if state.done(s) and s not in ("data", "export")]
    st.write("Steps included: " + (", ".join(done_steps) or "none"))
    with_h5ad = st.checkbox("Include the .h5ad object (larger file)", value=True)
    if st.button("Prepare the package", type="primary"):
        tables, figs = {}, {}
        for s, _ in state.STEPS:
            r = state.res(s)
            tables.update(r.get("tables", {}))
            figs.update(r.get("figs", {}))
        adata = st.session_state["adata"]
        for s in adata.obs["sample"].cat.categories:
            if "cell_type" in adata.obs:
                figs[f"spatial_celltype_{s}"] = plotting.spatial(adata, "cell_type", s, title=f"{s} – cell types")
            if "niche" in adata.obs:
                figs[f"spatial_niche_{s}"] = plotting.spatial(adata, "niche", s, title=f"{s} – niches")
        out = store.new_dir("results") / "xenium_results"
        with st.spinner("Writing files…"):
            write_results(out, params=state.params(), tables=tables, figures=figs, adata=adata, save_h5ad=with_h5ad)
            z = zip_dir(out, out.parent / "xenium_results.zip")
        st.session_state["export_zip"] = str(z)
    z = st.session_state.get("export_zip")
    if z:
        with open(z, "rb") as f:
            st.download_button("Download the results zip", f, file_name="xenium_results.zip",
                               mime="application/zip", type="primary")
