"""Non-interactive run of the whole analysis from a PipelineParams (used by the CLI and the notebook)."""
from __future__ import annotations

from pathlib import Path
from typing import Callable

from . import annotation, composition, plotting, processing, qc, spatial
from .export import write_results
from .io import load_samples
from .params import PipelineParams


def run_pipeline(params: PipelineParams, out_dir: str | Path | None = None,
                 log: Callable[[str], None] = print, save_h5ad: bool = True):
    tables, figs = {}, {}

    log("1/7 Loading data")
    adata = load_samples(params.samples)

    log("2/7 Quality control")
    qc_vars = qc.compute_qc(adata)
    figs["qc_histograms"] = plotting.qc_histograms(adata, qc_vars, qc.qc_thresholds(params.qc))
    tables["qc_summary"] = qc.qc_summary(adata, params.qc)
    adata = qc.apply_qc(adata, params.qc)

    log("3/7 Normalisation and clustering")
    info = processing.embed_and_cluster(adata, params.cluster)
    log(f"    Harmony: {'on' if info['harmony'] else 'off'} ({info['harmony_reason']})")
    cmp_ = processing.compare_integration(adata, params.cluster)
    if cmp_:
        tables["integration_crosstab"] = cmp_["crosstab"]
        tables["cluster_sample_composition"] = processing.cluster_sample_composition(adata)
    figs["umap_clusters"] = plotting.umap(adata, ["leiden", "sample"], wspace=0.4)

    log("4/7 Markers and annotation")
    markers_df = annotation.rank_markers(adata)
    tables["cluster_markers"] = markers_df.set_index("group")
    ap = params.annotation
    tables["marker_panel_coverage"] = annotation.marker_coverage(adata, ap.markers)
    scores = annotation.score_clusters(adata, ap.markers)
    calls = annotation.call_labels(scores, ap.min_score, ap.max_second_ratio)
    tables["annotation_report"] = annotation.annotation_report(adata, scores, calls, markers_df)
    labels = {**calls["auto label"].to_dict(), **{str(k): v for k, v in ap.manual_labels.items()}}
    annotation.apply_labels(adata, labels)
    figs["umap_celltype"] = plotting.umap(adata, "cell_type")
    figs["annotation_scores"] = plotting.heatmap(scores, "Mean marker score", "score",
                                                 cmap="RdBu_r", center=True)
    groups = {k: annotation.resolve_genes(v, adata.var_names)[0] for k, v in ap.markers.items()}
    groups = {k: v for k, v in groups.items() if v}
    figs["dotplot_markers"] = plotting.dotplot(adata, groups, "cell_type")

    log("5/7 Spatial graph and neighbourhood enrichment")
    sp_ = params.spatial
    tables["spatial_graph"] = _dict_table({**spatial.nn_distance_stats(adata),
                                           **spatial.build_delaunay(adata, sp_.delaunay_max_edge_um)})
    z = spatial.nhood_enrichment(adata, n_perms=sp_.nhood_n_perms, seed=sp_.seed)
    tables["nhood_enrichment_zscore"] = z
    tables["interaction_matrix"] = spatial.interaction_matrix(adata)
    figs["nhood_enrichment"] = plotting.heatmap(z, "Neighbourhood enrichment", "z-score", cmap="RdBu_r",
                                                center=True)

    log("6/7 Niches and spatially variable genes")
    niche_comp = spatial.compute_niches(adata, sp_.niche_radius_um, sp_.n_niches, seed=sp_.seed)
    tables["niche_composition"] = niche_comp
    figs["niche_composition"] = plotting.heatmap(niche_comp, "Niche composition", "mean fraction")
    for s in adata.obs["sample"].cat.categories:
        figs[f"spatial_celltype_{s}"] = plotting.spatial(adata, "cell_type", s, title=f"{s} - cell types")
        figs[f"spatial_niche_{s}"] = plotting.spatial(adata, "niche", s, title=f"{s} - niches")
    tables["moranI"] = spatial.morans_i(adata, n_perms=sp_.moran_n_perms, seed=sp_.seed)

    log("7/7 Composition")
    tables["celltype_proportions"] = composition.proportions(adata, "cell_type")
    tables["niche_proportions"] = composition.proportions(adata, "niche")
    figs["celltype_proportions"] = plotting.stacked_bar(tables["celltype_proportions"])

    if out_dir is not None:
        write_results(out_dir, params=params, tables=tables, figures=figs, adata=adata, save_h5ad=save_h5ad)
        log(f"Results saved in {Path(out_dir).resolve()}")
    return adata, tables, figs


def _dict_table(d: dict):
    import pandas as pd
    return pd.DataFrame({"valore": d}).rename_axis("metrica")
