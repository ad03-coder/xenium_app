"""Generate notebooks/xenium_analysis.ipynb (run: python scripts/build_notebook.py)."""
from pathlib import Path

import nbformat as nbf

md, code = nbf.v4.new_markdown_cell, nbf.v4.new_code_cell
cells = [
    md("# Xenium analysis – notebook\n\n"
       "Uses the `xenium_pipeline` package, the same one as the web interface: same steps, same results. "
       "Edit the **Parameters** cell and run from top to bottom.\n\n"
       "Install: `pip install -r requirements.txt && pip install -e <repository folder>`"),
    code("import pandas as pd\nimport scanpy as sc\nfrom IPython.display import display\n\n"
         "from xenium_pipeline import PipelineParams, SampleSpec, MARKER_PRESETS\n"
         "from xenium_pipeline import io, qc, processing, annotation, spatial, composition, plotting\n"
         "from xenium_pipeline.export import write_results\n\nsc.settings.verbosity = 1"),
    md("## Parameters"),
    code('p = PipelineParams(samples=[\n'
         '    SampleSpec("sample1", "/path/to/output-XETG00000__slide__region1", "control"),\n'
         '    # SampleSpec("sample2", "/path/to/output-XETG00000__slide__region2", "treated"),\n'
         '])\n'
         '# p = PipelineParams.load("params.json")   # or: parameters exported from the web interface\n\n'
         '# Markers: a starting point only, ADAPT them to your tissue and panel\n'
         'p.annotation.markers = dict(MARKER_PRESETS["Generic (peripheral tissues)"])\n'
         'OUT = "results"\np'),
    md("## 1. Loading"),
    code("for s in p.samples:\n    print(s.name, io.validate_folder(s.path) or 'OK')\n"
         "adata = io.load_samples(p.samples)\nadata"),
    md("## 2. Quality control\nChoose the thresholds by looking at the histograms (red lines = current thresholds)."),
    code("qc_vars = qc.compute_qc(adata)\n"
         "display(plotting.qc_histograms(adata, qc_vars, qc.qc_thresholds(p.qc)))\n"
         "qc.qc_summary(adata, p.qc)"),
    code("adata_raw = adata\nadata = qc.apply_qc(adata_raw, p.qc)\nadata"),
    md("## 3. Clustering and integration diagnostics"),
    code("info = processing.embed_and_cluster(adata, p.cluster)\nprint(info)\n"
         "cmp_ = processing.compare_integration(adata, p.cluster)\n"
         "if cmp_:\n    print({k: v for k, v in cmp_.items() if k != 'crosstab'})\n"
         "    display(processing.single_sample_clusters(adata))\n"
         "plotting.umap(adata, ['leiden', 'sample'], wspace=0.4)"),
    code("# optional: stability with respect to the resolution\nprocessing.resolution_sweep(adata, [0.3, 0.5, 0.8, 1.2])"),
    md("## 4. Annotation\nCheck the proposed labels (`status` ≠ ok) and correct them in `p.annotation.manual_labels`."),
    code("display(annotation.marker_coverage(adata, p.annotation.markers))\n"
         "markers_df = annotation.rank_markers(adata)\n"
         "scores = annotation.score_clusters(adata, p.annotation.markers)\n"
         "calls = annotation.call_labels(scores, p.annotation.min_score, p.annotation.max_second_ratio)\n"
         "report = annotation.annotation_report(adata, scores, calls, markers_df)\nreport"),
    code('p.annotation.manual_labels = {}   # e.g. {"5": "Neuron"}\n'
         'labels = {**calls["auto label"].to_dict(), **p.annotation.manual_labels}\n'
         'annotation.apply_labels(adata, labels)\n'
         'groups = {k: annotation.resolve_genes(v, adata.var_names)[0] for k, v in p.annotation.markers.items()}\n'
         'display(plotting.dotplot(adata, {k: v for k, v in groups.items() if v}, "cell_type"))\n'
         'plotting.umap(adata, "cell_type")'),
    md("## 5. Spatial maps"),
    code("for s in adata.obs['sample'].cat.categories:\n"
         "    display(plotting.spatial(adata, 'cell_type', s, title=f'{s} – cell types'))"),
    md("## 6. Neighbourhood"),
    code("print(spatial.nn_distance_stats(adata))\n"
         "print(spatial.build_delaunay(adata, p.spatial.delaunay_max_edge_um))\n"
         "z = spatial.nhood_enrichment(adata, n_perms=p.spatial.nhood_n_perms, seed=p.spatial.seed)\n"
         "plotting.heatmap(z, 'Neighbourhood enrichment', 'z-score', cmap='RdBu_r', center=True, fmt='.1f')"),
    md("## 7. Niches"),
    code("sens, ari = spatial.niche_sensitivity(adata, [30, 50, 100], [4, 6, 8, 10, 12], p.spatial.n_niches)\n"
         "display(plotting.niche_sensitivity(sens, p.spatial.n_niches))\nari.round(2)"),
    code("niche_comp = spatial.compute_niches(adata, p.spatial.niche_radius_um, p.spatial.n_niches, seed=p.spatial.seed)\n"
         "display(plotting.heatmap(niche_comp, 'Niche composition', 'fraction', fmt='.2f'))\n"
         "for s in adata.obs['sample'].cat.categories:\n"
         "    display(plotting.spatial(adata, 'niche', s, title=f'{s} – niches'))"),
    md("## 8. Spatially variable genes (Moran's I)"),
    code("moran = spatial.morans_i(adata, n_perms=p.spatial.moran_n_perms, seed=p.spatial.seed)\n"
         "moran.groupby('sample').head(10)"),
    md("## 9. Composition"),
    code("print(composition.design_summary(adata.obs)['message'])\n"
         "prop = composition.proportions(adata, 'cell_type')\n"
         "display(plotting.stacked_bar(prop))\nprop.round(3)"),
    md("## 10. Save"),
    code("write_results(OUT, params=p, adata=adata, figures={},\n"
         "              tables={'annotation_report': report, 'nhood_enrichment_zscore': z,\n"
         "                      'niche_composition': niche_comp, 'moranI': moran, 'celltype_proportions': prop})"),
]
nb = nbf.v4.new_notebook(cells=cells, metadata={"kernelspec": {"name": "python3", "display_name": "Python 3"}})
out = Path(__file__).resolve().parents[1] / "notebooks" / "xenium_analysis.ipynb"
out.parent.mkdir(exist_ok=True)
nbf.write(nb, out)
print("written", out)
