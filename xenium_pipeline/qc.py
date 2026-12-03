"""Per-cell quality control."""
from __future__ import annotations

import anndata as ad
import pandas as pd
import scanpy as sc

from .params import QCParams

CONTROL_COLS = ["control_probe_counts", "control_codeword_counts",
                "unassigned_codeword_counts", "deprecated_codeword_counts", "genomic_control_counts"]

QC_LABELS = {
    "total_counts": "Transcripts per cell",
    "n_genes_by_counts": "Genes detected per cell",
    "cell_area": "Cell area (µm²)",
    "control_frac": "Fraction of control signal",
    "nucleus_ratio": "Nucleus / cell area ratio",
}


def compute_qc(adata: ad.AnnData) -> list[str]:
    """Adds QC columns to adata.obs and returns the names of the QC variables."""
    sc.pp.calculate_qc_metrics(adata, percent_top=None, inplace=True)
    ctrl_cols = [c for c in CONTROL_COLS if c in adata.obs.columns]
    ctrl = adata.obs[ctrl_cols].sum(axis=1) if ctrl_cols else 0
    adata.obs["control_frac"] = ctrl / (adata.obs["total_counts"] + ctrl).clip(lower=1)
    qc_vars = ["total_counts", "n_genes_by_counts", "cell_area", "control_frac"]
    if "nucleus_area" in adata.obs:
        adata.obs["nucleus_ratio"] = adata.obs["nucleus_area"] / adata.obs["cell_area"].clip(lower=1e-6)
        qc_vars.append("nucleus_ratio")
    return qc_vars


def qc_thresholds(p: QCParams) -> dict[str, tuple]:
    """Threshold lines to draw on the QC histograms."""
    return {"total_counts": (p.min_counts,), "n_genes_by_counts": (p.min_genes,),
            "control_frac": (p.max_control_frac,), "cell_area": (p.min_cell_area, p.max_cell_area)}


def qc_criteria(adata: ad.AnnData, p: QCParams) -> pd.DataFrame:
    """One boolean column per criterion: True = the cell FAILS that criterion."""
    o = adata.obs
    fails = pd.DataFrame(index=o.index)
    fails["too few transcripts"] = o["total_counts"] < p.min_counts
    fails["too few genes"] = o["n_genes_by_counts"] < p.min_genes
    fails["too much control signal"] = o["control_frac"] > p.max_control_frac
    fails["area too small"] = o["cell_area"] < p.min_cell_area
    if p.max_cell_area is not None:
        fails["area too large"] = o["cell_area"] > p.max_cell_area
    return fails


def qc_summary(adata: ad.AnnData, p: QCParams) -> pd.DataFrame:
    fails = qc_criteria(adata, p)
    keep = ~fails.any(axis=1)
    g = adata.obs["sample"]
    out = pd.DataFrame({"cells before": g.value_counts(sort=False),
                        "cells kept": g[keep].value_counts(sort=False)}).fillna(0).astype(int)
    out["% kept"] = (100 * out["cells kept"] / out["cells before"].clip(lower=1)).round(1)
    for c in fails.columns:
        out[f"removed: {c}"] = fails[c].groupby(g, observed=False).sum().astype(int)
    return out


def apply_qc(adata: ad.AnnData, p: QCParams) -> ad.AnnData:
    keep = ~qc_criteria(adata, p).any(axis=1)
    out = adata[keep.to_numpy()].copy()
    sc.pp.filter_genes(out, min_cells=p.min_cells_per_gene)
    if out.n_obs == 0:
        raise ValueError("No cell passes the filters: relax the thresholds.")
    return out
