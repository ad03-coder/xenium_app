"""Normalisation, embedding, integration and clustering."""
from __future__ import annotations

import anndata as ad
import pandas as pd
import scanpy as sc
from sklearn.metrics import adjusted_rand_score

from .params import ClusterParams


def normalize(adata: ad.AnnData) -> None:
    """counts -> layers['counts']; log-normalised -> X and layers['lognorm'] (never batch-corrected)."""
    if "counts" not in adata.layers:
        adata.layers["counts"] = adata.X.copy()
    adata.X = adata.layers["counts"].copy()
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    adata.layers["lognorm"] = adata.X.copy()


def decide_harmony(obs: pd.DataFrame, policy: str) -> tuple[bool, str]:
    if obs["sample"].nunique() < 2:
        return False, "single sample: no integration needed"
    if policy == "on":
        return True, "turned on manually"
    if policy == "off":
        return False, "turned off manually"
    per_cond = obs.groupby("condition", observed=True)["sample"].nunique()
    if obs["condition"].nunique() > 1 and (per_cond < 2).any():
        return False, ("at least one condition has a single sample: sample and condition coincide, "
                       "so Harmony would also remove biological differences. Turn it on only if clusters "
                       "split by sample for technical reasons (see the diagnostics)")
    return True, "several samples per condition"


def embed_and_cluster(adata: ad.AnnData, p: ClusterParams) -> dict:
    normalize(adata)
    n_samples = adata.obs["sample"].nunique()
    mask = None
    if adata.n_vars > 1000:  # large panels (e.g. Xenium Prime 5K)
        sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="sample" if n_samples > 1 else None)
        mask = "highly_variable"
    sc.pp.scale(adata, max_value=10)
    sc.pp.pca(adata, n_comps=min(p.n_pcs, adata.n_vars - 1, adata.n_obs - 1), mask_var=mask,
              random_state=p.seed)
    use_harmony, reason = decide_harmony(adata.obs, p.harmony_policy)
    if n_samples > 1:
        sc.external.pp.harmony_integrate(adata, key="sample")  # kept for the with/without comparison
    rep = "X_pca_harmony" if use_harmony else "X_pca"
    sc.pp.neighbors(adata, use_rep=rep, n_neighbors=p.n_neighbors, random_state=p.seed)
    sc.tl.umap(adata, random_state=p.seed)
    sc.tl.leiden(adata, resolution=p.resolution, flavor="igraph", n_iterations=2, directed=False,
                 random_state=p.seed)
    adata.X = adata.layers["lognorm"].copy()
    info = {"use_rep": rep, "harmony": use_harmony, "harmony_reason": reason,
            "n_clusters": int(adata.obs["leiden"].nunique())}
    adata.uns["integration"] = {k: str(v) for k, v in info.items()}
    return info


def cluster_sample_composition(adata: ad.AnnData, key: str = "leiden") -> pd.DataFrame:
    return pd.crosstab(adata.obs[key], adata.obs["sample"], normalize="index")


def single_sample_clusters(adata: ad.AnnData, key: str = "leiden", thr: float = 0.9) -> pd.DataFrame:
    """Clusters made (almost) only of one sample, when that sample is not most of the data anyway."""
    share = cluster_sample_composition(adata, key)
    overall = adata.obs["sample"].value_counts(normalize=True)
    top, top_share = share.idxmax(axis=1), share.max(axis=1)
    flag = (top_share > thr) & (top.map(overall).astype(float) < 0.7)
    return pd.DataFrame({"sample": top[flag], "share": top_share[flag].round(2)})


def compare_integration(adata: ad.AnnData, p: ClusterParams) -> dict:
    """Re-cluster on the other embedding (with vs without Harmony) and compare."""
    if adata.obs["sample"].nunique() < 2:
        return {}
    rep = adata.uns["integration"]["use_rep"]
    alt = "X_pca" if rep == "X_pca_harmony" else "X_pca_harmony"
    sc.pp.neighbors(adata, use_rep=alt, n_neighbors=p.n_neighbors, key_added="alt", random_state=p.seed)
    sc.tl.leiden(adata, resolution=p.resolution, flavor="igraph", n_iterations=2, directed=False,
                 neighbors_key="alt", key_added="leiden_alt", random_state=p.seed)
    return {
        "main_rep": rep, "alt_rep": alt,
        "ari": float(adjusted_rand_score(adata.obs["leiden"], adata.obs["leiden_alt"])),
        "single_sample_main": len(single_sample_clusters(adata, "leiden")),
        "single_sample_alt": len(single_sample_clusters(adata, "leiden_alt")),
        "n_clusters_main": int(adata.obs["leiden"].nunique()),
        "n_clusters_alt": int(adata.obs["leiden_alt"].nunique()),
        "crosstab": pd.crosstab(adata.obs["leiden"], adata.obs["leiden_alt"]),
    }


def resolution_sweep(adata: ad.AnnData, resolutions: list[float], seed: int = 0) -> pd.DataFrame:
    rows = []
    for r in resolutions:
        key = f"leiden_r{r}"
        sc.tl.leiden(adata, resolution=r, flavor="igraph", n_iterations=2, directed=False,
                     key_added=key, random_state=seed)
        rows.append({"resolution": r, "n. clusters": int(adata.obs[key].nunique()),
                     "ARI vs chosen": round(adjusted_rand_score(adata.obs["leiden"], adata.obs[key]), 3)})
    return pd.DataFrame(rows)
