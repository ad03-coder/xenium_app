"""Spatial graph, neighbourhood enrichment, niches and spatially variable genes."""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import squidpy as sq
from scipy.spatial import cKDTree
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score, silhouette_score


def _per_sample(adata: ad.AnnData):
    samples = adata.obs["sample"].astype(str).to_numpy()
    for s in pd.unique(samples):
        yield s, np.where(samples == s)[0]


def nn_distance_stats(adata: ad.AnnData) -> dict:
    d_all = []
    for _, idx in _per_sample(adata):
        xy = adata.obsm["spatial"][idx]
        if len(xy) < 2:
            continue
        d, _ = cKDTree(xy).query(xy, k=2)
        d_all.append(d[:, 1])
    d = np.concatenate(d_all)
    return {"median_um": float(np.median(d)), "p95_um": float(np.percentile(d, 95))}


def build_delaunay(adata: ad.AnnData, max_edge_um: float) -> dict:
    """Delaunay graph per sample (no edges across samples), edges longer than max_edge_um removed."""
    sq.gr.spatial_neighbors(adata, coord_type="generic", delaunay=True, radius=(0, max_edge_um),
                            library_key="sample")
    deg = np.asarray((adata.obsp["spatial_connectivities"] > 0).sum(axis=1)).ravel()
    return {"median_degree": float(np.median(deg)), "frac_isolated": float((deg == 0).mean()),
            "max_edge_um": max_edge_um}


def nhood_enrichment(adata: ad.AnnData, key: str = "cell_type", n_perms: int = 500, seed: int = 0) -> pd.DataFrame:
    sq.gr.nhood_enrichment(adata, cluster_key=key, n_perms=n_perms, seed=seed, show_progress_bar=False)
    cats = adata.obs[key].cat.categories
    return pd.DataFrame(adata.uns[f"{key}_nhood_enrichment"]["zscore"], index=cats, columns=cats)


def interaction_matrix(adata: ad.AnnData, key: str = "cell_type") -> pd.DataFrame:
    sq.gr.interaction_matrix(adata, cluster_key=key, normalized=True)
    cats = adata.obs[key].cat.categories
    return pd.DataFrame(adata.uns[f"{key}_interactions"], index=cats, columns=cats)


def neighborhood_composition(adata: ad.AnnData, radius: float, key: str = "cell_type",
                             query: np.ndarray | None = None, chunk: int = 50_000) -> np.ndarray:
    """Fraction of each cell type within `radius` um of each query cell (self included).

    Neighbours are searched among all cells of the same sample. `query` = indices (default: all cells).
    """
    codes = adata.obs[key].cat.codes.to_numpy()
    n_types = len(adata.obs[key].cat.categories)
    xy = adata.obsm["spatial"]
    query = np.arange(adata.n_obs) if query is None else np.asarray(query)
    out = np.zeros((len(query), n_types))
    samples = adata.obs["sample"].astype(str).to_numpy()
    for s, idx_s in _per_sample(adata):
        rows = np.where(samples[query] == s)[0]
        if len(rows) == 0:
            continue
        tree = cKDTree(xy[idx_s])
        codes_s = codes[idx_s]
        for start in range(0, len(rows), chunk):
            r = rows[start:start + chunk]
            nb = tree.query_ball_point(xy[query[r]], r=radius)
            lens = np.fromiter((len(x) for x in nb), dtype=np.int64, count=len(nb))
            flat = np.concatenate([np.asarray(x, dtype=np.int64) for x in nb])
            m = sp.csr_matrix((np.ones(len(flat)), (np.repeat(np.arange(len(r)), lens), codes_s[flat])),
                              shape=(len(r), n_types))
            out[r] = m.toarray()
    return out / out.sum(axis=1, keepdims=True)


def compute_niches(adata: ad.AnnData, radius: float, k: int, seed: int = 0, key: str = "cell_type") -> pd.DataFrame:
    comp = neighborhood_composition(adata, radius, key)
    adata.obsm["nhood_composition"] = comp
    labels = KMeans(n_clusters=k, n_init=10, random_state=seed).fit_predict(comp)
    adata.obs["niche"] = pd.Categorical(labels.astype(str), categories=[str(i) for i in range(k)])
    df = pd.DataFrame(comp, columns=list(adata.obs[key].cat.categories), index=adata.obs_names)
    niche_comp = df.groupby(adata.obs["niche"], observed=True).mean()
    niche_comp.index = [f"niche {i}" for i in niche_comp.index]
    return niche_comp


def niche_sensitivity(adata: ad.AnnData, radii: list[float], ks: list[int], k_ref: int,
                      subsample: int = 20_000, seed: int = 0, key: str = "cell_type"):
    """Silhouette and seed stability for each radius x k, on a random subsample of cells."""
    rng = np.random.default_rng(seed)
    sub = np.sort(rng.choice(adata.n_obs, size=min(subsample, adata.n_obs), replace=False))
    rows, labels_by_r = [], {}
    for R in radii:
        C = neighborhood_composition(adata, R, key, query=sub)
        for k in sorted(set(ks) | {k_ref}):
            if k >= len(C):
                continue
            l0 = KMeans(n_clusters=k, n_init=10, random_state=seed).fit_predict(C)
            l1 = KMeans(n_clusters=k, n_init=10, random_state=seed + 1).fit_predict(C)
            sil = silhouette_score(C, l0, sample_size=min(5000, len(C)), random_state=seed) \
                if len(np.unique(l0)) > 1 else np.nan
            rows.append({"radius (µm)": R, "k": k, "silhouette": sil,
                         "stability (ARI between seeds)": adjusted_rand_score(l0, l1)})
            if k == k_ref:
                labels_by_r[R] = l0
    radii_ok = list(labels_by_r)
    ari = pd.DataFrame([[adjusted_rand_score(labels_by_r[a], labels_by_r[b]) for b in radii_ok] for a in radii_ok],
                       index=radii_ok, columns=radii_ok)
    return pd.DataFrame(rows), ari


def morans_i(adata: ad.AnnData, n_perms: int = 0, seed: int = 0, n_jobs: int = 1) -> pd.DataFrame:
    """Moran's I per sample on the Delaunay graph (build_delaunay must have been run)."""
    if "spatial_connectivities" not in adata.obsp:
        raise ValueError("Spatial graph missing: run build_delaunay() first.")
    tables = []
    for s, idx in _per_sample(adata):
        a = adata[idx].copy()
        sq.gr.spatial_autocorr(a, mode="moran", connectivity_key="spatial_connectivities", layer="lognorm",
                               n_perms=n_perms or None, n_jobs=n_jobs, seed=seed, show_progress_bar=False)
        t = a.uns["moranI"].copy()
        t.insert(0, "sample", s)
        t.index.name = "gene"
        tables.append(t)
    return pd.concat(tables)
