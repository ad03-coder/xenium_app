"""Cluster markers and marker-score based annotation."""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc


def resolve_genes(genes: list[str], var_names) -> tuple[list[str], list[str]]:
    """Case-insensitive match of marker symbols to the panel (works for human and mouse)."""
    lookup = {str(v).upper(): str(v) for v in var_names}
    present, missing = [], []
    for g in genes:
        g = str(g).strip()
        if not g:
            continue
        (present if g.upper() in lookup else missing).append(lookup.get(g.upper(), g))
    return list(dict.fromkeys(present)), missing


def marker_coverage(adata: ad.AnnData, markers: dict[str, list[str]]) -> pd.DataFrame:
    rows = []
    for ct, genes in markers.items():
        present, missing = resolve_genes(genes, adata.var_names)
        rows.append({"cell type": ct, "markers in panel": len(present),
                     "present": ", ".join(present), "missing": ", ".join(missing)})
    return pd.DataFrame(rows).set_index("cell type")


def rank_markers(adata: ad.AnnData, groupby: str = "leiden") -> pd.DataFrame:
    sc.tl.rank_genes_groups(adata, groupby, method="wilcoxon", layer="lognorm", use_raw=False)
    df = sc.get.rank_genes_groups_df(adata, group=None)
    df["group"] = df["group"].astype(str)
    return df


def score_clusters(adata: ad.AnnData, markers: dict[str, list[str]], groupby: str = "leiden") -> pd.DataFrame:
    """Mean marker score per cluster (rows) and cell type (columns)."""
    cols = {}
    for ct, genes in markers.items():
        present, _ = resolve_genes(genes, adata.var_names)
        if not present:
            continue
        col = f"score_{ct}"
        sc.tl.score_genes(adata, present, score_name=col, ctrl_size=min(50, max(1, adata.n_vars // 4)),
                          use_raw=False, random_state=0)
        cols[col] = ct
    if not cols:
        raise ValueError("None of the markers is in the panel: edit the marker list.")
    scores = adata.obs.groupby(groupby, observed=True)[list(cols)].mean()
    scores.index = scores.index.astype(str)
    return scores.rename(columns=cols)


def call_labels(cluster_scores: pd.DataFrame, min_score: float, max_second_ratio: float) -> pd.DataFrame:
    rows = {}
    for cl, row in cluster_scores.iterrows():
        s = row.sort_values(ascending=False)
        best, top = s.index[0], float(s.iloc[0])
        if top < min_score:
            rows[cl] = ("Unassigned", "low score")
        elif len(s) > 1 and s.iloc[1] >= min_score and s.iloc[1] >= max_second_ratio * top:
            rows[cl] = (f"{best}/{s.index[1]}?", "ambiguous")
        else:
            rows[cl] = (best, "ok")
    return pd.DataFrame.from_dict(rows, orient="index", columns=["auto label", "status"])


def annotation_report(adata: ad.AnnData, cluster_scores: pd.DataFrame, calls: pd.DataFrame,
                      markers_df: pd.DataFrame, groupby: str = "leiden", n_top: int = 8) -> pd.DataFrame:
    top_de = markers_df.groupby("group")["names"].apply(lambda x: ", ".join(x.head(n_top)))
    n_cells = adata.obs[groupby].astype(str).value_counts()
    rep = pd.concat([n_cells.rename("n. cells"), cluster_scores.round(2), calls,
                     top_de.rename("top specific genes")], axis=1)
    order = sorted(rep.index, key=lambda x: (int(x) if str(x).isdigit() else np.inf, str(x)))
    rep = rep.loc[order]
    rep.index.name = "cluster"
    return rep


def apply_labels(adata: ad.AnnData, labels: dict[str, str], groupby: str = "leiden", key: str = "cell_type") -> None:
    lab = adata.obs[groupby].astype(str).map(lambda c: labels.get(c, c))
    adata.obs[key] = pd.Categorical(lab)
