"""Figures returned as matplotlib Figure objects (thread-safe for the multi-user web app)."""
from __future__ import annotations

import threading
from contextlib import contextmanager

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402

from .qc import QC_LABELS  # noqa: E402

# pyplot keeps global state: serialise figure creation across concurrent users
_LOCK = threading.RLock()


@contextmanager
def _locked():
    with _LOCK:
        yield


def _finish(fig):
    plt.close(fig)  # detach from pyplot; the Figure object stays usable
    return fig


def _point_size(n: int) -> float:
    return float(np.clip(120000 / max(n, 1), 0.3, 20))


def qc_histograms(adata, qc_vars: list[str], thresholds: dict[str, tuple] | None = None):
    thresholds = thresholds or {}
    with _locked():
        fig, axes = plt.subplots(1, len(qc_vars), figsize=(3.6 * len(qc_vars), 3))
        axes = np.atleast_1d(axes)
        for ax, v in zip(axes, qc_vars):
            for s in adata.obs["sample"].cat.categories:
                x = adata.obs.loc[adata.obs["sample"] == s, v].dropna()
                ax.hist(x, bins=80, alpha=0.55, label=str(s))
            for t in thresholds.get(v, ()):
                if t is not None:
                    ax.axvline(t, color="crimson", ls="--", lw=1.2)
            ax.set_title(QC_LABELS.get(v, v), fontsize=10)
            ax.tick_params(labelsize=8)
        axes[0].set_ylabel("n. cells")
        if adata.obs["sample"].nunique() > 1:
            axes[0].legend(fontsize=7)
        fig.tight_layout()
        return _finish(fig)


def umap(adata, color, **kw):
    with _locked():
        fig = sc.pl.umap(adata, color=color, show=False, return_fig=True, size=_point_size(adata.n_obs),
                         frameon=False, **kw)
        return _finish(fig)


def spatial(adata, color, sample: str, **kw):
    a = adata[adata.obs["sample"].astype(str) == str(sample)]
    with _locked():
        fig = sc.pl.embedding(a, basis="spatial", color=color, show=False, return_fig=True,
                              size=_point_size(a.n_obs), frameon=False, **kw)
        for ax in fig.axes:
            if ax.get_label() == "<colorbar>":
                continue
            if ax.get_xlabel() or ax.get_title():
                ax.invert_yaxis()
                ax.set_aspect("equal")
        return _finish(fig)


def heatmap(df: pd.DataFrame, title: str = "", cbar_label: str = "", cmap: str = "viridis",
            center: bool = False, fmt: str | None = None):
    with _locked():
        fig, ax = plt.subplots(figsize=(max(6.0, 2.5 + 0.6 * df.shape[1]), max(3.5, 1.5 + 0.4 * df.shape[0])))
        vals = df.to_numpy(dtype=float)
        kw = {}
        if center:
            m = np.nanmax(np.abs(vals)) if np.isfinite(vals).any() else 1
            kw = {"vmin": -m, "vmax": m}
        im = ax.imshow(vals, cmap=cmap, aspect="auto", **kw)
        ax.grid(False)
        ax.set_xticks(range(df.shape[1]), [str(c) for c in df.columns], rotation=90, fontsize=8)
        ax.set_yticks(range(df.shape[0]), [str(i) for i in df.index], fontsize=8)
        if fmt:
            for i in range(df.shape[0]):
                for j in range(df.shape[1]):
                    ax.text(j, i, format(vals[i, j], fmt), ha="center", va="center", fontsize=7, color="white")
        cb = fig.colorbar(im, ax=ax, shrink=0.8)
        cb.set_label(cbar_label, fontsize=8)
        cb.ax.tick_params(labelsize=7)
        ax.set_title(title, fontsize=10)
        fig.tight_layout()
        return _finish(fig)


def dotplot(adata, groups: dict[str, list[str]], groupby: str):
    with _locked():
        dp = sc.pl.dotplot(adata, groups, groupby=groupby, show=False, return_fig=True)
        dp.make_figure()
        return _finish(dp.fig)


def niche_sensitivity(df: pd.DataFrame, k_ref: int):
    with _locked():
        fig, axes = plt.subplots(1, 2, figsize=(9, 3.2))
        for R, d in df.groupby("radius (µm)"):
            axes[0].plot(d["k"], d["silhouette"], marker="o", label=f"{R:g} µm")
            axes[1].plot(d["k"], d["stability (ARI between seeds)"], marker="o", label=f"{R:g} µm")
        axes[0].set(xlabel="number of niches (k)", ylabel="silhouette", title="Separation (higher = better)")
        axes[1].set(xlabel="number of niches (k)", ylabel="ARI between seeds", title="Stability (close to 1 = better)",
                    ylim=(0, 1.02))
        for ax in axes:
            ax.axvline(k_ref, color="grey", ls=":", lw=1)
        axes[1].legend(title="radius", fontsize=8)
        fig.tight_layout()
        return _finish(fig)


def stacked_bar(prop: pd.DataFrame, ylabel: str = "fraction of cells"):
    with _locked():
        fig, ax = plt.subplots(figsize=(2.5 + 0.8 * len(prop), 4))
        prop.plot(kind="bar", stacked=True, ax=ax, colormap="tab20", width=0.8)
        ax.set_ylabel(ylabel)
        ax.set_xlabel("")
        ax.legend(bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=8)
        fig.tight_layout()
        return _finish(fig)
