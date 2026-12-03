"""Small synthetic Xenium output folders, for tests and for trying the app without real data."""
from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

_MARKERS = {
    "Epithelial": ["EPCAM", "KRT8", "KRT18", "CDH1"], "T cell": ["CD3E", "CD3D", "CD2"],
    "Myeloid": ["CD68", "CD163", "LYZ"], "Fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM"],
    "Endothelial": ["PECAM1", "VWF", "CDH5"], "Neuron": ["SNAP25", "SYT1", "RBFOX3"],
}


def make_sample(folder: str | Path, n_cells: int = 3000, seed: int = 0, depth: float = 1.0,
                n_background: int = 80, cells_format: str = "parquet") -> Path:
    """Six cell types arranged in spatial bands; 'Neuron' is deliberately absent from the default markers."""
    rng = np.random.default_rng(seed)
    genes = [g for v in _MARKERS.values() for g in v] + [f"GENE{i}" for i in range(n_background)]
    types = list(_MARKERS)
    xy = rng.uniform(0, 1500, size=(n_cells, 2))
    band = (xy[:, 0] // 250).astype(int) % len(types)
    t = np.where(rng.random(n_cells) < 0.75, band, rng.integers(0, len(types), n_cells))
    lam = np.full((n_cells, len(genes)), 0.3)
    for ti, ct in enumerate(types):
        lam[np.ix_(t == ti, [genes.index(g) for g in _MARKERS[ct]])] = 6
    X = sp.csr_matrix(rng.poisson(lam * depth).astype(np.int32))  # cells x genes = 10x CSC genes x cells
    bc = np.array([f"c{seed}_{i:06d}".encode() for i in range(n_cells)])
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    with h5py.File(folder / "cell_feature_matrix.h5", "w") as f:
        m = f.create_group("matrix")
        m["barcodes"] = bc
        m["data"] = X.data
        m["indices"] = X.indices.astype(np.int64)
        m["indptr"] = X.indptr.astype(np.int64)
        m["shape"] = np.array([len(genes), n_cells], dtype=np.int32)
        fe = m.create_group("features")
        fe["_all_tag_keys"] = np.array([b"genome"])
        fe["feature_type"] = np.array([b"Gene Expression"] * len(genes))
        fe["genome"] = np.array([b"Unknown"] * len(genes))
        fe["id"] = np.array([g.encode() for g in genes])
        fe["name"] = np.array([g.encode() for g in genes])
    tc = np.asarray(X.sum(axis=1)).ravel()
    cells = pd.DataFrame({
        "cell_id": [b.decode() for b in bc], "x_centroid": xy[:, 0], "y_centroid": xy[:, 1],
        "transcript_counts": tc, "control_probe_counts": rng.poisson(0.2, n_cells),
        "control_codeword_counts": rng.poisson(0.1, n_cells), "unassigned_codeword_counts": 0,
        "deprecated_codeword_counts": 0, "total_counts": tc,
        "cell_area": rng.uniform(20, 200, n_cells), "nucleus_area": rng.uniform(10, 60, n_cells)})
    if cells_format == "parquet":
        cells.to_parquet(folder / "cells.parquet")
    else:
        cells.to_csv(folder / "cells.csv.gz", index=False)
    return folder
