"""Finding, validating and loading Xenium output folders."""
from __future__ import annotations

import hashlib
import zipfile
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc

from .params import SampleSpec

H5_NAME = "cell_feature_matrix.h5"
CELLS_NAMES = ("cells.parquet", "cells.csv.gz", "cells.csv")
REQUIRED_CELL_COLS = ("cell_id", "x_centroid", "y_centroid", "cell_area")
NEEDED_FILES = (H5_NAME,) + CELLS_NAMES


class XeniumInputError(ValueError):
    """Raised with a message meant for the end user."""


def find_files(folder: str | Path) -> tuple[Path | None, Path | None]:
    folder = Path(folder)
    h5 = folder / H5_NAME
    cells = next((folder / n for n in CELLS_NAMES if (folder / n).exists()), None)
    return (h5 if h5.exists() else None), cells


def _decode(x) -> str:
    return x.decode() if isinstance(x, bytes) else str(x)


def read_cells(path: str | Path, columns: list[str] | None = None) -> pd.DataFrame:
    path = Path(path)
    if path.suffix == ".parquet":
        df = pd.read_parquet(path, columns=columns)
    else:
        df = pd.read_csv(path, usecols=columns)
    if "cell_id" in df.columns:
        df["cell_id"] = df["cell_id"].map(_decode)
    return df


def _cells_columns(path: Path) -> list[str]:
    if path.suffix == ".parquet":
        import pyarrow.parquet as pq
        return list(pq.read_schema(path).names)
    return list(pd.read_csv(path, nrows=0).columns)


def validate_folder(folder: str | Path) -> list[str]:
    """Cheap checks (no full load). Returns a list of problems; empty list = OK."""
    h5, cells = find_files(folder)
    problems = []
    if h5 is None:
        problems.append(f"The file {H5_NAME} is missing.")
    if cells is None:
        problems.append("The file cells.parquet (or cells.csv.gz) is missing.")
    if problems:
        return problems
    try:
        with h5py.File(h5, "r") as f:
            barcodes = [_decode(b) for b in f["matrix/barcodes"][:]]
            n_genes = int(f["matrix/shape"][0])
    except Exception as e:  # noqa: BLE001
        return [f"{H5_NAME} cannot be read as a 10x matrix ({type(e).__name__})."]
    try:
        cols = _cells_columns(cells)
    except Exception as e:  # noqa: BLE001
        return [f"{cells.name} cannot be read ({type(e).__name__})."]
    missing = [c for c in REQUIRED_CELL_COLS if c not in cols]
    if missing:
        return [f"{cells.name}: missing columns {', '.join(missing)}."]
    ids = set(read_cells(cells, columns=["cell_id"])["cell_id"])
    if not barcodes:
        return ["The matrix contains no cells."]
    matched = np.mean([b in ids for b in barcodes])
    if matched < 0.9:
        problems.append(f"Only {matched:.0%} of the cells in the matrix are present in {cells.name}: "
                        "the two files seem to come from different experiments.")
    if n_genes < 10:
        problems.append(f"The matrix contains only {n_genes} genes.")
    return problems


def extract_needed_from_zip(zip_path: str | Path, dest: str | Path) -> Path:
    """Extract only the files the analysis needs from a zipped Xenium output folder."""
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(zip_path) as z:
        found: dict[str, list[zipfile.ZipInfo]] = {}
        for info in z.infolist():
            base = Path(info.filename).name
            if not info.is_dir() and base in NEEDED_FILES and not base.startswith("._"):
                found.setdefault(base, []).append(info)
        if H5_NAME not in found:
            raise XeniumInputError(f"The zip does not contain {H5_NAME}.")
        if len(found[H5_NAME]) > 1:
            raise XeniumInputError("The zip contains more than one sample: upload them one at a time.")
        cells_name = next((n for n in CELLS_NAMES if n in found), None)
        if cells_name is None:
            raise XeniumInputError("The zip does not contain cells.parquet (or cells.csv.gz).")
        for name in (H5_NAME, cells_name):
            # write by base name only: no path traversal from archive member names
            with z.open(found[name][0]) as src, open(dest / name, "wb") as out:
                while chunk := src.read(8 << 20):
                    out.write(chunk)
    return dest


def sha256_file(path: str | Path, chunk: int = 8 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while b := f.read(chunk):
            h.update(b)
    return h.hexdigest()


def load_sample(spec: SampleSpec) -> ad.AnnData:
    h5, cells_path = find_files(spec.path)
    if h5 is None or cells_path is None:
        raise XeniumInputError(f"{spec.name}: files missing in {spec.path}")
    adata = sc.read_10x_h5(h5)  # gene expression only: control probes/codewords excluded
    adata.var_names_make_unique()
    cells = read_cells(cells_path).set_index("cell_id").reindex(adata.obs_names)
    keep = cells["x_centroid"].notna().to_numpy()
    adata = adata[keep].copy()
    cells = cells.loc[keep]
    adata.obs = cells
    adata.obs["sample"] = spec.name
    adata.obs["condition"] = spec.condition or "NA"
    adata.obsm["spatial"] = cells[["x_centroid", "y_centroid"]].to_numpy(dtype=float)
    adata.obs_names = [f"{spec.name}_{c}" for c in adata.obs_names]
    return adata


def load_samples(specs: list[SampleSpec]) -> ad.AnnData:
    if not specs:
        raise XeniumInputError("No sample selected.")
    names = [s.name for s in specs]
    if len(set(names)) != len(names):
        raise XeniumInputError("Two samples have the same name.")
    adatas = [load_sample(s) for s in specs]
    adata = ad.concat(adatas, join="inner", merge="same") if len(adatas) > 1 else adatas[0]
    for col in ("sample", "condition"):
        adata.obs[col] = adata.obs[col].astype(str).astype("category")
    if "segmentation_method" in adata.obs:
        adata.obs["segmentation_method"] = adata.obs["segmentation_method"].astype(str)
    return adata
