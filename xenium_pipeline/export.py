"""Writing results, parameters and software versions (the same layout for the app and the CLI)."""
from __future__ import annotations

import json
import platform
import re
import zipfile
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path

import pandas as pd

from .params import PipelineParams

_PACKAGES = ["scanpy", "squidpy", "anndata", "numpy", "pandas", "scipy", "scikit-learn", "harmonypy",
             "leidenalg", "igraph", "matplotlib", "streamlit"]

_README = """Xenium analysis results
=======================
Generated on {date} with xenium_pipeline {version}.

Contents
- params.json            every parameter used (including cluster labels set by hand)
- environment.json       Python and package versions
- tables/                tables (CSV)
- figures/               figures (PNG)
- xenium_processed.h5ad  full AnnData object (if included), readable with scanpy

Reproduce the analysis from code
    pip install -e <repository>
    python -m xenium_pipeline run params.json --out reproduced_results
(the sample paths in params.json must exist on the machine where you run it;
 samples uploaded for a single session are not kept on the server)
"""


def _safe(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(name)).strip("_") or "file"


def environment_info() -> dict:
    from . import __version__
    versions = {}
    for p in _PACKAGES:
        try:
            versions[p] = metadata.version(p)
        except metadata.PackageNotFoundError:
            pass
    return {"python": platform.python_version(), "platform": platform.platform(),
            "xenium_pipeline": __version__, "packages": versions}


def write_results(out_dir: str | Path, *, params: PipelineParams | dict, tables: dict[str, pd.DataFrame],
                  figures: dict, adata=None, save_h5ad: bool = True) -> Path:
    from . import __version__
    out = Path(out_dir)
    (out / "tables").mkdir(parents=True, exist_ok=True)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    pdict = params.to_dict() if isinstance(params, PipelineParams) else params
    (out / "params.json").write_text(json.dumps(pdict, indent=2, ensure_ascii=False))
    (out / "environment.json").write_text(json.dumps(environment_info(), indent=2))
    (out / "README.txt").write_text(_README.format(
        date=datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"), version=__version__))
    for name, df in tables.items():
        if df is not None:
            df.to_csv(out / "tables" / f"{_safe(name)}.csv")
    for name, fig in figures.items():
        if fig is not None:
            fig.savefig(out / "figures" / f"{_safe(name)}.png", dpi=150, bbox_inches="tight")
    if adata is not None and save_h5ad:
        adata.write_h5ad(out / "xenium_processed.h5ad", compression="gzip")
    return out


def zip_dir(src: str | Path, zip_path: str | Path) -> Path:
    src, zip_path = Path(src), Path(zip_path)
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for f in sorted(src.rglob("*")):
            if f.is_file() and f != zip_path:
                z.write(f, f.relative_to(src))
    return zip_path
