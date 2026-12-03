"""Where datasets live.

Rules (as requested):
- "Save to shared archive" ticked   -> the dataset is stored permanently and is visible to every user.
                                       Identical data (same SHA-256 of the expression matrix) is never stored
                                       twice: the existing entry is reused.
- not ticked                        -> the dataset is stored only in this session's temporary folder and is
                                       deleted when the session ends. Nobody else can see it.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import threading
import time
import uuid
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path

from filelock import FileLock

from xenium_pipeline.io import find_files, sha256_file

SOURCE_LIBRARY = "shared archive"
SOURCE_INSTRUMENT = "instrument folder"
SOURCE_SESSION = "this session only"


@dataclass
class Dataset:
    id: str
    name: str
    path: str
    source: str
    condition: str = "NA"
    sha256: str | None = None
    size: int | None = None        # size in bytes of the expression matrix (fast pre-check for duplicates)
    added_at: str | None = None
    note: str = ""


def _now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")


def _slug(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_-]+", "-", s).strip("-")[:40] or "dataset"


def h5_of(folder: str | Path) -> Path:
    h5, _ = find_files(folder)
    if h5 is None:
        raise FileNotFoundError(folder)
    return h5


class Library:
    """Shared archive (app-managed) + optional read-only instrument folder."""

    def __init__(self, library_dir: Path, instrument_dir: Path | None = None):
        self.dir = Path(library_dir)
        self.data_dir = self.dir / "datasets"
        self.data_dir.mkdir(parents=True, exist_ok=True)
        self.catalog_path = self.dir / "catalog.json"
        self.lock = FileLock(str(self.dir / ".catalog.lock"), timeout=120)
        self.instrument_dir = Path(instrument_dir) if instrument_dir else None

    # -- catalog -------------------------------------------------------------------------------------
    def _read(self) -> dict:
        if self.catalog_path.exists():
            return json.loads(self.catalog_path.read_text())
        return {"datasets": [], "hash_cache": {}}

    def _write(self, cat: dict) -> None:
        tmp = self.catalog_path.with_suffix(".tmp")
        tmp.write_text(json.dumps(cat, indent=1, ensure_ascii=False))
        os.replace(tmp, self.catalog_path)

    def library_entries(self) -> list[Dataset]:
        with self.lock:
            cat = self._read()
        return [Dataset(**d) for d in cat["datasets"] if Path(d["path"]).exists()]

    def instrument_entries(self) -> list[Dataset]:
        if not self.instrument_dir or not self.instrument_dir.exists():
            return []
        out = []
        for h5 in sorted(self.instrument_dir.rglob("cell_feature_matrix.h5")):
            folder = h5.parent
            if len(folder.relative_to(self.instrument_dir).parts) > 3:
                continue
            _, cells = find_files(folder)
            if cells is None:
                continue
            rel = str(folder.relative_to(self.instrument_dir))
            out.append(Dataset(id=f"instr:{rel}", name=rel, path=str(folder), source=SOURCE_INSTRUMENT,
                               size=h5.stat().st_size))
        return out

    def entries(self) -> list[Dataset]:
        return self.library_entries() + self.instrument_entries()

    # -- duplicates -----------------------------------------------------------------------------------
    def _hash_cached(self, cat: dict, folder: str) -> str:
        """SHA-256 of a dataset's matrix, cached by path + size + mtime (instrument data is never rehashed)."""
        h5 = h5_of(folder)
        st = h5.stat()
        key = str(h5)
        c = cat.setdefault("hash_cache", {}).get(key)
        if c and c["size"] == st.st_size and c["mtime"] == st.st_mtime:
            return c["sha256"]
        h = sha256_file(h5)
        cat["hash_cache"][key] = {"size": st.st_size, "mtime": st.st_mtime, "sha256": h}
        return h

    def find_duplicate(self, sha256: str, size: int, _cat: dict | None = None) -> Dataset | None:
        """Existing dataset with identical matrix. Only same-size candidates are hashed."""
        own_cat = _cat is None
        if own_cat:
            self.lock.acquire()
        try:
            cat = self._read() if own_cat else _cat
            for d in cat["datasets"]:
                if d["sha256"] == sha256 and Path(d["path"]).exists():
                    return Dataset(**d)
            for e in self.instrument_entries():
                if e.size == size and self._hash_cached(cat, e.path) == sha256:
                    e.sha256 = sha256
                    if own_cat:
                        self._write(cat)
                    return e
            if own_cat:
                self._write(cat)
            return None
        finally:
            if own_cat:
                self.lock.release()

    # -- adding ---------------------------------------------------------------------------------------
    def add(self, staged_folder: Path, name: str, condition: str = "NA") -> tuple[Dataset, bool]:
        """Copy a validated staged dataset into the archive. Returns (dataset, created).

        created=False means identical data was already present: nothing is copied."""
        name = name.strip()
        if not name:
            raise ValueError("The sample needs a name.")
        h5, cells = find_files(staged_folder)
        sha, size = sha256_file(h5), h5.stat().st_size
        with self.lock:
            cat = self._read()
            dup = self.find_duplicate(sha, size, _cat=cat)
            if dup is not None:
                self._write(cat)
                return dup, False
            if any(d["name"].lower() == name.lower() for d in cat["datasets"] if Path(d["path"]).exists()):
                raise ValueError(f"The archive already has a sample called \"{name}\" (with different data): "
                                 "choose another name.")
            need = (h5.stat().st_size + cells.stat().st_size) * 1.2
            if shutil.disk_usage(self.dir).free < need:
                raise OSError("Not enough disk space on the server: contact the administrator.")
            ds_id = f"{_slug(name)}-{sha[:8]}"
            dest = self.data_dir / ds_id
            tmp = self.data_dir / f".{ds_id}.{uuid.uuid4().hex[:6]}.tmp"
            tmp.mkdir()
            shutil.copy2(h5, tmp / h5.name)
            shutil.copy2(cells, tmp / cells.name)
            os.replace(tmp, dest)
            ds = Dataset(id=ds_id, name=name, path=str(dest), source=SOURCE_LIBRARY, condition=condition or "NA",
                         sha256=sha, size=size, added_at=_now())
            cat["datasets"].append(asdict(ds))
            self._write(cat)
            return ds, True


def stage_upload(raw_files: list[Path], dest: Path) -> Path:
    """Turn uploaded files (one zip, or the matrix .h5 + the cells table) into a standard sample folder."""
    from xenium_pipeline.io import H5_NAME, XeniumInputError, extract_needed_from_zip

    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    zips = [f for f in raw_files if f.suffix.lower() == ".zip"]
    if zips:
        if len(raw_files) > 1:
            raise XeniumInputError("Upload either a zip or the two separate files, not both.")
        return extract_needed_from_zip(zips[0], dest)
    h5s = [f for f in raw_files if f.suffix.lower() == ".h5"]
    cells = [f for f in raw_files if f.name.lower().endswith((".parquet", ".csv.gz", ".csv"))]
    if len(h5s) != 1:
        raise XeniumInputError(f"Exactly one .h5 file ({H5_NAME}) is needed; received {len(h5s)}.")
    if len(cells) != 1:
        raise XeniumInputError(f"Exactly one cells.parquet (or cells.csv.gz) file is needed; received {len(cells)}.")
    c = cells[0]
    cells_name = "cells.parquet" if c.suffix.lower() == ".parquet" else \
        ("cells.csv.gz" if c.name.lower().endswith(".gz") else "cells.csv")
    shutil.move(str(h5s[0]), dest / H5_NAME)
    shutil.move(str(c), dest / cells_name)
    return dest


# ------------------------------------------------------------------------------------------------------
# Session-scoped temporary storage
# ------------------------------------------------------------------------------------------------------
_HEARTBEAT = ".heartbeat"
_SAFE_ID = re.compile(r"^[A-Za-z0-9_-]{8,64}$")


class SessionStore:
    def __init__(self, root: Path, session_id: str):
        if not _SAFE_ID.match(session_id):
            raise ValueError("invalid session id")
        self.dir = Path(root) / session_id
        self.dir.mkdir(parents=True, exist_ok=True)
        self.touch()

    def touch(self) -> None:
        hb = self.dir / _HEARTBEAT
        hb.touch(exist_ok=True)
        os.utime(hb, None)

    def new_dir(self, kind: str) -> Path:
        d = self.dir / kind / uuid.uuid4().hex[:10]
        d.mkdir(parents=True, exist_ok=True)
        return d

    def cleanup(self) -> None:
        shutil.rmtree(self.dir, ignore_errors=True)


def active_session_ids() -> set[str] | None:
    """Ids of browser sessions currently connected to this Streamlit server (None if unavailable)."""
    try:
        from streamlit.runtime import get_instance
        mgr = get_instance()._session_mgr  # internal API, guarded by the TTL fallback below
        return {s.session.id for s in mgr.list_active_sessions()}
    except Exception:  # noqa: BLE001
        return None


def sweep_sessions(root: Path, active: set[str] | None, grace_min: float, max_idle_h: float,
                   now: float | None = None) -> list[str]:
    """Delete the temporary data of sessions that have ended.

    A session's data is removed when the session is no longer connected (after `grace_min`, which covers
    short network drops), or in any case after `max_idle_h` without activity. If the list of connected
    sessions is unavailable, `grace_min` of inactivity is used as the rule instead.
    """
    now = time.time() if now is None else now
    removed = []
    root = Path(root)
    if not root.exists():
        return removed
    for d in root.iterdir():
        if not d.is_dir():
            continue
        hb = d / _HEARTBEAT
        idle_s = now - (hb.stat().st_mtime if hb.exists() else d.stat().st_mtime)
        if active is None:
            expired = idle_s > grace_min * 60
        else:
            expired = (d.name not in active and idle_s > grace_min * 60) or idle_s > max_idle_h * 3600
        if expired:
            shutil.rmtree(d, ignore_errors=True)
            removed.append(d.name)
    return removed


class Sweeper(threading.Thread):
    """Background thread that periodically removes data of ended sessions."""

    def __init__(self, root: Path, grace_min: float, max_idle_h: float, every_s: float = 120):
        super().__init__(daemon=True, name="xenium-session-sweeper")
        self.root, self.grace_min, self.max_idle_h, self.every_s = root, grace_min, max_idle_h, every_s

    def run(self) -> None:
        while True:
            try:
                sweep_sessions(self.root, active_session_ids(), self.grace_min, self.max_idle_h)
            except Exception:  # noqa: BLE001
                pass
            time.sleep(self.every_s)
