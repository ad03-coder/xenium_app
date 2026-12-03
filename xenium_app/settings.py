"""Server configuration, read from environment variables (see README)."""
from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Settings:
    library_dir: Path            # shared archive written by the app (datasets saved by users)
    instrument_dir: Path | None  # optional read-only folder with Xenium outputs already on the server
    session_dir: Path            # temporary per-session data, deleted when the session ends
    session_grace_min: float     # how long a closed session's data is kept (covers short disconnections)
    session_max_idle_h: float    # hard limit for sessions left open but unused
    password: str | None         # optional shared password (prefer institutional login via reverse proxy)
    max_upload_mb: int           # shown to users; the actual limit is server.maxUploadSize
    sweep_every_s: float         # how often ended sessions are looked for


def get_settings() -> Settings:
    base = Path(os.environ.get("XENIUM_DATA_ROOT", "./data"))
    instr = os.environ.get("XENIUM_INSTRUMENT_DIR")
    s = Settings(
        library_dir=Path(os.environ.get("XENIUM_LIBRARY_DIR", base / "library")),
        instrument_dir=Path(instr) if instr else None,
        session_dir=Path(os.environ.get("XENIUM_SESSION_DIR", base / "sessions")),
        session_grace_min=float(os.environ.get("XENIUM_SESSION_GRACE_MIN", 10)),
        session_max_idle_h=float(os.environ.get("XENIUM_SESSION_MAX_IDLE_H", 12)),
        password=os.environ.get("XENIUM_APP_PASSWORD") or None,
        max_upload_mb=int(os.environ.get("XENIUM_MAX_UPLOAD_MB", 2048)),
        sweep_every_s=float(os.environ.get("XENIUM_SWEEP_EVERY_S", 120)),
    )
    s.library_dir.mkdir(parents=True, exist_ok=True)
    s.session_dir.mkdir(parents=True, exist_ok=True)
    return s
