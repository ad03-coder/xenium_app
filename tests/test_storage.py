import os
import shutil
import time
import zipfile

import pytest

from xenium_app.storage import (SOURCE_INSTRUMENT, Library, SessionStore, stage_upload, sweep_sessions)
from xenium_pipeline.io import XeniumInputError, validate_folder
from xenium_pipeline.synthetic import make_sample


def test_shared_save_and_no_duplicates(tmp_path):
    lib = Library(tmp_path / "lib")
    s = make_sample(tmp_path / "up1", 300, seed=1)
    ds, created = lib.add(s, "Mouse 1", "control")
    assert created and ds.sha256
    # same data, other name -> reuse, no copy
    s2 = tmp_path / "up2"
    shutil.copytree(s, s2)
    ds2, created2 = lib.add(s2, "other name")
    assert not created2 and ds2.id == ds.id
    assert len(lib.library_entries()) == 1
    assert len(list((tmp_path / "lib" / "datasets").iterdir())) == 1


def test_name_clash_with_different_data(tmp_path):
    lib = Library(tmp_path / "lib")
    lib.add(make_sample(tmp_path / "a", 200, seed=1), "sample")
    with pytest.raises(ValueError):
        lib.add(make_sample(tmp_path / "b", 200, seed=2), "SAMPLE")


def test_duplicate_of_instrument_data_is_not_copied(tmp_path):
    instr = tmp_path / "instr"
    make_sample(instr / "run1" / "output-XETG_region1", 200, seed=3)
    lib = Library(tmp_path / "lib", instr)
    assert [e.source for e in lib.entries()] == [SOURCE_INSTRUMENT]
    staged = tmp_path / "staged"
    shutil.copytree(instr / "run1" / "output-XETG_region1", staged)
    ds, created = lib.add(staged, "new")
    assert not created and ds.source == SOURCE_INSTRUMENT
    assert lib.library_entries() == []


def test_stage_from_zip_and_from_files(tmp_path):
    s = make_sample(tmp_path / "xen", 200, seed=4)
    (s / "morphology.ome.tif").write_bytes(b"x" * 1000)  # big files we do not want
    z = tmp_path / "up.zip"
    with zipfile.ZipFile(z, "w") as zf:
        for f in s.iterdir():
            zf.write(f, f"output-XETG/{f.name}")
    out = stage_upload([z], tmp_path / "st1")
    assert sorted(p.name for p in out.iterdir()) == ["cell_feature_matrix.h5", "cells.parquet"]
    assert validate_folder(out) == []
    # two separate files with non-standard names
    raw = tmp_path / "raw"
    raw.mkdir()
    shutil.copy(s / "cell_feature_matrix.h5", raw / "matrix_slide3.h5")
    shutil.copy(s / "cells.parquet", raw / "slide3_cells.parquet")
    out2 = stage_upload(list(raw.iterdir()), tmp_path / "st2")
    assert validate_folder(out2) == []
    with pytest.raises(XeniumInputError):
        stage_upload([raw], tmp_path / "st3")  # nothing usable


def test_validation_catches_mismatched_files(tmp_path):
    a = make_sample(tmp_path / "a", 200, seed=5)
    b = make_sample(tmp_path / "b", 200, seed=6)
    shutil.copy(b / "cells.parquet", a / "cells.parquet")
    assert any("different experiments" in p for p in validate_folder(a))


def test_session_data_removed_when_session_ends(tmp_path):
    root = tmp_path / "sessions"
    s1 = SessionStore(root, "sessionAAAA1111")
    s2 = SessionStore(root, "sessionBBBB2222")
    (s1.new_dir("uploads") / "x").write_text("data")
    old = time.time() - 3600
    for s in (s1, s2):
        os.utime(s.dir / ".heartbeat", (old, old))
    # s1 disconnected, s2 still connected
    removed = sweep_sessions(root, {"sessionBBBB2222"}, grace_min=10, max_idle_h=12)
    assert removed == ["sessionAAAA1111"]
    assert not s1.dir.exists() and s2.dir.exists()
    # a recently active but disconnected session is kept during the grace period
    s3 = SessionStore(root, "sessionCCCC3333")
    assert "sessionCCCC3333" not in sweep_sessions(root, {"sessionBBBB2222"}, grace_min=10, max_idle_h=12)
    # hard limit for sessions left open
    very_old = time.time() - 13 * 3600
    os.utime(s2.dir / ".heartbeat", (very_old, very_old))
    assert "sessionBBBB2222" in sweep_sessions(root, {"sessionBBBB2222"}, grace_min=10, max_idle_h=12)
    s3.cleanup()
    assert not s3.dir.exists()
