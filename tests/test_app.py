"""Click through the whole guided analysis with Streamlit's AppTest (no browser needed)."""
import os
from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from xenium_app.storage import Library
from xenium_pipeline.synthetic import make_sample

APP = str(Path(__file__).resolve().parents[1] / "app.py")


def _button(at, label):
    for b in at.button:
        if b.label == label:
            return b
    raise AssertionError(f"button not found: {label!r}; have {[b.label for b in at.button]}")


def _nav(at, step):
    from xenium_app.ui.state import LABELS
    at.radio(key="nav_label").set_value(LABELS[step])


def _ok(at):
    assert not at.exception, [e.value for e in at.exception]
    errs = [e.value for e in at.error]
    assert not errs, errs


@pytest.fixture
def env(tmp_path, monkeypatch):
    monkeypatch.setenv("XENIUM_LIBRARY_DIR", str(tmp_path / "library"))
    monkeypatch.setenv("XENIUM_SESSION_DIR", str(tmp_path / "sessions"))
    monkeypatch.setenv("XENIUM_INSTRUMENT_DIR", str(tmp_path / "instrument"))
    make_sample(tmp_path / "instrument" / "run1" / "regionA", 1500, seed=11)
    lib = Library(tmp_path / "library")
    ds, _ = lib.add(make_sample(tmp_path / "up", 1500, seed=12, depth=1.3), "Sample B", "treated")
    return {"lib_id": ds.id, "tmp": tmp_path}


def test_full_guided_analysis(env):
    at = AppTest.from_file(APP, default_timeout=300)
    at.run()
    _ok(at)
    _button(at, "Start with the interface").click().run()
    _ok(at)
    # data step: both datasets listed; pre-tick them (data_editor is not clickable in AppTest)
    at.session_state["selected_meta"] = [{"id": "instr:run1/regionA", "name": "A"},
                                         {"id": env["lib_id"], "name": "B"}]
    at.run()
    _button(at, "Load selected samples").click().run()
    _ok(at)
    assert at.session_state["nav"] == "qc"
    assert at.session_state["adata_raw"].obs["sample"].nunique() == 2

    _button(at, "Apply filters and continue").click().run()
    _ok(at)
    assert at.session_state["nav"] == "cluster"

    _button(at, "Run clustering").click().run()
    _ok(at)
    assert "cluster" in at.session_state["done"]

    _nav(at, "annot")
    at.run()
    _button(at, "Compute scores").click().run()
    _ok(at)
    _button(at, "Confirm labels").click().run()
    _ok(at)
    labels = set(at.session_state["adata"].obs["cell_type"].cat.categories)
    assert "Unassigned" in labels and "Epithelial" in labels  # 'Neuron' is not in the default markers

    for nav in ("maps", "nhood"):
        _nav(at, nav)
        at.run()
        _ok(at)
    _button(at, "Compute").click().run()
    _ok(at)
    assert "nhood" in at.session_state["done"]

    _nav(at, "niches")
    at.run()
    _button(at, "Compute niches").click().run()
    _ok(at)
    assert "niche" in at.session_state["adata"].obs

    _nav(at, "svg")
    at.run()
    _button(at, "Compute").click().run()
    _ok(at)

    _nav(at, "comp")
    at.run()
    _ok(at)

    _nav(at, "export")
    at.run()
    _button(at, "Prepare the package").click().run()
    _ok(at)
    z = Path(at.session_state["export_zip"])
    assert z.exists() and z.stat().st_size > 10_000

    # rerunning an early step invalidates the later ones
    _nav(at, "cluster")
    at.run()
    _button(at, "Run clustering").click().run()
    _ok(at)
    assert at.session_state["done"] == {"data", "qc", "cluster"}

    # ending the session removes its temporary folder
    sess_dir = at.session_state["store"].dir
    assert sess_dir.exists()
    _button(at, "End session and delete temporary data").click().run()
    _ok(at)
    assert not any(sess_dir.glob("results/*"))


def test_locked_steps_and_code_page(env):
    at = AppTest.from_file(APP, default_timeout=120)
    at.run()
    _button(at, "Start with the interface").click().run()
    _nav(at, "niches")
    at.run()
    _ok(at)
    assert any("Complete first" in i.value for i in at.info)
    _button(at, "← Change mode").click().run()
    _button(at, "Go to the code instructions").click().run()
    _ok(at)
    assert any("xenium_pipeline" in m.value for m in at.markdown)


def test_password_gate(env, monkeypatch):
    monkeypatch.setenv("XENIUM_APP_PASSWORD", "segreta")
    at = AppTest.from_file(APP, default_timeout=60)
    at.run()
    assert not [b for b in at.button if b.label == "Start with the interface"]
    at.text_input[0].input("sbagliata").run()
    assert at.error
    at.text_input[0].input("segreta").run()
    _button(at, "Start with the interface")
