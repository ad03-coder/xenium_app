import json

import pandas as pd

from xenium_pipeline import PipelineParams, SampleSpec, annotation, io
from xenium_pipeline.__main__ import main as cli
from xenium_pipeline.processing import decide_harmony
from xenium_pipeline.synthetic import make_sample


def test_cli_end_to_end(tmp_path):
    make_sample(tmp_path / "s1", 1500, seed=1)
    make_sample(tmp_path / "s2", 1500, seed=2, depth=1.3, cells_format="csv")
    p = PipelineParams(samples=[SampleSpec("ctrl 1", str(tmp_path / "s1"), "control"),
                                SampleSpec("trt/1", str(tmp_path / "s2"), "treated")])
    p.spatial.nhood_n_perms = 20
    p.annotation.manual_labels = {"0": "Custom"}
    p.save(tmp_path / "params.json")
    assert cli(["run", str(tmp_path / "params.json"), "--out", str(tmp_path / "res")]) == 0
    out = tmp_path / "res"
    assert (out / "xenium_processed.h5ad").exists()
    rep = pd.read_csv(out / "tables" / "annotation_report.csv", index_col=0)
    # the simulated neurons are not in the default markers: exactly one cluster, flagged, with neuron genes
    unassigned = rep[rep["auto label"] == "Unassigned"]
    assert len(unassigned) == 1 and (rep["status"] == "ok").sum() == 5
    assert "SNAP25" in unassigned["top specific genes"].iloc[0]
    assert json.loads((out / "params.json").read_text())["annotation"]["manual_labels"] == {"0": "Custom"}
    props = pd.read_csv(out / "tables" / "celltype_proportions.csv", index_col=0)
    assert "Custom" in props.columns
    assert (out / "figures" / "spatial_celltype_trt_1.png").exists()  # unsafe sample name sanitised


def test_params_roundtrip(tmp_path):
    p = PipelineParams(samples=[SampleSpec("a", "/x", "c")])
    p.cluster.resolution = 0.8
    p.save(tmp_path / "p.json")
    assert PipelineParams.load(tmp_path / "p.json") == p


def test_harmony_policy():
    obs = pd.DataFrame({"sample": ["a", "a", "b", "b"], "condition": ["c", "c", "t", "t"]})
    assert decide_harmony(obs, "auto")[0] is False           # confounded
    obs2 = pd.DataFrame({"sample": list("abcd"), "condition": ["c", "c", "t", "t"]})
    assert decide_harmony(obs2, "auto")[0] is True
    assert decide_harmony(obs, "on")[0] is True


def test_marker_matching_is_case_insensitive():
    present, missing = annotation.resolve_genes(["Gfap", "AQP4", "nope", " "], ["GFAP", "Aqp4", "Snap25"])
    assert present == ["GFAP", "Aqp4"] and missing == ["nope"]


def test_call_labels():
    scores = pd.DataFrame({"A": [1.0, 0.05, 1.0], "B": [0.1, 0.0, 0.9]}, index=["0", "1", "2"])
    calls = annotation.call_labels(scores, min_score=0.2, max_second_ratio=0.8)
    assert list(calls["auto label"]) == ["A", "Unassigned", "A/B?"]


def test_load_drops_cells_without_metadata(tmp_path):
    s = make_sample(tmp_path / "s", 300, seed=3)
    cells = pd.read_parquet(s / "cells.parquet").iloc[:-10]
    cells.to_parquet(s / "cells.parquet")
    a = io.load_samples([SampleSpec("s", str(s))])
    assert a.n_obs == 290
