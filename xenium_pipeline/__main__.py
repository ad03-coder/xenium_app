"""Command line:
    python -m xenium_pipeline template > params.json     # parameter file to edit
    python -m xenium_pipeline run params.json --out results
"""
from __future__ import annotations

import argparse
import json
import sys

from .params import PipelineParams, SampleSpec


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="xenium_pipeline")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("template", help="print an example parameter file")
    run = sub.add_parser("run", help="run the whole analysis")
    run.add_argument("params")
    run.add_argument("--out", default="results")
    run.add_argument("--no-h5ad", action="store_true", help="do not save the .h5ad object")
    a = ap.parse_args(argv)

    if a.cmd == "template":
        p = PipelineParams(samples=[SampleSpec("sample1", "/path/to/xenium_output_1", "control"),
                                    SampleSpec("sample2", "/path/to/xenium_output_2", "treated")])
        json.dump(p.to_dict(), sys.stdout, indent=2, ensure_ascii=False)
        print()
        return 0

    from .pipeline import run_pipeline
    run_pipeline(PipelineParams.load(a.params), a.out, save_h5ad=not a.no_h5ad)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
