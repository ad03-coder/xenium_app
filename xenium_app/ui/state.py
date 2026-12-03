"""Session state helpers: step order, prerequisites and invalidation of results."""
from __future__ import annotations

import streamlit as st

from xenium_pipeline.params import PipelineParams

STEPS: list[tuple[str, str]] = [
    ("data", "1. Data"),
    ("qc", "2. Quality control"),
    ("cluster", "3. Clustering"),
    ("annot", "4. Annotation"),
    ("maps", "5. Spatial maps"),
    ("nhood", "6. Neighbourhood"),
    ("niches", "7. Niches"),
    ("svg", "8. Spatial genes"),
    ("comp", "9. Composition"),
    ("export", "10. Export"),
]
LABELS = dict(STEPS)
KEY_OF = {label: key for key, label in STEPS}
# step -> steps that must be completed first
REQUIRES = {"data": [], "qc": ["data"], "cluster": ["qc"], "annot": ["cluster"], "maps": ["annot"],
            "nhood": ["annot"], "niches": ["annot"], "svg": ["cluster"], "comp": ["annot"], "export": ["cluster"]}
# extra invalidation links (results that use another step's output if present)
ALSO_INVALIDATES = {"niches": ["comp", "maps"], "nhood": ["svg"]}
# auxiliary session keys computed inside a step, cleared when that step is invalidated
AUX_KEYS = {"qc": ["nn_stats"], "cluster": ["res_sweep", "annot_scores"], "annot": ["niche_sens"]}


def init() -> None:
    ss = st.session_state
    ss.setdefault("profile", None)
    ss.setdefault("advanced", False)
    ss.setdefault("done", set())
    ss.setdefault("res", {})
    ss.setdefault("params", PipelineParams())
    ss.setdefault("session_datasets", [])
    ss.setdefault("nav", "data")
    ss.setdefault("nav_label", LABELS["data"])


def params() -> PipelineParams:
    return st.session_state["params"]


def done(step: str) -> bool:
    return step in st.session_state["done"]


def missing_prereqs(step: str) -> list[str]:
    return [r for r in REQUIRES[step] if not done(r)]


def dependents(step: str) -> set[str]:
    out, todo = set(), [step]
    while todo:
        s = todo.pop()
        for k, reqs in REQUIRES.items():
            if s in reqs and k not in out:
                out.add(k)
                todo.append(k)
        for k in ALSO_INVALIDATES.get(s, []):
            if k not in out:
                out.add(k)
                todo.append(k)
    return out


def invalidate_from(step: str) -> None:
    """Forget the results of `step` and of everything that depends on it."""
    ss = st.session_state
    for s in {step} | dependents(step):
        ss["done"].discard(s)
        ss["res"].pop(s, None)
        for k in AUX_KEYS.get(s, []):
            ss.pop(k, None)
    ss.pop("export_zip", None)


def complete(step: str, **results) -> None:
    st.session_state["done"].add(step)
    st.session_state["res"][step] = results


def res(step: str) -> dict:
    return st.session_state["res"].get(step, {})


def goto(step: str) -> None:
    st.session_state["_goto"] = step


def apply_goto() -> None:
    if "_goto" in st.session_state:
        step = st.session_state.pop("_goto")
        st.session_state["nav"] = step
        st.session_state["nav_label"] = LABELS[step]


def advanced() -> bool:
    return bool(st.session_state.get("advanced"))
