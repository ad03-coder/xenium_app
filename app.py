"""Entry point:  streamlit run app.py"""
from __future__ import annotations

import hmac
import re
import uuid

import streamlit as st

st.set_page_config(page_title="Xenium analysis", page_icon="🔬", layout="wide")

import scanpy as sc  # noqa: E402

from xenium_app.settings import get_settings  # noqa: E402
from xenium_app.storage import Library, SessionStore, Sweeper, sweep_sessions  # noqa: E402
from xenium_app.ui import data_step, home, state, steps  # noqa: E402

sc.settings.verbosity = 0
settings = get_settings()


@st.cache_resource
def _start_sweeper(root: str, grace: float, idle: float, every: float) -> Sweeper:
    # at startup no session is connected yet: remove leftovers of previous server runs
    sweep_sessions(settings.session_dir, set(), grace_min=0, max_idle_h=idle)
    t = Sweeper(settings.session_dir, grace, idle, every)
    t.start()
    return t


def _session_store() -> SessionStore:
    if "store" not in st.session_state:
        sid = None
        try:
            from streamlit.runtime.scriptrunner import get_script_run_ctx
            sid = get_script_run_ctx().session_id
        except Exception:  # noqa: BLE001
            pass
        if not sid or not re.fullmatch(r"[A-Za-z0-9_-]{8,64}", sid):
            sid = uuid.uuid4().hex
        st.session_state["store"] = SessionStore(settings.session_dir, sid)
    store = st.session_state["store"]
    store.touch()
    return store


def _password_gate() -> bool:
    if not settings.password or st.session_state.get("auth"):
        return True
    st.title("Xenium analysis")
    pw = st.text_input("Password", type="password")
    if pw:
        if hmac.compare_digest(pw, settings.password):
            st.session_state["auth"] = True
            st.rerun()
        st.error("Wrong password.")
    return False


def _end_session(store: SessionStore) -> None:
    store.cleanup()
    for k in list(st.session_state.keys()):
        del st.session_state[k]


def main() -> None:
    if not _password_gate():
        return
    _start_sweeper(str(settings.session_dir), settings.session_grace_min, settings.session_max_idle_h,
                   settings.sweep_every_s)
    state.init()
    store = _session_store()
    lib = Library(settings.library_dir, settings.instrument_dir)

    profile = st.session_state["profile"]
    if profile is None:
        home.render_profile_choice()
        return
    if profile == "code":
        home.render_code_page()
        return

    state.apply_goto()
    with st.sidebar:
        st.title("Xenium analysis")

        def status(step: str) -> str:
            if state.done(step):
                return "✅ done"
            if state.missing_prereqs(step):
                return "🔒 locked"
            return "▫️ to do"

        st.radio("Steps", [label for _, label in state.STEPS], key="nav_label",
                 captions=[status(s) for s, _ in state.STEPS])
        st.session_state["nav"] = state.KEY_OF[st.session_state["nav_label"]]
        st.divider()
        st.toggle("Advanced mode", key="advanced",
                  help="Shows every parameter. In basic mode you only change the choices that are the "
                       "biologist's to make; everything else uses sensible defaults.")
        st.caption("⚠️ Do not reload the page or close the tab: the session would start over and data "
                   "uploaded for this session only would be deleted.")
        n_tmp = len(st.session_state["session_datasets"])
        if n_tmp:
            st.caption(f"{n_tmp} sample(s) uploaded for this session only: they will be deleted when it ends.")
        if st.button("End session and delete temporary data"):
            _end_session(store)
            st.rerun()
        if st.button("← Change mode"):
            st.session_state["profile"] = None
            st.rerun()

    step = st.session_state["nav"]
    missing = state.missing_prereqs(step)
    if missing:
        st.header(state.LABELS[step])
        st.info("Complete first: " + ", ".join(state.LABELS[m] for m in missing) + ".")
        return
    if step == "data":
        data_step.render(lib, store, settings.max_upload_mb)
    else:
        {"qc": steps.render_qc, "cluster": steps.render_cluster, "annot": steps.render_annot,
         "maps": steps.render_maps, "nhood": steps.render_nhood, "niches": steps.render_niches,
         "svg": steps.render_svg, "comp": steps.render_comp,
         "export": lambda: steps.render_export(store)}[step]()


main()
