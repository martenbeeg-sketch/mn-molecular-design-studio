"""Review a shortlist before making a reusable, private dataset."""
import streamlit as st

from . import browser_shortlist_dataset as reuse, dataset_handoff_ui
from .browser_home_ui import _plain
from .database_actions_ui import ERRORS
from .navigation import open_datasets

_CREATED = "browser-shortlist-created"


def action(database, user, filters, items, matches, picks, checked):
    if not picks:
        return
    enabled = dataset_handoff_ui.writable(database)
    help_text = ("Create a private dataset to open in Datasets, a tool or a pipeline."
                 if enabled else "Open your writable Studio library to reuse results.")
    if st.button(f"Reuse {len(picks):,}", icon=":material/dataset:", key="browser-shortlist-reuse",
                 disabled=not enabled, help=help_text):
        review(database, user, filters, items, matches, tuple(picks), checked)


@st.dialog("Reuse shortlist", width="large")
def review(database, user, filters, items, rows, picks, checked):
    from .browser_home_index import DEFAULT_FILTERS
    from .data_browser_ui import _cache
    from .md_browser_ui import _reader

    if not dataset_handoff_ui.writable(database):
        st.warning("Open your writable Studio library to create a dataset.")
        return
    options = {**DEFAULT_FILTERS, **filters}
    if st.session_state.get("data-browser-indexed-history"):
        options["collection"] = "all"
    try:
        selection = reuse.resolve(database, user, picks, items, filters, _cache(database), options, _reader)
    except ValueError as exc:
        st.warning(str(exc))
        return
    except ERRORS + (KeyError, TypeError):
        st.warning("Could not verify every selected item. Check the original results and try again.")
        return
    unit = "item" if len(picks) == 1 else "items"
    st.markdown(f"**{len(picks):,} {'checked' if checked else 'matching'} {unit}** · "
                "A private copy in Datasets → From results")
    with st.expander("Selected results", expanded=len(picks) <= 3):
        st.dataframe([{"Result": rows[p].label, "Source": rows[p].detail} for p in picks],
                     hide_index=True, width="stretch", height=min(240, len(picks)*35+38))
    files = len(selection.files) + len(selection.screens)
    coordinates = False
    if files:
        noun = "file" if files == 1 else "files"
        coordinates = st.checkbox(f"Include {files:,} model or pose {noun}", value=True,
                                  key="browser-shortlist-coordinates")
        st.caption("Results without a specific version include all their listed models. "
                   "Uncheck to keep the molecular records without these files.")
    choices = {}
    if selection.studies:
        st.caption("Choose one saved structure per MD study. Trajectories stay on their original workstation.")
        for i, (pick, available) in enumerate(selection.studies.items()):
            choices[pick] = st.selectbox("Structure for " + _plain(rows[pick].label), list(available),
                format_func=lambda key: available[key][0]["label"] + " · " + key[:8],
                index=None, key=f"browser-shortlist-snapshot-{i}")
            if choices[pick]:
                st.caption(available[choices[pick]][0]["note"])
    st.caption("Repeated molecules share one entry. Scores and analysis stay in Data Browser. "
               "You can choose a tool or pipeline after saving.")
    with st.form("browser-shortlist-save-dataset"):
        name = st.text_input("Dataset name", max_chars=80, placeholder="Give this selection a name",
                             key="browser-shortlist-dataset-name")
        save = st.form_submit_button("Create dataset", type="primary", key="browser-shortlist-create",
                                     disabled=not all(choices.values()))
    if save:
        try:
            group = reuse.create(database, user, name, selection, coordinates=coordinates, snapshots=choices)
        except ValueError as exc:
            st.warning(str(exc))
        except ERRORS + (KeyError, TypeError):
            st.warning("Could not save the full selection. Check access and file availability or omit model and pose files.")
        else:
            st.session_state[_CREATED] = group["id"]
            st.rerun(scope="app")


def created(database, user, projects):
    group_id = st.session_state.get(_CREATED)
    if not group_id or not dataset_handoff_ui.writable(database):
        return
    try:
        group = database.group(group_id, user)
    except ERRORS:
        st.session_state.pop(_CREATED, None)
        return
    with st.container(border=True, key="shortlist-dataset"):
        with st.container(horizontal=True, vertical_alignment="center"):
            st.markdown(f"**Saved to Datasets** · {_plain(group['name'])}", width="stretch")
            st.button("", type="tertiary", icon=":material/close:", help="Dismiss",
                      key="browser-shortlist-dismiss", on_click=st.session_state.pop, args=(_CREATED, None))
        with st.container(horizontal=True):
            st.button("Open dataset", key="browser-shortlist-open-dataset", icon=":material/folder_open:",
                      on_click=open_datasets, args=(st.session_state,), kwargs={"group_id": group_id})
            dataset_handoff_ui.buttons(database, user, projects, group_id)
