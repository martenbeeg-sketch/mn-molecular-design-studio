"""Launch comparisons from exact picks while leaving the working list intact."""
from __future__ import annotations

import sqlite3

import streamlit as st

from . import browser_shortlist as lists
from .browser_home_ui import _launch, _plain

_ERRORS = (OSError, sqlite3.Error, ValueError, KeyError, TypeError)


def _studies(checked):
    _launch("ensemble")
    st.session_state["browser-shortlist-return"] = True
    st.session_state["data-browser-ensemble"] = {
        "checked": [p.key.removeprefix("result:") for p in checked],
        "compare": True, "from_shortlist": True,
    }


def _models(database, user, filters, items, checked):
    from . import protein_scope_ui
    from .browser_home_index import DEFAULT_FILTERS
    from .data_browser_ui import _cache

    cache = _cache(database)
    options = {**DEFAULT_FILTERS, **filters}
    if st.session_state.get("data-browser-indexed-history"):
        options["collection"] = "all"
    try:
        index = cache.get_index(database, user, **options)
        entries = lists.comparison_models(checked, items, cache, database, index)
    except _ERRORS:
        entries = []
    if len(entries) != len(checked):
        st.warning("One of the saved models or its evaluation changed. Reopen it in ProteinScope to check the version.")
        return
    selection = {"selected": [e["id"] for e in entries], "versions": {}}
    protein_scope_ui.compare(database, user, cache, index, options, entries, selection)


def _measurements(rows):
    from .small_molecule_scope import MEASURES

    table = []
    labels = {"H-bonds": "H-bond residues", "Interactions": "Contact residues"}
    for field in ("Score", "PoseBusters", *MEASURES):
        record = {"Measurement": labels.get(field, field)}
        for letter, row in zip("ABCD", rows):
            value = row.get(field)
            text = f"{value:.5g}" if isinstance(value, float) else str(value)
            if field == "Score":
                text = f"{text} {row.get('unit') or ''}".strip()
            record[letter] = text if value is not None else "—"
        table.append(record)
    return table


@st.dialog("Compare saved poses", width="large")
def _poses(database, user, filters, checked):
    from . import screening_browser_ui as browser, screening_index as screening
    from .small_molecule_scope_ui import _thumbnail

    try:
        groups = {}
        if (any(p.kind == "screen" for p in checked)
                and database.root.resolve() == (screening.app_home() / "database").resolve()):
            ready, _, _ = screening.campaigns(database.root, user, filters)
            groups = {"visible": ready}
        poses = lists.resolve_poses(checked, groups, database, user, filters, measurements=True)
    except _ERRORS:
        poses = {}
    if len(poses) != len(checked):
        st.warning("A selected pose changed or is no longer available. Return to your shortlist and check the selection.")
        return
    show_3d = st.toggle("Show original poses in Mol*", key="browser-shortlist-3d")
    cells = []
    for letter, (pick, row) in zip("ABCD", poses.items()):
        if not cells:
            cells = st.columns(2 if show_3d else len(poses))
        with cells.pop(0):
            info = lists._docking_row(row, pick)
            st.markdown(f"**{letter} · {_plain(info.label)}**")
            st.caption(_plain(info.detail))
            if row.get("status"):
                st.caption("Recorded status · " + _plain(str(row["status"])))
            if show_3d:
                try:
                    prefix = "shortlist-" + letter + "-"
                    if pick.kind == "screen":
                        browser._pose(row, user, show=True, prefix=prefix, height=328)
                    else:
                        browser._original(database, user, None, row, prefix)
                except _ERRORS:
                    st.warning("This pose could not be verified.")
            elif image := _thumbnail(row["identity"][1]):
                st.image(image, width=240)
            else:
                st.caption("Compound drawing unavailable")
    st.dataframe(_measurements(poses.values()), width="stretch", hide_index=True)
    st.caption("Each column shows the measurements imported with that pose. A dash means no value was reported. "
               "Scores can use different scales. Open a pose in Small Molecule Scope for later analyses.")


def actions(database, user, filters, items, rows, checked):
    kind = lists.comparison_kind(checked, rows, items)
    if kind:
        if st.button("Compare " + kind, type="primary", key="browser-shortlist-compare", icon=":material/compare:",
                     on_click=_studies if kind == "studies" else None, args=(checked,) if kind == "studies" else ()):
            if kind == "models":
                _models(database, user, filters, items, checked)
            elif kind == "poses":
                _poses(database, user, filters, checked)
    return kind
