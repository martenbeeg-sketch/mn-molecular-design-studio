"""Show only registered systems, static coordinates and explicitly linked observations."""
from __future__ import annotations

import json

import streamlit as st

from .bioemu_ensemble import MODES
from .browser_home_ui import _plain
from .data_browser import load_saved_record


def _title(row):
    info = row["bioemu_ensemble"]
    return f"{row['collection']} · System {info['system']} of {info['systems']}"


def list_systems(rows, show):
    search, filter_box = st.columns([2, 1])
    term = search.text_input("Find a BioEmu system", placeholder="Run or system…", key="ensemble-bioemu-search")
    mode = filter_box.selectbox("Mode", ["All modes", *MODES.values()], key="ensemble-bioemu-mode")
    matches = [r for r in rows if term.casefold() in _title(r).casefold() and
               (mode == "All modes" or MODES.get(r["bioemu_ensemble"]["mode"]) == mode)]
    st.caption(f"{len(matches)} of {len(rows)} systems · Each entry contains one static topology. "
               "The samples remain on the workstation that ran BioEmu.")
    if len(matches) > 10:
        pages = list(range((len(matches) + 9) // 10))
        page = st.selectbox("Page", pages, format_func=lambda i: f"{i+1} of {len(pages)}")
        matches = matches[page*10:(page+1)*10]
    for row in matches:
        info = row["bioemu_ensemble"]
        with st.container(horizontal=True, vertical_alignment="center"):
            st.button(_plain(_title(row)), icon=":material/chevron_right:", type="tertiary",
                      key="ensemble-open-" + row["id"], on_click=show, args=(row["id"],), width="stretch")
            st.caption(f"{MODES[info['mode']]} · {info['samples']} samples")


def linked_measurements(database, user, index, row, structure):
    visible = set(database._visible_ids(user, scope="all", collection="all")).intersection(index["groups"])
    if row["group_id"] not in visible:
        return []
    with database.connection() as conn:
        observations = conn.execute(
            "SELECT namespace,created_at,metrics FROM molecule_observations WHERE molecule_id=? "
            "AND group_id IN (SELECT value FROM json_each(?)) "
            "AND (json_extract(context,'$.representation_id')=? OR json_extract(context,'$.source_structure_id')=?) "
            "ORDER BY created_at DESC,id", (row["molecule_id"], json.dumps(sorted(visible)), structure, structure))
        return [{"Analysis": o["namespace"], "Recorded": o["created_at"][:16], "Measurement": name, "Value": str(value)}
                for o in observations for name, value in json.loads(o["metrics"]).items()
                if isinstance(value, (int, float, str))]


def _topology_view(identifier, path, height):
    """Some generated CIFs list every component type as unknown, hiding the cartoon in Mol*."""
    import gemmi
    from .engine.workflow_engine.app.components.molstar_viewer import molstar_custom_component
    from .engine.workflow_engine.app.components.molstar_viewer.dataclasses import StructureVisualization

    document = gemmi.cif.read_file(str(path))
    block = document.sole_block()
    types = block.find_values("_chem_comp.type")
    if not types or not all(value in {".", "?"} for value in types):
        return False
    # Let the viewer recognize standard residues. Keep the saved CIF and its atom table intact.
    block.find_mmcif_category("_chem_comp.").erase()
    molstar_custom_component([StructureVisualization(pdb=document.as_string(), representation_type="cartoon")],
                             key="ensemble-topology-" + identifier, height=height,
                             show_controls=False, show_structure_tools=False)
    return True


def detail(database, user, index, row):
    from .data_browser_ui import render_structure_preview

    record = load_saved_record(database, user, row)
    if not record or len(record["structures"]) != 1:
        st.warning("The saved system is unavailable. Return to the system list.")
        return
    structure = record["structures"][0]
    info = structure["context"].get("bioemu_ensemble")
    if info != row["bioemu_ensemble"] or structure["group_id"] != row["group_id"]:
        st.warning("The system record changed. Refresh the browser.")
        return
    st.subheader(_plain(_title(row)))
    st.caption(" · ".join([MODES[info["mode"]], f"{info['samples']} samples",
                           *([f"{info['lag_ns']:g} ns propagation lag"] if info.get("lag_ns") else [])]))
    view, analysis = st.columns([1.2, 1])
    with view:
        st.markdown("**Saved topology**")
        render_structure_preview(database, user, record, structure["id"], select_structure=False,
                                 render_overlay=_topology_view)
        st.caption("The topology is a static reference. Sample indices do not establish an MD time axis.")
    with analysis:
        st.markdown("**Linked measurements**")
        data = linked_measurements(database, user, index, row, structure["id"])
        if data:
            st.dataframe(data, hide_index=True, width="stretch")
        else:
            st.caption("No measurements are linked to this specific topology.")
        with st.expander("Source and system identity"):
            st.json({"Run": row["run_id"], "Tool": row["tool"], "System folder": info["folder"],
                     "Summary SHA-256": info["summary_sha256"], "Stored structure": structure["id"]})
