"""Inspect PeSTo predictions on their source Dataset coordinates."""

import io
import json

import pandas as pd
import streamlit as st

from mn_molecular_design_studio import auth, job_catalog
from mn_molecular_design_studio.cluster import config
from mn_molecular_design_studio.database_actions_ui import read_only_workspace
from mn_molecular_design_studio.dataset_surface_analysis import SURFACE_TOOLS, pipeline_reference
from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer import molstar_custom_component
from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer.dataclasses import StructureVisualization
from mn_molecular_design_studio.engine.workflow_engine.core.jobs import read_json
from mn_molecular_design_studio.engine.workflow_engine.core.structures import STANDARD_PROTEIN_RESIDUES, residue_inventory
from mn_molecular_design_studio.evaluations import file_digest
from mn_molecular_design_studio.project_lifecycle import project_writable
from mn_molecular_design_studio.runtime import runs_root
from mn_molecular_design_studio.surface_ui import _SCORE_COLOR_PARAMS, _normalized_score_table, _pdb_with_residue_scores
from mn_molecular_design_studio.target_editor import _hotspot_pairs, _hotspot_text

_PESTO_MODES = {"protein": "Protein interface", "ligand": "Ligand binding"}
_PESTO_SCORE_FILE = "artifacts/pesto/output/pesto_residue_scores.csv"
_MAX_SCORE_BYTES = 2 * 1024 * 1024


def _score_bytes(user, link):
    group, run_id = link["task_group"], link["run_id"]
    if group != "detection" or not run_id or "/" in run_id or run_id in (".", ".."):
        raise ValueError("Invalid prediction run reference.")
    if link["workstation"] != config.identity():
        from mn_molecular_design_studio.cluster.ui import _fetch_remote_artifact_bytes

        return _fetch_remote_artifact_bytes(
            config.job_id(link["workstation"], f"{group}/{run_id}"), _PESTO_SCORE_FILE,
            st.session_state.get("studio-session-token") or "development-mode",
            "dataset-surface-transfer-" + link["id"], "PeSTo residue scores",
            max_bytes=_MAX_SCORE_BYTES,
        )
    job = job_catalog.get_job_access_record(group, run_id)
    if not job or job["project_id"] != link["project_id"]:
        raise ValueError("The linked prediction run is unavailable.")
    auth.require_job_access(user, job)
    detection = (runs_root() / group).resolve()
    root = (detection / run_id).resolve()
    path = (root / _PESTO_SCORE_FILE).resolve()
    if root.parent != detection or not path.is_relative_to(root):
        raise ValueError("Invalid prediction score path.")
    params = read_json(root / "input.json").get("params") or {}
    if (read_json(root / "metadata.json").get("tool") != "pesto"
            or (params.get("interface") or params.get("pesto_interface") or params.get("mode")) != link["mode"]):
        raise ValueError("The saved score file does not match the linked prediction mode.")
    with path.open("rb") as stream:
        return stream.read(_MAX_SCORE_BYTES + 1)


def _score_table(content, coordinate_ids):
    if len(content) > _MAX_SCORE_BYTES:
        raise ValueError("The score table exceeds the Dataset preview limit.")
    raw = pd.read_csv(io.BytesIO(content), dtype=str, keep_default_na=False)
    normalized = _normalized_score_table(raw, "pesto", None)
    if normalized is None:
        raise ValueError("The score table contains no residue predictions.")
    available = normalized[
        normalized["Score"].between(0, 1)
        & pd.Series(list(zip(normalized["Chain"], normalized["Residue"])), index=normalized.index).isin(coordinate_ids)
    ]
    if available.empty:
        raise ValueError("The score table has no matching residues in this structure.")
    return available


def _picked_id(value):
    """Use exact author IDs. An insertion must never select the base residue."""
    if isinstance(value, str):
        value = json.loads(value)
    pick = value.get("residuePick") if isinstance(value, dict) else None
    if not pick or not pick.get("eventId"):
        return None, None
    chain = str(pick.get("chainId", "")).strip() or "_"
    insertion = str(pick.get("insertionCode") or "").strip()
    if insertion in (".", "?"):
        insertion = ""
    return pick["eventId"], (chain, f"{pick.get('residueNumber')}{insertion}")


def _hotspot_graph(record, structure_id, path, chosen_pairs, chains):
    from mn_molecular_design_studio.pipeline_graph import new_graph

    graph = new_graph("blank")
    target = next(node for node in graph["nodes"] if node["data"]["kind"] == "target")
    graph.update(name=f"{record['name']} · Surface hotspots", nodes=[target])
    target["data"]["params"].update(
        target_pdb=str(path), target_chains=",".join(sorted(chains)),
        hotspots=_hotspot_text(chosen_pairs), target_source_molecule_id=record["id"],
        target_source_structure_id=structure_id,
    )
    return graph


def render_surface_results_links(links):
    if not links:
        return
    with st.expander("Surface prediction runs"):
        for link in links:
            label = SURFACE_TOOLS.get(link["tool"], link["tool"])
            mode = _PESTO_MODES.get(link.get("mode"), link.get("mode", ""))
            chains = ", ".join(link.get("target_chains") or [])
            st.caption(" · ".join(filter(None, (label, mode, f"Chains {chains}" if chains else ""))))
            if st.button("Open pipeline results", key="dataset-surface-" + link["id"]):
                from mn_molecular_design_studio.cluster.ui import _navigate_to_job_details

                _navigate_to_job_details(pipeline_reference(link))


def render_surface_overlay(user, record, structure_id, path, height, links, projects, *, database=None):
    latest = {}
    for link in links:
        if link["tool"] == "pesto" and link.get("mode") in _PESTO_MODES:
            latest.setdefault(link["mode"], link)
    if not latest or path.suffix.lower() not in {".pdb", ".ent"}:
        return False

    st.markdown("#### Surface predictions")
    digest = file_digest(path)
    pdb = path.read_text(encoding="utf-8", errors="replace")
    inventory = residue_inventory(pdb)
    coord_ids = {
        (row["chain"] or "_", f"{row['residue_number']}{row['insertion_code']}")
        for row in inventory if row["resname"] in STANDARD_PROTEIN_RESIDUES
    }
    tables = {}
    waiting = False
    for mode, link in latest.items():
        try:
            if not digest or link["source_structure_digest"] != digest:
                raise ValueError("The saved coordinates differ from the analyzed structure.")
            content = _score_bytes(user, link)
            if content is None:
                waiting = True
            else:
                tables[_PESTO_MODES[mode]] = _score_table(content, coord_ids)
        except (OSError, ValueError, PermissionError) as exc:
            st.warning(f"{_PESTO_MODES[mode]} preview unavailable. {exc}")
    if waiting:
        st.button("Refresh prediction scores", key=f"dataset-surface-refresh-{structure_id}")
    if not tables:
        return False

    from mn_molecular_design_studio.data_browser import ReadOnlyLibrary
    from mn_molecular_design_studio.target_residue_numbering import coordinate_to_author_ids
    from mn_molecular_design_studio.target_residue_numbering_database import saved_target_residue_numbering

    try:
        library = database or ReadOnlyLibrary()
        numbering = saved_target_residue_numbering(library, user, digest) if library.path.is_file() else None
    except (OSError, ValueError) as exc:
        st.caption(str(exc))
        numbering = None
    author_ids = coordinate_to_author_ids(numbering) if numbering else {}
    if numbering:
        st.caption(f"Author numbering · {numbering['reference_label']}")

    key = f"dataset-surface-{structure_id}-{digest[:12]}"
    viewer = key + "-viewer"
    select_key = key + "-hotspots"
    mode = st.segmented_control(
        "PeSTo score view", [label for label in _PESTO_MODES.values() if label in tables] + ["Structure"],
        default=next(label for label in _PESTO_MODES.values() if label in tables),
        selection_mode="single", key=key + "-mode",
    )
    scored_ids = set().union(*(set(zip(table["Chain"], table["Residue"])) for table in tables.values()))
    ambiguous = {(chain, residue[:-1]) for chain, residue in coord_ids if residue[-1:].isalpha()}
    selectable = {}
    for chain, residue in scored_ids - ambiguous:
        label = f"{chain}{residue}"
        parsed = _hotspot_pairs(label)
        if residue.isdecimal() and parsed == {(chain, int(residue))}:
            selectable[(chain, residue)] = label

    previous = st.session_state.get(select_key, [])
    allowed = sorted(selectable.values(), key=lambda label: next(iter(_hotspot_pairs(label))))
    pending_selection = set(st.session_state.pop(key + "-pending-selection", previous))
    selected = [label for label in allowed if label in pending_selection]
    if selected != previous:
        st.session_state[select_key] = selected
    table = tables.get(mode)
    st.caption("Blue to red shows low to high scores on a fixed 0–1 scale. Blue also covers residues without scores."
               if table is not None else "Original structure colored by chain.")
    st.caption("Click a scored residue to add or remove it from the hotspot selection.")
    value = molstar_custom_component(
        [StructureVisualization(
            pdb=_pdb_with_residue_scores(pdb, table, maximum=1) if table is not None else pdb,
            color="uncertainty" if table is not None else "chain-id",
            color_params=_SCORE_COLOR_PARAMS if table is not None else None,
            representation_type="cartoon", highlighted_selections=selected,
        )],
        key=viewer, height=height, show_controls=True, show_structure_tools=False, pick_residue=True,
    )
    event_id, identity = _picked_id(value)
    if event_id and st.session_state.get(key + "-pick") != event_id:
        st.session_state[key + "-pick"] = event_id
        if label := selectable.get(identity):
            st.session_state[key + "-pending-selection"] = sorted(set(selected) ^ {label})
            st.rerun()
    author_options = {native: author_ids.get(residue, native) for residue, native in selectable.items()}
    chosen = st.multiselect("Selected hotspots", allowed, key=select_key, format_func=author_options.get,
                            placeholder="Click residues above or choose by residue ID")
    if len(selectable) < len(scored_ids):
        st.caption("Hotspot transfer supports unambiguous chain and residue numbers without insertion codes.")
    with st.expander("Residue scores"):
        comparison = pd.concat(
            [frame.set_index("Residue ID")["Score"].rename(label) for label, frame in tables.items()], axis=1,
        )
        if author_ids:
            author_by_native = {chain + residue: author for (chain, residue), author in author_ids.items()}
            comparison.insert(0, "Author residue", [author_by_native.get(label, "") for label in comparison.index])
        st.dataframe(comparison.sort_values(list(tables), ascending=False),
                     column_config={label: st.column_config.NumberColumn(format="%.3f") for label in tables},
                     width="stretch")

    if chosen and not read_only_workspace():
        from . import tool_presets_ui
        preset = tool_presets_ui.current_preset(user)
        if preset is not None and "target" not in preset["nodes"]:
            return True
        names = {project["id"]: project["name"] for project in projects if project_writable(project)}
        preferred = next((link["project_id"] for link in latest.values() if link["project_id"] in names), None)
        from .project_context import current
        preferred = preferred or (current(st.session_state) if current(st.session_state) in names else None)
        project = st.selectbox("Pipeline project", list(names), index=list(names).index(preferred) if preferred else None,
                               format_func=names.get, key=key + "-project")
        if st.button("Use hotspots in new pipeline", type="primary", key=key + "-pipeline", disabled=not project):
            from mn_molecular_design_studio.pipeline_graph_ui import open_capability_graph

            try:
                auth.require_project_access(user, project)
                if file_digest(path) != digest:
                    raise ValueError("The Dataset coordinates changed. Reopen this structure to select hotspots.")
                pairs = _hotspot_pairs(",".join(chosen))
                chains = {chain for chain, _ in pairs}
                chains.update(chain for link in latest.values() for chain in link.get("target_chains", []))
                graph = _hotspot_graph(record, structure_id, path, pairs, chains)
            except (OSError, ValueError, PermissionError) as exc:
                st.error(str(exc))
            else:
                open_capability_graph(graph, project_id=project)
    return True
