"""Shared selection mode for the Datasets browser in tools and pipeline steps."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import sqlite3

import streamlit as st

from mn_molecular_design_studio.dataset_structure_input import COORDINATE_FORMATS, DatasetFile
from mn_molecular_design_studio import dataset_inventory as inventory, datasets


def library():
    root = os.environ.get("MDS_DATA_BROWSER_DATABASE_ROOT", "").strip()
    if root:
        from mn_molecular_design_studio.data_browser import ReadOnlyLibrary
        return ReadOnlyLibrary(Path(root))
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    return MolecularDatabase()


def in_scope(group, user, project_id):
    return (not group["project_id"] and group["owner_id"] == user["id"]) or (
        bool(project_id) and project_id in datasets.project_references(group))


def _datasets(database, user, project_id, *, cache=None):
    return {g["id"]: g for g in datasets.catalog(database, user, summary_cache=cache)
            if (project_id is None or in_scope(g, user, project_id)) and g["molecule_count"]}


def options(database, user, project_id, kind, query="", selected=(), *, formats=COORDINATE_FORMATS, limit=200,
            dataset_id="", only_selected=False, cache=None, offset=0, groups=None, structure_id=""):
    """Keep the selected membership's name, components and representation together."""
    if groups is None:
        groups = _datasets(database, user, project_id, cache=cache)
    if not groups or (dataset_id and dataset_id not in groups):
        return {}
    coordinates = kind == "structure"
    captured = [k for k, g in groups.items() if inventory.filtered_project_inputs(g)]
    results = [k for k, g in groups.items() if g["source_kind"] == "results"]
    args = {"captured": json.dumps(captured), "results": json.dumps(results), "dataset": dataset_id,
            "only_selected": only_selected, "groups": json.dumps(list(groups)), "formats": json.dumps(list(formats)),
            "query": "%" + query.strip().lower() + "%", "selected": json.dumps(list(selected)),
            "offset": offset, "structure_id": structure_id, "limit": limit + len(selected), "kind": kind}
    if coordinates:
        identifier = "s.id"
        columns = "s.id AS structure_id, s.format, s.label, s.context"
        join = "JOIN molecule_structures s ON s.group_id=mm.group_id AND s.molecule_id=mm.molecule_id"
        condition = f"""
            (mm.group_id IN (SELECT value FROM json_each(:results)) OR ({inventory.INPUT_COORDINATES}))
            AND (mm.group_id NOT IN (SELECT value FROM json_each(:captured)) OR ({inventory.PROJECT_REPRESENTATION}))
            AND (:structure_id = '' OR s.id = :structure_id)
            AND lower(s.format) IN (SELECT value FROM json_each(:formats))
            AND json_extract(s.context, '$.structural_reference') IS NOT 0
            AND json_extract(mm.metadata, '$.target_identity_type') IS NOT 'sequence_only'
            AND instr(lower(s.path),'idr_sequence_carrier')=0"""
        search = "s.label || ' ' || coalesce(json_extract(s.context,'$.source_filename'),'') || ' ' || " + inventory.ACCESSION_SEARCH
    else:
        identifier = "mm.group_id || '/' || mm.molecule_id"
        columns = "NULL AS structure_id"
        join = ""
        if kind == "small_molecule":
            condition = """json_array_length(mm.components)=1
                AND json_extract(mm.components,'$[0].type')='small_molecule'
                AND coalesce(json_extract(mm.components,'$[0].smiles'),'')<>''"""
        else:
            condition = """EXISTS (SELECT 1 FROM json_each(mm.components) c
                WHERE json_extract(c.value,'$.type')=:kind
                AND coalesce(json_extract(c.value,'$.sequence'),'')<>'')"""
        condition += f" AND (mm.group_id NOT IN (SELECT value FROM json_each(:captured)) OR ({inventory.PROJECT_MEMBER}))"
        search = "mm.components || ' ' || coalesce(json_extract(mm.metadata,'$.compound_id'), '')"
    with database.connection() as connection:
        rows = connection.execute(f"""
            SELECT {identifier} AS choice, mm.group_id, mm.molecule_id, mm.name, mm.metadata, mm.components,
                   m.type, {inventory.member_kind_sql()} AS member_kind, {columns},
                   {identifier} IN (SELECT value FROM json_each(:selected)) AS picked
            FROM molecule_members mm JOIN molecule_groups g ON g.id=mm.group_id
            JOIN molecules m ON m.id=mm.molecule_id {join}
            WHERE mm.group_id IN (SELECT value FROM json_each(:groups)) AND ({condition})
              AND (picked OR (NOT :only_selected AND (:dataset = '' OR mm.group_id=:dataset)
                   AND lower(mm.name || ' ' || g.name || ' ' || {search}) LIKE :query))
            ORDER BY picked DESC, mm.name COLLATE NOCASE, choice LIMIT :limit OFFSET :offset
        """, args).fetchall()
    result = {}
    for row in rows:
        item = {"id": row["choice"], "name": row["name"], "molecule_id": row["molecule_id"],
                "group_id": row["group_id"], "type": row["type"], "member_kind": row["member_kind"],
                "metadata": json.loads(row["metadata"] or "{}"), "components": json.loads(row["components"])}
        if coordinates:
            context = json.loads(row["context"] or "{}")
            name = Path(context.get("source_filename") or (row["name"] + "." + row["format"])).stem
            item.update(filename=name+"."+row["format"], structure_id=row["structure_id"])
            metadata = item["metadata"]
            item["accession"] = inventory.structure_accession(context, metadata)
            item["details"] = {"Version": (context.get("input_version") or {}).get("label") or row["label"],
                               "Format": row["format"].upper()}
            item["structures"] = [{"id": row["structure_id"], "label": row["label"], "context": context}]
            item["docking_box"] = metadata.get("docking_box")
            detail = " · ".join(filter(None, [inventory.structure_accession(context, metadata),
                                               row["label"], row["format"].upper()]))
        elif kind == "small_molecule":
            item["smiles"] = item["components"][0]["smiles"]
            detail = item["smiles"][:40]
        else:
            chains = [str(c.get("sequence") or "").strip().upper() for c in item["components"]
                      if c["type"] == kind]
            if not all(chains):
                continue
            item["sequence"] = ":".join(chains)
            detail = " + ".join(str(len(chain)) for chain in chains) + (" aa" if kind == "protein" else " nt")
        item["label"] = " · ".join(dict.fromkeys([row["name"], detail, groups[row["group_id"]]["name"]]))
        result[row["choice"]] = item
    return result


def _import_new(key, kind, project_id):
    from mn_molecular_design_studio.navigation import request_dataset_import

    _finish(key)
    source = {"structure": "structure", "small_molecule": "compound"}.get(kind, "sequence")
    request_dataset_import(st.session_state, source, project_id=project_id or "", return_to="Workflow setup")


def _finish(key, selection=None):
    if selection is not None:
        st.session_state[key+"-dataset-picked"] = selection
    st.session_state[key+"-datasets"] = False


# Streamlit does not support a nested dialog in the step editor. Keep the native
# popover's close behaviour and size just this browser independently of its button.
_BROWSER_STYLE = """
<style>
[data-testid="stPopoverBody"]:has(.studio-dataset-browser) {
    position: fixed !important;
    inset: 50% auto auto 50% !important;
    transform: translate(-50%, -50%) !important;
    width: min(96vw, 1320px) !important;
    min-width: 0 !important;
    max-width: 96vw !important;
    max-height: 92vh !important;
    overflow: auto;
    box-shadow: 0 0 0 100vmax #14251e59, 0 12px 64px #162c233b;
    padding: 1.25rem !important;
}
[data-testid="stElementContainer"]:has(.studio-dataset-browser) { display:none; }
</style>
<div class="studio-dataset-browser"></div>
"""


def _folders(database, groups, kind, key, draft):
    from mn_molecular_design_studio.datasets_ui import folder_choices, render_tree

    st.markdown("### Browse datasets")
    search = st.text_input("Find a dataset", placeholder="Dataset, PDB ID or structure name…",
                           key=key+"-find-dataset").strip()
    order = "Input type"
    if kind == "structure":
        order = st.selectbox("Organise folders", ["Input type", "PDB ID"], key=key+"-order")
    labels = datasets.display_labels(list(groups.values()), [])
    folders = [dict(group, display_label=labels[group["id"]]) for group in groups.values()]
    visible, lookup, nodes, choices = folder_choices(database, folders, search, order, surface={})
    if not visible:
        st.caption("No datasets match this search.")
        return {}, {}
    for node in nodes:
        for folder in node.get("children", ()):
            if "count" in folder:
                folder["countLabel"] = "member" if folder["count"] == 1 else "members"
    if len(lookup) > 1:
        nodes.insert(0, {"id": "all", "label": "All datasets"})
        choices["all"] = {}
    selected = draft.get("node")
    if selected not in choices:
        selected = next((i for i, g in choices.items() if g.get("group_id") == draft.get("group")),
                        "all" if "all" in choices else next(iter(choices), ""))
    with st.container(height=300, border=False):
        event = render_tree(nodes, selected_id=selected, expanded_ids=[n["id"] for n in nodes],
                            label="Datasets", key=key+"-tree")
    if event and event.get("token") != draft.get("event"):
        draft["event"] = event["token"]
        if event.get("selectedId") in choices:
            selected = event["selectedId"]
    draft["node"] = selected
    entry = choices.get(selected, {})
    st.caption(f"{len(visible):,} dataset" + ("s" if len(visible) != 1 else ""))
    return lookup, entry


def _change_page(key, delta):
    st.session_state[key+"-dataset-draft"]["page"] += delta


def _members(database, user, project_id, kind, key, formats, multiple, groups, entry, draft):
    from mn_molecular_design_studio.datasets_ui import member_table

    group_id = entry.get("group_id", "")
    query = st.text_input("Find a member", placeholder="Compound ID, name, sequence or SMILES…",
                          key=key+"-query").strip()
    context = (tuple(groups), group_id, entry.get("structure_id"), query)
    if draft.get("context") != context:
        draft.update(context=context, page=0)
    page_size = 100
    records = options(database, user, project_id, kind, query, formats=formats, groups=groups,
                      dataset_id=group_id, structure_id=entry.get("structure_id", ""),
                      limit=page_size+1, offset=draft["page"]*page_size)
    more = len(records) > page_size
    if more:
        records.popitem()
    if more or draft["page"]:
        with st.container(horizontal=True, vertical_alignment="center"):
            st.button("Previous", key=key+"-prev", disabled=not draft["page"],
                      on_click=_change_page, args=(key, -1))
            st.caption(f"Page {draft['page'] + 1}")
            st.button("Next", key=key+"-next", disabled=not more,
                      on_click=_change_page, args=(key, 1))
    if not records:
        st.info("No compatible members here. Try another dataset or search.")
        return None
    if not group_id:
        for record in records.values():
            record.setdefault("details", {})["Dataset"] = groups[record["group_id"]]["display_label"]
    with st.container(horizontal=True):
        if multiple and st.button("Select page", key=key+"-select-page"):
            draft["ids"] = list(dict.fromkeys([*draft["ids"], *records]))
            draft["revision"] += 1
        if st.button("Clear all", key=key+"-clear"):
            draft["ids"] = []
            draft["revision"] += 1
    signature = hashlib.sha256(repr((context, list(records), draft["revision"])).encode()).hexdigest()[:16]
    picked = member_table(
        list(records.values()), draft["ids"], multiple=multiple, max_height=340,
        accessions={i: r.get("accession", "") for i, r in records.items()},
        key=f"{key}-members-{signature}",
    )
    # A table event describes only the visible page. Retain the pick order across folders and searches.
    selected = set(picked)
    previous = [i for i in draft["ids"] if i not in records or i in selected]
    draft["ids"] = picked[-1:] if picked and not multiple else list(dict.fromkeys(previous + picked))
    focus = picked[-1] if picked else next(iter(records))
    return records[focus]


def _preview(database, user, groups, record, key):
    from mn_molecular_design_studio.datasets_ui import render_components

    if not record:
        st.caption("Choose a member to inspect its details.")
        return
    group = groups[record["group_id"]]
    st.markdown("### " + record["name"])
    st.caption(group["name"] + " · " + inventory.MEMBER_LABELS.get(record["member_kind"], record["member_kind"]))
    if record.get("structure_id"):
        from mn_molecular_design_studio.data_browser_ui import _render_structure

        view = datasets.DatasetView(database, group["id"], saved_results=group["source_kind"] == "results")
        _render_structure(view, user, record, record["structure_id"], select_structure=False, preview_key=key+"-preview-")
    render_components({**record, "structures": record.get("structures", [])})


def _browse(database, user, project_id, kind, label, key, formats, multiple, current, allow_whole, cache):
    st.html(_BROWSER_STYLE)
    title, use, cancel = st.columns([5, 2, 1], vertical_alignment="center")
    title.subheader("Datasets")
    title.caption(label + (" · Select one or more rows" if multiple else " · Select one row"))
    cancel.button("Cancel", key=key+"-back", on_click=_finish, args=(key,), width="stretch")
    groups = _datasets(database, user, project_id, cache=cache) if database.path.is_file() else {}
    if kind == "small_molecule":
        groups = {k: g for k, g in groups.items() if "small_molecule" in g["member_kinds"]}
    elif kind != "structure" or set(formats) <= set(COORDINATE_FORMATS):
        groups = {k: g for k, g in groups.items() if set(g["member_kinds"]) != {"small_molecule"}}
    if not groups:
        st.info("No matching datasets. Import the inputs in Datasets first.")
        return
    draft = st.session_state.setdefault(key+"-dataset-draft", {
        "ids": list(current.get("ids", [])), "group": current.get("group", ""), "revision": 0,
    })
    if draft["ids"]:
        valid = options(database, user, project_id, kind, selected=draft["ids"], formats=formats,
                        groups=groups, only_selected=True)
        if set(draft["ids"]).difference(valid):
            st.warning("Some entries are no longer available. Review your selection.")
            draft["ids"] = [i for i in draft["ids"] if i in valid]
        if "node" not in draft and valid:
            draft["group"] = next(iter(valid.values()))["group_id"]
    if any(g["source_kind"] == "results" for g in groups.values()):
        sources = ["Imported data", "Data from results"]
        initial = groups.get(draft["group"], {}).get("source_kind") == "results"
        if all(g["source_kind"] == "results" for g in groups.values()):
            initial = True
        source = st.segmented_control("Dataset source", sources, default=sources[int(initial)],
                                      key=key+"-source", label_visibility="collapsed")
        groups = {k: g for k, g in groups.items() if (g["source_kind"] == "results") == (source == sources[1])}
    left, middle, right = st.columns([26, 44, 30], gap="medium")
    with left:
        lookup, entry = _folders(database, groups, kind, key, draft)
    group = lookup.get(entry.get("group_id"))
    whole = False
    with middle:
        st.markdown("### " + (entry.get("name") or (group["display_label"] if group else "All datasets")))
        if allow_whole and group and group["category"] == "Small-molecule libraries":
            whole = st.checkbox("Use whole dataset", value=current.get("group") == group["id"],
                                key=key+"-whole-"+group["id"])
        focus = _members(database, user, project_id, kind, key, formats, multiple, lookup, entry, draft) if lookup else None
        if whole:
            count = group["molecule_count"]
            selection = {"group": group["id"]}
            if count > 100_000:
                st.warning("Choose up to 100,000 compounds at a time.")
                selection = {}
            st.caption(f"All {count:,} compounds in this dataset will be used.")
        else:
            count = len(draft["ids"])
            selection = {"ids": draft["ids"]} if count else {}
            st.caption(f"{count:,} selected across all datasets")
    with right:
        _preview(database, user, lookup, focus, key)
    use.button(f"Use selection ({count:,})" if multiple else "Use selection", type="primary",
               key=key+"-use", disabled=not selection, on_click=_finish, args=(key, selection), width="stretch")


def pick_members(kind, label, *, key, project_id, multiple=False, formats=COORDINATE_FORMATS,
                 user=None, database=None, initial_id="", allow_whole=False, help=None):
    """Return confirmed member records or an entire authorized compound dataset."""
    user = user or st.session_state.get("_molecular_database_user")
    formats = tuple(str(fmt).lower().lstrip(".") for fmt in formats)
    st.markdown(f"**{label}**")
    popup = st.popover("Choose from datasets", icon=":material/folder_open:", key=key+"-datasets",
                       on_change="rerun", width="stretch", disabled=not user, help=help)
    if not popup.open:
        st.session_state.pop(key+"-dataset-draft", None)
    if not user:
        st.caption("Sign in to choose from Datasets.")
        return [], None
    scope = (user["id"], project_id, kind, formats, multiple)
    if st.session_state.get(key+"-dataset-scope") != scope:
        st.session_state[key+"-dataset-scope"] = scope
        st.session_state.pop(key+"-dataset-picked", None)
        st.session_state.pop(key+"-dataset-draft", None)
    current = st.session_state.get(key+"-dataset-picked", {"ids": [initial_id]} if initial_id else {})
    if not current and not popup.open:
        return [], None
    database = database or library()
    cache = st.session_state.setdefault("datasets-summary-cache", {})
    if popup.open:
        with popup:
            _browse(database, user, project_id, kind, label, key, formats, multiple, current, allow_whole, cache)
            if st.session_state.get("page") == "Workflow setup":
                from mn_molecular_design_studio.database_actions_ui import read_only_workspace

                st.button("Import new data in Datasets", icon=":material/upload:", key=key+"-import",
                          disabled=read_only_workspace(), on_click=_import_new, args=(key, kind, project_id))
    # Resolve again in the current user's scope, even after the popup closes.
    if current:
        st.button("Remove selection", key=key+"-remove", on_click=_finish, args=(key, {}))
    if group_id := current.get("group"):
        group = _datasets(database, user, project_id, cache=cache).get(group_id)
        if allow_whole and group and group["category"] == "Small-molecule libraries":
            st.caption(f"{group['name']} · {group['molecule_count']:,} compounds")
            return [], group_id
        st.warning("This dataset is no longer available. Choose another dataset.")
        return [], None
    ids = current.get("ids", [])
    if not ids:
        return [], None
    records = options(database, user, project_id, kind, selected=ids, formats=formats, only_selected=True, cache=cache)
    if set(ids).difference(records):
        st.warning("A selected member is no longer available. Choose the inputs again.")
        return [], None
    st.caption(" · ".join(records[i]["label"] for i in ids[:2]) + (f" · +{len(ids)-2:,} more" if len(ids) > 2 else ""))
    return [records[i] for i in ids], None


def choose(kind, label, *, user=None, database=None, include_metadata=False, **kwargs):
    try:
        user = user or st.session_state.get("_molecular_database_user")
        records, _ = pick_members(kind, label, user=user, database=database, **kwargs)
        if kind == "structure" and records:
            database = database or library()
            files = [DatasetFile(row["filename"], database.structure_file(user, row["structure_id"]),
                                 row["molecule_id"], row["structure_id"]) for row in records]
            return list(zip(files, records)) if include_metadata else files
        return records
    except (OSError, sqlite3.Error, ValueError) as exc:
        st.error(f"Could not open Datasets. {exc}")
        return []
