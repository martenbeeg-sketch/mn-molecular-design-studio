"""Shared selection mode for the Datasets browser in tools and pipeline steps."""
from __future__ import annotations

import hashlib
from html import escape
import json
import os
from pathlib import Path
import sqlite3

import streamlit as st

from mn_molecular_design_studio.dataset_structure_input import COORDINATE_FORMATS, DatasetFile
from mn_molecular_design_studio import dataset_access, dataset_inventory as inventory, datasets
from mn_molecular_design_studio.datasets import in_scope


_COMPOUND_CONDITION = """json_array_length(mm.components)=1
    AND json_extract(mm.components,'$[0].type')='small_molecule'
    AND coalesce(json_extract(mm.components,'$[0].smiles'),'')<>''"""


def library():
    root = os.environ.get("MDS_DATA_BROWSER_DATABASE_ROOT", "").strip()
    if root:
        from mn_molecular_design_studio.data_browser import ReadOnlyLibrary
        return ReadOnlyLibrary(Path(root))
    from mn_molecular_design_studio.molecular_database import MolecularDatabase
    return MolecularDatabase()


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
            "offset": offset, "structure_id": structure_id, "limit": limit + len(selected), "kind": json.dumps(kind) if isinstance(kind, tuple) else kind}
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
        if isinstance(kind, tuple):
            # An editor imports the entire molecule. Never drop unsupported components silently.
            condition = """json_array_length(mm.components)>0 AND NOT EXISTS (
                SELECT 1 FROM json_each(mm.components) component
                WHERE json_extract(component.value,'$.type') NOT IN (SELECT value FROM json_each(:kind)))"""
        elif kind == "small_molecule":
            condition = _COMPOUND_CONDITION
        else:
            condition = """EXISTS (SELECT 1 FROM json_each(mm.components) c
                WHERE json_extract(c.value,'$.type')=:kind
                AND coalesce(json_extract(c.value,'$.sequence'),'')<>'')"""
        condition += f" AND (mm.group_id NOT IN (SELECT value FROM json_each(:captured)) OR ({inventory.PROJECT_MEMBER}))"
        search = "mm.components || ' ' || coalesce(json_extract(mm.metadata,'$.compound_id'), '')"
    with database.connection() as connection:
        # A picker may outlive its grant. Check the current audience in the
        # same read transaction as the rows, even for prefiltered groups.
        connection.execute("BEGIN")
        args["groups"] = json.dumps(dataset_access.available_inputs(connection, user, groups, project_id))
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
            version = inventory.version_label(context, row["label"])
            item["details"] = {"Version": version,
                               "Format": row["format"].upper()}
            item["structures"] = [{"id": row["structure_id"], "label": version, "context": context, "format": row["format"]}]
            item["docking_box"] = metadata.get("docking_box")
            detail = " · ".join(filter(None, [inventory.structure_accession(context, metadata),
                                               version, row["format"].upper()]))
        elif isinstance(kind, tuple):
            detail = inventory.MEMBER_LABELS.get(row["member_kind"], row["member_kind"])
        elif kind == "small_molecule":
            item["smiles"] = item["components"][0]["smiles"]
            detail = item["smiles"][:40]
        else:
            chains = [str(c.get("sequence") or "").strip().upper() for c in item["components"]
                      if c["type"] == kind]
            if not all(chains):
                continue
            item["sequence_type"] = kind
            item["sequence"] = ":".join(chains)
            detail = " + ".join(str(len(chain)) for chain in chains) + (" aa" if kind == "protein" else " nt")
        item["label"] = " · ".join(dict.fromkeys([row["name"], detail, groups[row["group_id"]]["name"]]))
        result[row["choice"]] = item
    return result


def _import_new(key, kind, project_id):
    from mn_molecular_design_studio.navigation import request_dataset_import

    _finish(key)
    source = "" if isinstance(kind, tuple) else {"structure": "structure", "small_molecule": "compound"}.get(kind, "sequence")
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
    --picker-inset: clamp(.75rem, 2.2vw, 1.25rem);
    padding: 0 var(--picker-inset) var(--picker-inset) !important;
    scroll-padding-top: 7rem;
    overscroll-behavior: contain;
}
/* The picker can span several screens when its three columns stack.
   Keep the same confirmation controls reachable above the member preview. */
[data-testid="stPopoverBody"]:has(.studio-dataset-browser) > [data-testid="stVerticalBlock"] {
    background: inherit;
}
[data-testid="stLayoutWrapper"]:has(> [class*="st-key-picker-actions-"]) {
    position: sticky;
    top: 0;
    z-index: 20;
    background: inherit;
    padding-block: .8rem;
    border-bottom: 1px solid color-mix(in srgb, currentColor 14%, transparent);
}
.studio-picker-title {
    font-size: 1.2rem;
    line-height: 1.3;
    font-weight: 650;
    overflow-wrap: anywhere;
}
.studio-picker-hint {
    margin-top: .12rem;
    font-size: .86rem;
    color: color-mix(in srgb, currentColor 74%, transparent);
}
@media (max-width: 700px) {
    [data-testid="stPopoverBody"]:has(.studio-dataset-browser) {
        scroll-padding-top: 9rem;
    }
    [class*="st-key-picker-actions-"][data-testid="stHorizontalBlock"] {
        display: grid;
        grid-template-columns: minmax(0, 1fr) auto;
        gap: .45rem .65rem;
    }
    [class*="st-key-picker-actions-"] > :first-child { grid-column: 1 / -1; }
    .studio-picker-title { font-size: 1.08rem; }
    [data-testid="stPopoverBody"]:has(.studio-dataset-browser) [data-testid="stButtonGroup"] button {
        padding-inline: .5rem;
    }
}
@media (max-height: 480px) {
    .studio-picker-hint { display: none; }
}
[data-testid="stElementContainer"]:has(.studio-dataset-browser) { display:none; }
/* Keep the table toolbar clear of paging and selection controls. */
[data-testid="stPopoverBody"]:has(.studio-dataset-browser) [data-testid="stDataFrame"] {
    margin-top: 1.4rem;
}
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
        st.caption("No matching datasets. Try All, turn off Owned by me or clear the search.")
        return {}, {}
    if len(lookup) > 1:
        nodes.insert(0, {"id": "all", "label": "All datasets"})
        choices["all"] = {}
    selected = draft.get("node")
    if selected not in choices:
        selected = next((i for i, g in choices.items() if g.get("group_id") == draft.get("group")),
                        "all" if "all" in choices else next(iter(choices), ""))
    with st.container(height=300, border=False):
        event = render_tree(nodes, selected_id=selected, expanded_ids=[n["id"] for n in nodes],
                            label="Datasets", key=key+"-tree", dataset_folders=True)
    if event and event.get("token") != draft.get("event"):
        draft["event"] = event["token"]
        if event.get("selectedId") in choices:
            selected = event["selectedId"]
    draft["node"] = selected
    entry = choices.get(selected, {})
    st.caption(f"{len(visible):,} dataset" + ("s" if len(visible) != 1 else ""))
    return lookup, entry


def _reset_view(key):
    """Clear only the open browser's filters. Keep pending picks and their order."""
    for suffix, value in (("-query", ""), ("-find-dataset", ""), ("-access-mine", False),
                          ("-access-visibility", "all"), ("-source", "Library")):
        if key + suffix in st.session_state:
            st.session_state[key + suffix] = value
    draft = st.session_state[key+"-dataset-draft"]
    draft.update(node="all", group="", page=0, review=False, revision=draft["revision"] + 1)


def _change_page(key, delta, page_key="page"):
    st.session_state[key+"-dataset-draft"][page_key] += delta


def _selection_hint(kind, formats, multiple, group_only, max_items=None):
    if group_only:
        return "Choose one dataset"
    how_many = "One or more" if multiple else "One"
    if multiple and max_items:
        how_many = f"Up to {max_items:,}"
    if kind == "structure":
        labels = {"pdb": "PDB", "ent": "PDB", "cif": "mmCIF", "mmcif": "mmCIF"}
        accepted = dict.fromkeys(labels.get(fmt, fmt.upper()) for fmt in formats)
        noun = "structure" if set(formats) <= set(COORDINATE_FORMATS) else "file"
        return f"{how_many} {noun}{'s' if multiple else ''} · {' or '.join(accepted)}"
    if isinstance(kind, tuple):
        labels = {"protein": "Protein", "dna": "DNA", "rna": "RNA", "small_molecule": "Ligand"}
        return f"{how_many} molecule{'s' if multiple else ''} · " + ", ".join(labels.get(k, k) for k in kind)
    noun = {"protein": "protein sequence", "dna": "DNA sequence", "rna": "RNA sequence",
            "small_molecule": "compound"}.get(kind, "input")
    return f"{how_many} {noun}{'s' if multiple else ''}"


def _display_record(record):
    """Sequence fields receive only the requested chains, even from a saved complex."""
    if "sequence" not in record:
        return record
    kind = record["sequence_type"]
    chains = [component for component in record["components"] if component["type"] == kind]
    return {**record, "member_kind": kind, "components": chains}


def _change_selection(draft, ids, operation):
    if ids != draft["ids"]:
        draft["undo"] = (operation, draft["ids"], set(draft.get("unavailable", ())))
        draft.update(ids=ids, revision=draft["revision"] + 1)


def _undo_selection(key):
    draft = st.session_state[key+"-dataset-draft"]
    _, ids, blocked = draft.pop("undo")
    # Resolve the restored identifiers against current permissions on the next render.
    draft.update(ids=ids, revision=draft["revision"] + 1)
    draft.setdefault("unavailable", set()).update(blocked)


def _undo_button(key, draft):
    if undo := draft.get("undo"):
        st.button("Undo " + undo[0], key=key+"-undo", icon=":material/undo:", type="tertiary",
                  on_click=_undo_selection, args=(key,))


def _exclude(key, identifier):
    draft = st.session_state[key+"-dataset-draft"]
    _change_selection(draft, [i for i in draft["ids"] if i != identifier], "removal")


def _review_selection(key, draft, valid, groups):
    """Page through the entire pending selection in the order the user chose it."""
    from mn_molecular_design_studio.datasets_ui import member_table

    ids = draft["ids"]
    page = draft["review_page"] = min(draft.get("review_page", 0), (len(ids) - 1) // 100)
    shown = ids[page*100:(page+1)*100]
    records = []
    for identifier in shown:
        row = _display_record(valid[identifier])
        records.append(dict(row, details={**row.get("details", {}), "Dataset": groups[row["group_id"]]["name"]}))
    st.markdown(f"### Selected inputs ({len(ids):,})")
    with st.container(horizontal=True):
        if st.button("Back to list", icon=":material/arrow_back:", key=key+"-resume"):
            draft["review"] = False
            st.rerun()
        if len(ids) > 100:
            st.button("Previous", key=key+"-review-prev", disabled=not page,
                      on_click=_change_page, args=(key, -1, "review_page"))
            st.button("Next", key=key+"-review-next", disabled=(page+1)*100 >= len(ids),
                      on_click=_change_page, args=(key, 1, "review_page"))
    if len(ids) > 100:
        st.caption(f"Showing {page*100+1:,}–{page*100+len(shown):,} of {len(ids):,} in selection order.")
    st.caption("Every row is included. Select one to preview or remove it.")
    picked = member_table(records, [], multiple=False, max_height=340,
                          key=f"{key}-review-table-{page}-{draft['revision']}")
    st.button("Remove from selection", disabled=not picked, key=key+"-exclude",
              on_click=_exclude, args=(key, picked[0] if picked else None))
    _undo_button(key, draft)
    return valid[picked[0]] if picked else valid[shown[0]]


def _members(database, user, project_id, kind, key, formats, multiple, groups, entry, draft, actions, *, preview_only=False):
    from mn_molecular_design_studio.datasets_ui import member_table

    group_id = entry.get("group_id", "")
    placeholder = {"structure": "Name, filename or PDB ID", "small_molecule": "Compound ID, name or SMILES",
                   "protein": "Name or sequence", "dna": "Name or sequence", "rna": "Name or sequence"}
    query = st.text_input("Find a member", placeholder=placeholder.get(kind, "Name, sequence or SMILES"),
                          key=key+"-query", persist_state="session").strip()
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
        with st.container(horizontal=True, vertical_alignment="center", gap="xsmall"):
            st.button("Previous", key=key+"-prev", disabled=not draft["page"],
                      on_click=_change_page, args=(key, -1))
            st.caption(f"Page {draft['page'] + 1}", width="content")
            st.button("Next", key=key+"-next", disabled=not more,
                      on_click=_change_page, args=(key, 1))
    if not records:
        st.info("No compatible members here. Try another dataset or search.")
        return None, set()
    if not group_id:
        for record in records.values():
            record.setdefault("details", {})["Dataset"] = groups[record["group_id"]]["display_label"]
    if multiple and not preview_only and actions.button("Select page", key=key+"-select-page"):
        _change_selection(draft, list(dict.fromkeys([*draft["ids"], *records])), "page selection")
    signature = hashlib.sha256(repr((context, list(records), draft["revision"], preview_only)).encode()).hexdigest()[:16]
    picked = member_table(
        [_display_record(row) for row in records.values()], [] if preview_only else draft["ids"],
        multiple=multiple and not preview_only, max_height=340,
        accessions={i: r.get("accession", "") for i, r in records.items()},
        key=f"{key}-members-{signature}",
    )
    if preview_only:
        return records[picked[-1] if picked else next(iter(records))], records.keys()
    # A table event describes only the visible page. Retain the pick order across folders and searches.
    selected = set(picked)
    previous = [i for i in draft["ids"] if i not in records or i in selected]
    ids = picked[-1:] if picked and not multiple else list(dict.fromkeys(previous + picked))
    if ids != draft["ids"]:
        draft.pop("undo", None)
        draft["ids"] = ids
    focus = picked[-1] if picked else next(iter(records))
    return records[focus], records.keys()


def _preview(database, user, groups, record, key, selected):
    from mn_molecular_design_studio.datasets_ui import render_components

    if not record:
        st.caption("Choose a member to inspect its details.")
        return
    group = groups[record["group_id"]]
    st.markdown("### " + record["name"])
    preview = _display_record(record)
    status = "Selected" if selected else "Preview only"
    st.caption(f"{status} · {group['name']} · " + inventory.MEMBER_LABELS.get(preview["member_kind"], preview["member_kind"]))
    if "sequence" in record:
        chains = record["sequence"].split(":")
        units = "aa" if record["sequence_type"] == "protein" else "nt"
        count = " + ".join(str(len(chain)) for chain in chains)
        note = " · Other components are excluded" if len(preview["components"]) < len(record["components"]) else ""
        st.caption(f"{count} {units}{note}")
    unavailable = None
    if record.get("structure_id"):
        from mn_molecular_design_studio.data_browser_ui import _render_structure

        view = datasets.DatasetView(database, group["id"], saved_results=group["source_kind"] == "results")
        st.caption("Version · " + record["details"]["Version"])
        if not _render_structure(view, user, record, record["structure_id"], select_structure=False,
                                 preview_key=key+"-preview-", inspect_dataset=True):
            unavailable = record["structure_id"]
    render_components({**preview, "structures": record.get("structures", [])}, compact=True)
    return unavailable


def _selection_summary(kind, records):
    noun = {"structure": "structure", "protein": "sequence", "dna": "sequence", "rna": "sequence",
            "small_molecule": "compound"}.get(kind, "molecule")
    if kind == "structure" and any(r["structures"][0]["format"].lower() not in COORDINATE_FORMATS for r in records):
        noun = "file"
    count = len(records)
    folders = len({r["group_id"] for r in records})
    title = f"{count:,} {noun}{'s' if count != 1 else ''} selected"
    if noun == "sequence":
        chains = sum(r["sequence"].count(":") + 1 for r in records)
        if chains != count:
            title += f" · {chains:,} chains"
    if folders > 1:
        title += f" · {folders:,} datasets"
    details = [row["label"] for row in records[:2]]
    if count > 2:
        details.append(f"+{count - 2:,} more")
    return title, details


def _show_selection(title, details):
    body = "".join(f"<div>{escape(line)}</div>" for line in details)
    st.html(f'<div class="studio-picked-inputs"><strong>{escape(title)}</strong>{body}</div>')


def _limit_error(count, max_items):
    if max_items and count > max_items:
        return f"{count:,} selected. Remove {count - max_items:,} to stay within the limit of {max_items:,}."
    return ""


def _whole_dataset_error(database, user, project_id, group):
    with database.connection() as connection:
        connection.execute("BEGIN")
        if not dataset_access.available_inputs(connection, user, [group["id"]], project_id):
            return "This dataset is no longer available."
        count = connection.execute(
            f"SELECT count(*) FROM molecule_members mm WHERE mm.group_id=? AND ({_COMPOUND_CONDITION})",
            (group["id"],),
        ).fetchone()[0]
    if count != group["molecule_count"]:
        return "Each member must be a single compound with SMILES. Turn off Use whole dataset and choose individual rows."
    return ""


def _blocked_structures(draft, selected_ids, focus, unavailable):
    # A prior failed preview still matters after paging away from that file.
    blocked = draft.setdefault("unavailable", set())
    blocked.intersection_update(selected_ids)
    if unavailable and unavailable in selected_ids:
        blocked.add(unavailable)
    elif focus:
        blocked.discard(focus["id"])
    return blocked


def _browse(database, user, project_id, kind, label, key, formats, multiple, current, allow_whole, cache, group_only,
            max_items):
    st.html(_BROWSER_STYLE)
    with st.container(horizontal=True, vertical_alignment="center", key="picker-actions-" + key):
        title = st.container(gap=None)
        hint = _selection_hint(kind, formats, multiple, group_only, max_items)
        title.html(f'<div class="studio-picker-title" role="heading" aria-level="3">{escape(label)}</div>'
                   f'<div class="studio-picker-hint">{escape(hint)}</div>')
        use = st.container(width="content")
        st.button("Cancel", key=key+"-back", on_click=_finish, args=(key,))
    groups = _datasets(database, user, project_id, cache=cache) if database.path.is_file() else {}
    if group_only:
        groups = {k: g for k, g in groups.items() if g["category"] in group_only}
    elif isinstance(kind, tuple):
        if "small_molecule" not in kind:
            groups = {k: g for k, g in groups.items() if set(g["member_kinds"]) != {"small_molecule"}}
    elif kind == "small_molecule":
        groups = {k: g for k, g in groups.items() if "small_molecule" in g["member_kinds"]}
    elif kind != "structure" or set(formats) <= set(COORDINATE_FORMATS):
        groups = {k: g for k, g in groups.items() if set(g["member_kinds"]) != {"small_molecule"}}
    if not groups:
        st.info("No matching datasets. Import the inputs in Datasets first.")
        return
    draft = st.session_state.setdefault(key+"-dataset-draft", {
        "ids": list(current.get("ids", [])), "group": current.get("group", ""), "revision": 0,
    })
    valid = {}
    if draft["ids"]:
        valid = options(database, user, project_id, kind, selected=draft["ids"], formats=formats,
                        groups=groups, only_selected=True)
        if set(draft["ids"]).difference(valid):
            st.warning("Some entries are no longer available. Review your selection.")
            draft["ids"] = [i for i in draft["ids"] if i in valid]
            draft["revision"] += 1
        if "node" not in draft and valid:
            # Do not hide selections from other datasets when reopening the field.
            folder_ids = {row["group_id"] for row in valid.values()}
            draft["group"] = folder_ids.pop() if len(folder_ids) == 1 else ""
    all_groups = groups
    from mn_molecular_design_studio.dataset_sharing_ui import visibility_filter, with_owners

    filters = st.container(horizontal=True, vertical_alignment="center")
    with filters:
        if any(g["source_kind"] == "results" for g in groups.values()):
            source = st.segmented_control("Dataset source", ["Library", "From results"], default="Library",
                                          required=True, key=key+"-source", label_visibility="collapsed")
            if source == "From results":
                groups = {k: g for k, g in groups.items() if g["source_kind"] == "results"}
        visible = visibility_filter(with_owners(groups.values(), user), user, key+"-access-")
        groups = {g["id"]: g for g in visible}
    left, middle, right = st.columns([26, 44, 30], gap="medium")
    with left:
        lookup, entry = _folders(database, groups, kind, key, draft)
    group = lookup.get(entry.get("group_id"))
    if (len(groups) != len(all_groups) or st.session_state.get(key+"-find-dataset")
            or st.session_state.get(key+"-query") or (group and len(groups) > 1)):
        filters.button("Reset view", icon=":material/filter_alt_off:", key=key+"-reset-view", type="tertiary",
                       help="Clear searches and filters while keeping selected inputs.",
                       on_click=_reset_view, args=(key,))
    whole = False
    if not draft["ids"]:
        draft["review"] = False
    if draft.get("review"):
        with middle:
            focus = _review_selection(key, draft, valid, all_groups)
            count = len(draft["ids"])
            selection = {"ids": draft["ids"]}
    else:
        with middle:
            st.markdown("### " + (entry.get("name") or (group["display_label"] if group else "All datasets")))
            if allow_whole and group and group["category"] == "Small-molecule libraries":
                whole = st.checkbox("Use whole dataset", value=current.get("group") == group["id"],
                                    key=key+"-whole-"+group["id"])
            actions = st.container(horizontal=True, vertical_alignment="center", gap="xsmall")
            focus, visible_ids = _members(
                database, user, project_id, kind, key, formats, multiple, lookup, entry, draft, actions,
                preview_only=whole or bool(group_only),
            ) if lookup else (None, set())
            if group_only:
                selection = {"group": group["id"]} if group else {}
                if group:
                    st.caption("Use this dataset for matching. Select individual targets in the step editor.")
                else:
                    st.caption("Choose a dataset folder to continue.")
            elif whole:
                count = group["molecule_count"]
                selection = {"group": group["id"]}
                st.caption(f"Whole dataset · {count:,} compounds. Search filters only affect the preview.")
            else:
                count = len(draft["ids"])
                selection = {"ids": draft["ids"]} if count else {}
                hidden = len(set(draft["ids"]).difference(visible_ids))
                st.caption(f"{count:,} selected" + (f" · {hidden:,} outside this view" if hidden else ""))
                if count:
                    with actions:
                        if st.button("Review selection", key=key+"-review", icon=":material/checklist:"):
                            draft.update(review=True, review_page=0)
                            st.rerun()
                        if st.button("Clear all", key=key+"-clear", type="tertiary"):
                            _change_selection(draft, [], "clear")
                            st.rerun()
                with actions:
                    _undo_button(key, draft)
    with right:
        selected = focus and (focus["id"] in selection.get("ids", ()) or selection.get("group") == focus["group_id"])
        unavailable = _preview(database, user, all_groups, focus, key, selected)
    blocked = _blocked_structures(draft, selection.get("ids", ()), focus, unavailable)
    error = "" if group_only else _limit_error(count, max_items)
    if whole and not error:
        error = _whole_dataset_error(database, user, project_id, group)
    if error:
        title.warning(error)
    if blocked:
        noun = "file is" if len(blocked) == 1 else "files are"
        middle.warning(f"{len(blocked):,} selected {noun} unavailable. Retry the preview or remove the affected inputs.")
    action = "Use dataset" if group_only else (f"Use selection ({count:,})" if multiple else "Use selection")
    use.button(action, type="primary",
               key=key+"-use", disabled=not selection or bool(blocked or error),
               on_click=_finish, args=(key, selection))


def pick_members(kind, label, *, key, project_id, multiple=False, formats=COORDINATE_FORMATS,
                 user=None, database=None, initial_id="", allow_whole=False, help=None, consume=False, group_only=(),
                 max_items=None, restore=None):
    """Return confirmed member records or an entire authorized compound dataset."""
    user = user or st.session_state.get("_molecular_database_user")
    formats = tuple(str(fmt).lower().lstrip(".") for fmt in formats)
    if kind == "small_molecule" and allow_whole and not group_only:
        max_items = min(max_items or 100_000, 100_000)
    with st.container(horizontal=True, vertical_alignment="center", gap="small"):
        st.markdown(f"**{label.removesuffix(' *')}**", width="content")
        hint = _selection_hint(kind, formats, multiple, group_only, max_items)
        st.caption(("Required · " if label.endswith(" *") else "") + hint, width="content")
    popup = st.popover("Choose from datasets", icon=":material/folder_open:", key=key+"-datasets",
                       on_change="rerun", width="stretch", disabled=not user, help=help)
    if not popup.open:
        st.session_state.pop(key+"-dataset-draft", None)
    if not user:
        st.caption("Sign in to choose from Datasets.")
        return [], None
    scope = (user["id"], project_id, kind, formats, multiple, allow_whole, group_only, max_items)
    if st.session_state.get(key+"-dataset-scope") != scope:
        st.session_state[key+"-dataset-scope"] = scope
        st.session_state.pop(key+"-query", None)
        st.session_state.pop(key+"-dataset-picked", None)
        st.session_state.pop(key+"-dataset-draft", None)
    initial = {"group": initial_id} if group_only else {"ids": [initial_id]}
    current = st.session_state.get(key+"-dataset-picked", initial if initial_id else {})
    if not current and not popup.open:
        return [], None
    database = database or library()
    cache = st.session_state.setdefault("datasets-summary-cache", {})
    if popup.open:
        with popup:
            # A frozen snapshot can seed a fresh draft. Only Use selection replaces the snapshot.
            _browse(database, user, project_id, kind, label, key, formats, multiple, current or restore or {},
                    allow_whole, cache, group_only, max_items)
            if st.session_state.get("page") == "Workflow setup":
                from mn_molecular_design_studio.database_actions_ui import read_only_workspace

                st.button("Import new data in Datasets", icon=":material/upload:", key=key+"-import",
                          disabled=read_only_workspace(), on_click=_import_new, args=(key, kind, project_id))
    # Resolve again in the current user's scope, even after the popup closes.
    if consume:
        # Editable forms take a copy once. Later reruns must not reset the user's edits.
        st.session_state.pop(key+"-dataset-picked", None)
    elif current:
        with st.container(horizontal=True, vertical_alignment="center"):
            summary = st.container()
            st.button("Remove selection", key=key+"-remove", on_click=_finish, args=(key, {}), type="tertiary")
    if group_id := current.get("group"):
        group = _datasets(database, user, project_id, cache=cache).get(group_id)
        if group and group["category"] in group_only:
            noun = "member" if group["molecule_count"] == 1 else "members"
            if not consume:
                with summary:
                    _show_selection(group["name"], [f"{group['molecule_count']:,} {noun}"])
            return [], group_id
        if allow_whole and group and group["category"] == "Small-molecule libraries":
            if error := _limit_error(group["molecule_count"], max_items):
                st.warning(error)
                return [], None
            if not consume:
                with summary:
                    _show_selection(group["name"], [f"Whole dataset · {group['molecule_count']:,} compounds"])
            return [], group_id
        st.warning("This dataset is no longer available. Choose another dataset.")
        return [], None
    ids = current.get("ids", [])
    if not ids:
        return [], None
    if error := _limit_error(len(ids), max_items if multiple else 1):
        st.warning(error)
        return [], None
    records = options(database, user, project_id, kind, selected=ids, formats=formats, only_selected=True, cache=cache)
    if set(ids).difference(records):
        st.warning("A selected member is no longer available. Choose the inputs again.")
        return [], None
    ordered = [records[i] for i in ids]
    if not consume:
        with summary:
            _show_selection(*_selection_summary(kind, ordered))
    return ordered, None


def choose(kind, label, *, user=None, database=None, include_metadata=False, **kwargs):
    from mn_molecular_design_studio.molecular_database_peer import RemoteStructureUnavailable

    try:
        user = user or st.session_state.get("_molecular_database_user")
        records, _ = pick_members(kind, label, user=user, database=database, **kwargs)
        if kind == "structure" and records:
            database = database or library()
            files = [DatasetFile(row["filename"], database.structure_file(user, row["structure_id"]),
                                 row["molecule_id"], row["structure_id"]) for row in records]
            return list(zip(files, records)) if include_metadata else files
        return records
    except RemoteStructureUnavailable as exc:
        st.warning(str(exc))
        st.button("Retry loading structure", key=kwargs["key"] + "-retry", icon=":material/refresh:")
        return []
    except (OSError, sqlite3.Error, ValueError) as exc:
        st.error(f"Could not open Datasets. {exc}")
        return []


def sequence_text(records):
    # One saved molecule is one FASTA record, even when it contains multiple chains.
    return "\n".join(">" + " ".join(row["name"].splitlines()) + "\n" + row["sequence"] for row in records)


def compound_snapshot(*, key, project_id, user, consume=False, max_items=None):
    """Defer snapshot creation to the caller's confirmation step."""
    database = library()
    rows, group_id = pick_members(
        "small_molecule", "Compounds", key=key, project_id=project_id, multiple=True,
        user=user, database=database, allow_whole=True, consume=consume, max_items=max_items,
    )
    return _compound_snapshot(database, user, project_id, rows, group_id)


def _compound_snapshot(database, user, project_id, rows, group_id):
    if group_id:
        return lambda: database.compound_group_snapshot(user, group_id, project_id=project_id)
    if rows:
        members = [(row["group_id"], row["molecule_id"]) for row in rows]
        return lambda: database.compound_member_snapshot(user, members, project_id=project_id)
    return None


def choose_compounds(*, key, project_id, current=None, state_key=None, max_items=None):
    """Standalone collection inputs keep the last confirmed snapshot in their own form."""
    state = st.session_state
    user = state.get("_molecular_database_user")
    scope = ((user or {}).get("id"), project_id)
    state_key = state_key or f"{key}-{scope[0]}-{project_id}-snapshot"
    # Keep picker state out of durable docking preparations and submission payloads.
    source_key = "dataset-source-" + state_key
    selected = state.get(state_key, current)
    source = state.get(source_key)
    clear = {state_key: None, source_key: None}
    if source and source["path"] != (selected or {}).get("path"):
        # A saved preparation or a Data Browser handoff has replaced the form.
        state.pop(source_key)
        source = None
    if source and source["scope"] != scope:
        state.update(clear)
        selected = source = None
    if user and project_id:
        try:
            database = library()
            if source:
                with database.connection() as connection:
                    available = dataset_access.available_inputs(connection, user, source["groups"], project_id)
                if set(available) != set(source["groups"]):
                    state.update(clear)
                    selected = source = None
                    st.warning("A selected dataset is no longer available. Choose the compounds again.")
            rows, group = pick_members(
                "small_molecule", "Compounds", key=key, project_id=project_id, multiple=True,
                user=user, database=database, allow_whole=True, consume=True, max_items=max_items,
                restore=source and source["picked"],
            )
            snapshot = _compound_snapshot(database, user, project_id, rows, group)
            if snapshot:
                selected = snapshot()
                selected["group_id"] = "selection:" + Path(selected["path"]).stem[:24]
                selected["source_path"] = selected["path"]
                source = {
                    "path": selected["path"], "scope": scope,
                    "groups": [group] if group else list(dict.fromkeys(row["group_id"] for row in rows)),
                    "picked": {"group": group} if group else {"ids": [row["id"] for row in rows]},
                    "summary": None if group else _selection_summary("small_molecule", rows),
                }
                state.update({state_key: selected, source_key: source})
        except (OSError, sqlite3.Error, ValueError) as exc:
            st.error(f"Could not open this compound selection. {exc}")
            return None
    else:
        st.caption("Choose a project to select compounds from Datasets.")
    if not selected:
        return None
    with st.container(horizontal=True, vertical_alignment="center"):
        summary = st.container()
        st.button("Remove compounds", key=key+"-remove-compounds", type="tertiary",
                  on_click=state.update, args=(clear,))
    with summary:
        if not Path(selected["path"]).is_file():
            st.warning("The saved compound file is unavailable. Choose the compounds again.")
            return None
        if source and source["summary"]:
            _show_selection(*source["summary"])
        else:
            count = selected["compound_count"]
            _show_selection(f"{count:,} compound{'s' if count != 1 else ''} selected", [selected["name"]])
    return selected
