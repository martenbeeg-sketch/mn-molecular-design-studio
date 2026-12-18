"""Coordinate preparation from the exact structure selected in Datasets."""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import streamlit as st

from mn_molecular_design_studio import dataset_trim_ui, datasets, molecule_imports
from mn_molecular_design_studio.coordinate_coverage import expected_sequence_coverage
from mn_molecular_design_studio.dataset_conformations import conformation_controls
from mn_molecular_design_studio.dataset_health_ui import compare_health, health_report, render_health
from mn_molecular_design_studio.database_actions_ui import ERRORS, read_only_workspace
from mn_molecular_design_studio.molecular_database import MolecularDatabase
from mn_molecular_design_studio.molecular_preparation import (
    coordinate_chain_ranges, prepare_coordinate_subset,
)
from mn_molecular_design_studio.navigation import open_datasets, request_dataset_import
from mn_molecular_design_studio.preparation_history import extend_history, report_steps, sha256


COORDINATE_FORMATS = {"pdb", "ent", "cif", "mmcif"}
MAX_INLINE_COORDINATE_BYTES = 50_000_000


def _annotation_source(view, user, selected, history):
    hashes = [history.get("source_sha256")]
    for step in history.get("steps", []):
        details = step.get("details") or {}
        hashes.append(details.get("original_deposition_sha256"))
    digests = {digest for digest in hashes if isinstance(digest, str) and len(digest) == 64}
    if not digests:
        return None
    with view.database.connection() as connection:
        rows = connection.execute("""
            SELECT id FROM molecule_structures WHERE group_id=? AND id<>?
            AND coalesce(json_extract(context,'$.portable_sha256'), json_extract(context,'$.content_sha256'),
                         json_extract(context,'$.sha256')) IN (SELECT value FROM json_each(?))
            ORDER BY json_extract(context,'$.preparation_history') IS NOT NULL, created_at
        """, (view.group_id, selected, json.dumps(sorted(digests)))).fetchall()
    for (structure_id,) in rows:
        try:
            original = view.structure_file(user, structure_id)
            if original.stat().st_size <= MAX_INLINE_COORDINATE_BYTES:
                return original.read_bytes(), original.name
        except ERRORS:
            continue
    return None


def _coverage_ranges(chosen, observed, history):
    prior = next((step["details"]["ranges"] for step in reversed(history.get("steps", []))
                  if isinstance((step.get("details") or {}).get("ranges"), dict)), {})
    scope = {}
    for chain, bounds in chosen.items():
        if bounds == observed[chain]:
            bounds = prior.get(chain)
        scope[chain] = (bounds,) if bounds and isinstance(bounds[0], int) else bounds
    return scope


def _render_expected_sequence_check(data, filename, components, chosen, metadata, key):
    chains = [row["chain"] for row in components if row["type"] == "protein" and row["chain"] in chosen]
    if not chains:
        return
    expected = {}
    defaults = metadata.get("expected_protein_sequences") or {}
    with st.expander("Compare with expected protein sequence", expanded=bool(defaults)):
        for chain in chains:
            sequence = st.text_area(f"Expected sequence for chain {chain}", value=defaults.get(chain, ""),
                                    key=f"{key}-{chain}-expected-sequence")
            if sequence.strip():
                expected[chain] = "".join(sequence.upper().split())
        try:
            comparison = expected_sequence_coverage(data, filename, expected)
        except ValueError as exc:
            st.warning(str(exc))
            return False
        for result in comparison:
            missing = result["expected"] - result["mapped"]
            message = (f"Chain {result['chain']} · {result['mapped']}/{result['expected']} sequence positions mapped"
                       f" · {missing} without coordinates")
            substitutions = result["mapped"] - result["identical"]
            if substitutions:
                message += f" · {substitutions} different amino acids"
            if missing or substitutions:
                st.warning(message)
            else:
                st.caption(message)
    return True


def _viewer_coordinates(data, report):
    """Restore display-only PDB chain breaks lost when Bio.PDB writes a subset.

    Some ligands (e.g. T3) look like amino acids to Mol* when a chain
    terminator is missing. Never put a break before a modified polymer site.
    """
    text = data.decode("utf-8", errors="replace")
    if not report or "loop_" in text or not report["findings"].get("components"):
        return text
    lines, polymer = [], False
    for line in text.splitlines(keepends=True):
        if line.startswith(("ATOM  ", "HETATM")):
            try:
                site = (line[21].strip() or "_", int(line[22:26]), line[26].strip())
            except (IndexError, ValueError):
                return text
            current = report["sites"].get(site) == line[17:20].strip()
            if polymer and not current:
                lines.append("TER   \n")
            polymer = current
        elif line.startswith(("TER", "ENDMDL")):
            polymer = False
        lines.append(line)
    return "".join(lines)


def render_coordinate_preview(data, *, key, height=430, report=None, pick_residue=False, highlights=None):
    if len(data) > MAX_INLINE_COORDINATE_BYTES:
        st.caption("These coordinates are too large for the inline viewer.")
        return
    from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer import molstar_custom_component
    from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer.dataclasses import StructureVisualization

    from mn_molecular_design_studio.structure_health import viewer_marks

    marks = viewer_marks(report) if report else []
    # Mol* creates a separate ligand representation. Never add sticks to the protein.
    polymer = bool(report and report["sites"])
    molstar_custom_component([StructureVisualization(pdb=_viewer_coordinates(data, report),
        color="uniform", representation_type="cartoon", highlighted_selections=highlights)],
        key=key, height=height, show_controls=polymer, show_structure_tools=False, pick_residue=pick_residue,
        preparation_marks=marks, component_names=report["components"] if report else None)
    kinds = {mark[-1] for mark in marks}
    legend = {"gap": ":orange-background[Gap edges]", "modified": ":violet-background[Modified]",
              "incomplete": ":red-background[Incomplete / zero occupancy]", "excluded": ":gray-background[Trimmed]"}
    if kinds:
        st.caption("  ·  ".join(label for kind, label in legend.items() if kind in kinds))


@st.cache_data(scope="session", max_entries=4, show_spinner=False)
def _subset(data, name, chosen, remove_waters, remove_nonpolymer, conformations=None):
    return prepare_coordinate_subset(data, name, chosen, remove_waters=remove_waters,
                                     remove_nonpolymer=remove_nonpolymer, conformations=conformations)


def _dismiss_preparation():
    st.session_state.pop("datasets-prepare-request", None)


@st.dialog("Prepare structure", width="large", on_dismiss=_dismiss_preparation)
def render_preparation_dialog(view, user, record, *, preferred_structure="", projects=(), preferred_projects=(), submit=None):
    st.caption(record["name"])
    render_preparation(view, user, record, projects=projects, preferred_projects=preferred_projects,
                       submit=submit, preferred_structure=preferred_structure)


def render_preparation(view, user, record, *, projects=(), preferred_projects=(), submit=None,
                       preferred_structure=""):
    structures = {item["id"]: item for item in record["structures"] if item["format"] in COORDINATE_FORMATS}
    if not structures or read_only_workspace():
        return
    if not any(c["type"] in {"protein", "dna", "rna"} for c in record["components"]):
        return
    controls, jobs = st.columns([5, 4])
    preview = controls.container()
    with controls:
        _render_preparation_options(view, user, record, structures, projects, preferred_projects, submit,
                                    preferred_structure=preferred_structure, preview=preview, jobs=jobs)


def _render_preparation_options(view, user, record, structures, projects, preferred_projects, submit, *,
                                preferred_structure, preview, jobs):
    structure_ids = list(structures)
    label_counts = Counter(structure["label"] for structure in structures.values())
    labels = {}
    for identifier, structure in structures.items():
        label = structure["label"]
        if label_counts[label] > 1:
            filename = (structure.get("context") or {}).get("source_filename") or label
            label = f"{filename} · {identifier.rsplit('-', 1)[-1][:8]}"
        labels[identifier] = label
    selected = st.selectbox("Source structure", structure_ids, index=structure_ids.index(preferred_structure)
                            if preferred_structure in structures else 0,
                            format_func=labels.__getitem__,
                            key=f"dataset-prepare-source-{view.group_id}-{record['id']}-{preferred_structure}")
    key = "dataset-prepare-" + selected
    try:
        path = view.structure_file(user, selected)
        pdb = path.suffix.lower() in {".pdb", ".ent"}
        data = path.read_bytes()
        source_context = structures[selected].get("context") or {}
        parent_history = source_context.get("preparation_history") or {}
        deposited = source_context.get("deposited_sites")
        ranges = coordinate_chain_ranges(data, path.name)
        keep = st.multiselect("Keep chains", list(ranges), default=list(ranges), key=key + "-chains",
                              format_func=lambda chain: chain if ranges[chain] is not None else f"{chain} · non-polymer only")
        chosen, trim_actions = dataset_trim_ui.select_ranges(keep, ranges, key)
        remove_waters = st.checkbox("Remove waters", value=True, key=key + "-waters")
        remove_nonpolymer = st.checkbox("Remove ligands and other non-polymer residues", key=key + "-ligands")
        has_polymer = any(bounds is not None for bounds in chosen.values())
        changed = _subset(data, path.name, chosen, remove_waters, remove_nonpolymer) if has_polymer else b""
        conformations, positions = {}, []
        if changed and len(changed) <= MAX_INLINE_COORDINATE_BYTES:
            conformations, positions = conformation_controls(changed, path.name, key)
            if conformations:
                changed = _subset(data, path.name, chosen, remove_waters, remove_nonpolymer, conformations)
        # Keep a stable, complete polymer for the camera and native sequence.
        # Only the independently serialized subset can be saved or submitted.
        preview_data, preview_report, annotations = b"", None, None
        coordinate_report = {"segments": []}
        if has_polymer:
            full = {chain: ranges[chain] for chain in keep}
            preview_data = _subset(data, path.name, full, remove_waters, remove_nonpolymer, conformations)
            if len(preview_data) <= MAX_INLINE_COORDINATE_BYTES:
                annotations = _annotation_source(view, user, selected, parent_history) or (data, path.name)
                source = health_report(preview_data, path.name, annotations, _coverage_ranges(full, ranges, parent_history),
                                       deposited)
                preview_report, kept, excluded = dataset_trim_ui.trim_preview(source, chosen)
                with trim_actions:
                    pick_actions = st.container()
                    dataset_trim_ui.trim_summary(key, kept, excluded, ranges)
                has_polymer = bool(kept)
                if not kept:
                    st.warning("No polymer coordinates in this range. Include an observed residue to save or run.")
            else:
                st.caption("Full structure exceeds 50 MB. Showing the selected subset only.")
        can_save = has_polymer
        if has_polymer and len(changed) <= MAX_INLINE_COORDINATE_BYTES:
            annotations = annotations or _annotation_source(view, user, selected, parent_history) or (data, path.name)
            scope = _coverage_ranges(chosen, ranges, parent_history)
            coordinate_report = health_report(changed, path.name, annotations, scope, deposited)
            coordinate_report["ranges"] = scope
            if preview_report:
                compare_health(source, coordinate_report, "Compare before and after trimming")
            can_save = _render_expected_sequence_check(changed, path.name, record["components"], chosen, record["metadata"], key) is not False
        st.caption("Save a copy with the selected ranges and positions. The original stays unchanged. Repairs run separately.")
        save = st.button("Save prepared variant", disabled=not can_save, key=key + "-save")
        run_tools = submit and can_save and any(
            component["type"] == "protein" and component["chain"] in chosen for component in record["components"])
        if save or run_tools:
            changed_sha = sha256(changed)
            settings = {"ranges": chosen, "remove_waters": remove_waters, "remove_nonpolymer": remove_nonpolymer}
            if positions:
                settings["conformations"] = positions
            if annotations:
                settings["original_deposition_sha256"] = sha256(annotations[0])
            summary = dataset_trim_ui.range_summary(chosen)
            history = extend_history(parent_history, sha256(data), changed_sha,
                [{"label": "Trim structure", "summary": summary, "details": settings}])
        if save:
            from mn_molecular_design_studio.dataset_inventory import structure_accession

            filename = Path(record["name"]).stem + "-prepared" + path.suffix
            prepared, = molecule_imports.parse_structure(changed, filename)
            prepared["files"][0].update(label="Prepared structure", derived_from_structure_id=selected,
                                        preparation=settings, preparation_history=history)
            if deposited:
                prepared["files"][0]["deposited_sites"] = [row for row in deposited if row[0] in chosen]
            if accession := structure_accession(source_context, record["metadata"]):
                prepared["files"][0]["pdb_id"] = accession
            source_version = source_context.get("input_version")
            if source_version:
                prepared["files"][0]["input_version"] = {
                    "family": source_version["family"], "label": "Prepared variant · " + changed_sha[:8],
                    "order": 90, "source_sha256": sha256(data),
                    "summary": summary,
                }
            writable = MolecularDatabase(view.root)
            writable.group(view.group_id, user, write=True)
            if molecule_imports.canonical_components(record["components"])[1] == molecule_imports.canonical_components(prepared["components"])[1]:
                structure_id = writable.attach_structure(view.group_id, record["id"], prepared["files"][0])
                writable.make_structure_portable(user, structure_id)
                molecule_id = record["id"]
            else:
                prepared["metadata"]["derived_from_structure_id"] = selected
                result = writable.import_records(user, datasets.input_records([prepared]), group_id=view.group_id)
                molecule_id = result["molecule_ids"][0]
            _dismiss_preparation()
            st.session_state["molecular-database-flash"] = "Prepared structure saved."
            open_datasets(st.session_state, group_id=view.group_id, molecule_id=molecule_id)
            st.rerun()
        viewer_key, tip, highlights = "", None, None
        if run_tools:
            from mn_molecular_design_studio.dataset_modelling_ui import render_protein_tools

            if len(changed) <= MAX_INLINE_COORDINATE_BYTES:
                viewer_key = f"{key}-pick-{changed_sha}"
            if not pdb and any(len(chain) != 1 for chain in chosen):
                st.info("MODELLER and PDBFixer require single-character chain IDs in the selected structure.")
            else:
                repair_input = changed
                if not pdb:
                    repair_input = prepare_coordinate_subset(data, path.name, chosen, remove_waters=remove_waters,
                        remove_nonpolymer=remove_nonpolymer, output_format="pdb", conformations=conformations)
                    history = extend_history(history, changed_sha, sha256(repair_input),
                                             [{"label": "Convert mmCIF to PDB for preparation"}])
                if annotations:
                    from mn_molecular_design_studio.preparation_findings import retain_modres

                    annotated = retain_modres(repair_input, annotations[0])
                    if annotated != repair_input:
                        history = extend_history(history, sha256(repair_input), sha256(annotated),
                                                 [{"label": "Retain matching PDB modification records"}])
                        repair_input = annotated
                with jobs:
                    tip, highlights = render_protein_tools(user, path, repair_input, history, key, projects,
                        preferred_projects, submit, viewer_key=viewer_key, coordinate_coverage=coordinate_report)
        if "sites" in coordinate_report:
            with jobs:
                render_health(coordinate_report, preparing=True)
        with preview:
            if preview_report or has_polymer:
                if tip:
                    trim_mode = st.toggle("Pick trim boundaries instead", key=key + "-trim-mode") if preview_report else False
                    if not trim_mode:
                        st.caption(tip)
                    else:
                        tip, highlights = None, []
                if not tip and preview_report:
                    viewer_key = f"{key}-trim-{sha256(preview_data)}"
                    st.caption("Click the sequence or ribbon to set a boundary. Drag across letters to select a range.")
                    with pick_actions:
                        trim = dataset_trim_ui.trim_actions(key, viewer_key, preview_report, ranges, chosen)
                        highlights = trim or highlights
                render_coordinate_preview(preview_data if preview_report else changed,
                    key=viewer_key or key + "-viewer", height=510, pick_residue=bool(viewer_key),
                    highlights=highlights, report=preview_report or coordinate_report)
            else:
                st.info("Keep at least one polymer chain to preview and save a prepared variant.")
    except (*ERRORS, UnicodeError, StopIteration) as exc:
        st.error(f"Could not prepare the structure: {exc}")


def render_prepared_outputs(artifact_paths, run_id, project_id, *, user=None, run_dir=None):
    from mn_molecular_design_studio.dataset_repair_comparison import OUTPUTS, render_comparison

    # Only use the published outputs. MN-Ligand can have identically named
    # intermediates, even when Studio only published a complex for review.
    paths = {path for _, path in artifact_paths}
    folder = Path(run_dir).resolve() / "artifacts" if run_dir else None
    prepared = {name: path for name in OUTPUTS for path in paths if path.name == name
                and (folder is None or path.parent == folder / "prepared")}
    if not prepared:
        return
    reports = {path.parent: path for path in paths if path.name == "repair_report.json"
               and (folder is None or path.parent == folder / "prepared")}
    payload = {}
    for report in reports.values():
        try:
            payload = json.loads(report.read_bytes())
            checks = payload.get("hiqbind_ligands", [])
            if reason := payload.get("review_only"):
                st.warning(f"No receptor published. {reason}")
        except (OSError, ValueError):
            continue
        for check in checks:
            if warning := check.get("warning"):
                st.warning(f"HiQBind · {check['site']} · {warning}")
            else:
                st.caption(f"HiQBind · {check['site']} · Ligand SDF checked against {check['reference']}.")
    controls, save = st.columns([3, 2], vertical_alignment="bottom")
    selected = controls.selectbox("Prepared output", list(prepared), format_func=OUTPUTS.get,
                                  key=f"prepared-output-{run_id}")
    if folder and folder / "input/source_complex.pdb" in paths and payload:
        render_comparison(folder / "input/source_complex.pdb", prepared[selected], payload, f"repair-pair-{run_id}")
    elif folder:
        st.caption("Comparison needs the original job input and repair report.")
    if not read_only_workspace() and save.button("Save output in Datasets", key=f"prepared-output-save-{run_id}"):
        path = prepared[selected]
        try:
            with path.open("rb") as handle:
                content = handle.read(molecule_imports.MAX_BYTES + 1)
            if len(content) > molecule_imports.MAX_BYTES:
                raise ValueError("The prepared structure exceeds the 100 MB import limit.")
            report = reports.get(path.parent)
            history = None
            if report is not None:
                raw = report.read_bytes()
                payload = json.loads(raw)
                output_sha = (payload.get("output_sha256") or {}).get(path.name)
                if output_sha and output_sha != sha256(content):
                    raise ValueError("The prepared coordinates no longer match the run's repair report.")
                input_sha = payload.get("source_sha256")
                parent = payload.get("input_preparation_history")
                if parent is None and user and input_sha:
                    parent = _source_history(user, input_sha)
                history = extend_history(parent, input_sha, sha256(content), report_steps(payload), artifact={
                    "run_id": run_id, "path": path.name, "sha256": sha256(content), "report_sha256": sha256(raw),
                })
            request_dataset_import(st.session_state, "prepared", project_id=project_id,
                                   return_to=st.session_state.get("page", ""))
            st.session_state["molecular-import-prepared"] = {
                "content": content, "name": f"{path.stem}-{run_id}.pdb", "run_id": run_id,
                "preparation_history": history,
            }
            st.rerun()
        except (OSError, ValueError) as exc:
            st.error(f"Could not open the prepared output: {exc}")

def _source_history(user, source_sha256):
    from mn_molecular_design_studio.data_browser import ReadOnlyLibrary

    database = ReadOnlyLibrary()
    allowed = [group["id"] for group in database.groups(user, collection="library", scope="all")]
    with database.connection() as connection:
        results = connection.execute("""
            SELECT DISTINCT json_extract(context, '$.preparation_history') AS history
            FROM molecule_structures
            WHERE group_id IN (SELECT value FROM json_each(?))
              AND coalesce(json_extract(context, '$.portable_sha256'), json_extract(context, '$.content_sha256'))=?
              AND json_type(context, '$.preparation_history')='object'
        """, (json.dumps(allowed), source_sha256)).fetchall()
    return json.loads(results[0]["history"]) if len(results) == 1 else None
