"""Source-first Datasets import. Only the last page may write to the library."""
from __future__ import annotations

import hashlib
from pathlib import Path
from typing import NamedTuple
import uuid

import streamlit as st

from mn_molecular_design_studio import database_ui as ui, dataset_import_formats as formats, molecule_imports as imports
from mn_molecular_design_studio.database_actions_ui import ERRORS
from mn_molecular_design_studio.navigation import discard_import

STEPS = ("Choose source", "Inspect data", "Review issues", "Save")
SOURCES = ("Upload files", "Paste data", "From identifier", "From Results")
FORMATS = {"Paste sequences": "Sequences or FASTA", "SMILES": "SMILES", "Table": "Table with headers"}
UPLOAD_TYPES = ("pdb", "ent", "cif", "mmcif", "gz", "zip", "sdf", "mol", "mol2",
                "csv", "tsv", "xlsx", "xlsm", "xls", "txt", "fasta", "fa", "faa", "fna", "smi", "smiles")


class SourceFile(NamedTuple):
    name: str
    content: bytes

    def getvalue(self):
        return self.content


def _go(step):
    st.session_state["molecular-import-step"] = step
    st.rerun(scope="app")


def _footer(step, *, back=True):
    with st.container(horizontal=True, vertical_alignment="center"):
        if step and back and st.button("Back", key="molecular-import-back", icon=":material/arrow_back:"):
            _go(step - 1)
        if st.button("Cancel", key=f"molecular-import-cancel-{step}", type="tertiary"):
            ui._reset_import()
        st.space("stretch")
        return st.container(horizontal=True, width="content")


def _upload():
    cached = st.session_state.get("molecular-import-files")
    if cached:
        st.text(" · ".join(f.name for f in cached[:4]) + (f" +{len(cached)-4} more" if len(cached) > 4 else ""))
        if st.button("Replace files", key="molecular-import-replace"):
            st.session_state.pop("molecular-import-files")
            _go(0)
        return cached
    files = st.file_uploader("Choose a table, a sequence file, a compound file or several structures",
                             type=UPLOAD_TYPES, accept_multiple_files=True, key="molecular-import-upload")
    return [SourceFile(f.name, f.getvalue()) for f in files]


def _text_method(text, *, uploaded=False):
    if not text.strip():
        return None
    detected = formats.text_format(text)
    choices = list(FORMATS)
    token = hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]
    if not detected:
        st.info("Several formats are possible. Choose how to read this text.")
    value = st.selectbox("Read as", choices, index=choices.index(detected) if detected else None,
                         placeholder="Choose a format", format_func=FORMATS.get, persist_state="session",
                         key=f"molecular-import-format-{uploaded}-{token}")
    return "FASTA" if uploaded and value == "Paste sequences" else value


def _files_method(files):
    extensions = {Path(file.name).suffix.lower() for file in files}
    if extensions <= {".pdb", ".ent", ".cif", ".mmcif", ".gz", ".zip", ".mol", ".mol2", ".sdf"}:
        return "Structure files"
    if len(files) > 1:
        st.warning("Only structure files can be combined. Choose one spreadsheet, SMILES or sequence file at a time.")
        return None
    ext = extensions.pop()
    if ext in {".fasta", ".fa", ".faa", ".fna"}:
        return "FASTA"
    if ext in {".smi", ".smiles"}:
        return "SMILES"
    if ext == ".txt":
        text = files[0].content.decode("utf-8-sig")
        if not text.strip():
            st.warning("The uploaded text file is empty. Choose another file.")
        return _text_method(text, uploaded=True)
    return "Table"


def _choose_source(kind, source):
    method, text, files = None, None, []
    action = "Inspect data"
    if source == "Upload files":
        files = _upload()
        if files:
            method = _files_method(files)
            if method == "Structure files" and kind == "protein":
                method = "Protein files"
    elif source == "Paste data":
        if st.toggle("Draw a molecule instead", key="molecular-import-draw", persist_state="session"):
            method = "Draw molecule"
            action = "Open drawing editor"
        else:
            text = st.text_area("Sequences, SMILES or a table with headers",
                                placeholder="Paste FASTA, one entry per line, or cells copied from a spreadsheet",
                                height=145, key="molecular-import-paste", persist_state="session")
            if not text.strip():
                st.caption("For SMILES, paste one molecule per line, for example CCO ethanol. "
                           "Include column headers for IDs and properties.")
            method = _text_method(text)
            if method == "Table":
                files = [SourceFile("pasted-table.csv", text.encode("utf-8"))]
    elif source == "From identifier":
        identifier = st.text_input("PDB or UniProt accession", placeholder="For example, 1CRN or P04637",
                                   key="molecular-import-identifier", persist_state="session").strip()
        provider = formats.identifier_provider(identifier)
        coordinate_format = "cif"
        if provider == "PDB":
            st.caption("PDB · Structure with coordinates")
            with st.expander("Coordinate format"):
                coordinate_format = st.radio("Coordinate format", ["pdb", "cif"], horizontal=True,
                    label_visibility="collapsed", format_func={"pdb": "PDB", "cif": "mmCIF"}.get,
                    key="molecular-import-pdb-format", persist_state="session")
            method = "Protein files" if kind == "protein" else "Structure files"
        elif provider == "UniProt":
            st.caption("UniProt · Protein sequence")
            method = "FASTA"
        elif identifier:
            st.warning("Check the accession. Use a four-character PDB ID or a UniProt accession.")
        action = f"Fetch from {provider}" if provider else "Fetch and inspect"
    if _footer(0).button(action, key="molecular-import-inspect", type="primary", disabled=not method):
        if source == "From identifier":
            try:
                fetched = imports.fetch_identifier(identifier, provider, structure_format=coordinate_format)
            except (OSError, ValueError) as exc:
                st.error(f"Could not retrieve {identifier} from {provider}. Check the accession or retry the download.")
                st.caption(str(exc))
                return
            files = [SourceFile(*fetched)]
        if source == "Upload files":
            st.session_state["molecular-import-files"] = files
        st.session_state["molecular-import-source-data"] = {"method": method, "uploads": files, "text": text}
        if source == "From identifier" and provider == "UniProt":
            st.session_state["molecular-import-source-data"]["sequence_hint"] = "protein"
        st.session_state.pop("molecular-import-reviewed-data", None)
        st.session_state.pop("molecular-import-preview", None)
        _go(1)


def _sample(records, audit, issues):
    if audit:
        summary = audit["summary"]
        st.caption(" · ".join([
            ui._count(summary["rows"], "source row", "source rows"),
            ui._count(summary["unique_structures"], "unique compound", "unique compounds"),
            f"{summary['invalid_rows'] + summary['empty_rows']:,} invalid or blank",
        ]))
        if summary["invalid_rows"] or summary["empty_rows"]:
            from collections import Counter

            problems = Counter(row["errors"][0].partition(". ")[0] for row in audit["rows"] if row["errors"])
            top = [f"{issue} ({count:,})" for issue, count in problems.most_common(3)]
            if len(problems) > 3:
                top.append(f"+{len(problems) - 3} more issue types")
            st.text(" · ".join(top))
            st.caption("Check the input layout here. You can fix individual SMILES in Review issues.")
        rows = [{"Row": item["row_number"], **({"ID": item["source_id"]} if audit["mapping"]["id_column"] else {}),
                 "Name": item["name"], "SMILES": item["raw_smiles"],
                 "Status": item["status"]} for item in audit["rows"][:5]]
    else:
        st.caption(ui._count(len(records), "valid entry", "valid entries") + " · " + ui._count(len(issues), "issue", "issues"))
        rows = [{"Name": row["name"], "Sequence / SMILES": " : ".join(
            c.get("sequence") or c.get("smiles") or c.get("ccd", "") for c in row["components"])}
            for row in records[:5]]
    if rows:
        preview = next((c["smiles"] for row in records[:5] for c in row["components"] if c.get("smiles")), "")
        if preview:
            from mn_molecular_design_studio.cofolding_input import _smiles_preview
            picture = _smiles_preview(preview)
            if picture:
                table, drawing = st.columns([3, 1])
                table.dataframe(rows, hide_index=True, width="stretch")
                drawing.image(picture, caption="First valid compound", width="stretch")
                return
        st.dataframe(rows, hide_index=True, width="stretch")


def _inspect(user, instance, kind):
    source = st.session_state["molecular-import-source-data"]
    method = source["method"]
    issues = []
    if files := source.get("uploads"):
        st.text(files[0].name if len(files) == 1 else f"{len(files):,} files · {files[0].name} and {len(files)-1:,} more")
    records, audit, content = ui._import_content(**source, issues=issues, recover_preparation=user.get("role") == "admin")
    records, selected, coordinates = ui._review_structure_chains(records, f"import-structure-{instance}-{method}")
    if not coordinates and (records or audit):
        _sample(records, audit, issues)
    elif coordinates and records:
        st.caption(ui._count(len(records), "readable entry", "readable entries") + " · " + ui._count(len(issues), "read error", "read errors"))
    if issues and not records:
        st.warning("No valid entries yet. Go back to edit the input or replace the files.")
        st.dataframe(issues, hide_index=True, width="stretch")
    elif issues:
        st.warning("Some entries could not be read. Review the issues before saving.")
    footer = _footer(1, back=kind != "prepared")
    if footer.button("Review issues", type="primary", key="molecular-import-review", disabled=not (records or audit)):
        st.session_state["molecular-import-preview"] = (records, audit, content, issues, selected, method)
        _go(2)


def _review(database, user, instance):
    records, audit, content, issues, selected, method = st.session_state["molecular-import-preview"]
    retry = bool(audit and audit["summary"].get("retry_of"))
    if retry:
        st.caption("Revisiting excluded rows from a verified upload. Saving creates a separate report "
                   "and preserves the earlier import.")
    ready = ui._review_issues(issues, records, instance)
    if audit:
        records, audit, _, confirmed = ui._review_compounds(
            database, user, None, records, audit, content, method, instance, dataset_mode=True)
        ready = ready and confirmed
        if retry and not records:
            ready = False
            st.caption("Apply at least one correction to continue.")
        elif not records:
            st.warning("There are no valid compounds. Correct the rows or save just the validation report.")
    else:
        if selected is not None:
            st.caption("Structure health is shown for each preview in Inspect data. Saving keeps your selected components. "
                       "Use Prepare structure after import to review changes.")
        elif not issues:
            st.success("All entries could be read.")
        ui._preview_members(records, database, user, None, coordinate_preview=selected is not None,
                            before_destination=True)
    if _footer(2, back=not retry).button("Choose destination", key="molecular-import-next", type="primary", disabled=not ready):
        st.session_state["molecular-import-reviewed-data"] = (records, audit, content, selected)
        st.session_state.pop("molecular-import-matches", None)
        _go(3)


def library_matches(database, user, identities, *, by_id=False):
    from mn_molecular_design_studio.dataset_duplicates import matches

    count, found = matches(database, user, identities, by_id=by_id)
    if not count:
        return
    st.markdown(f"**{count:,} already in your library** · {len(identities)-count:,} new to you")
    st.caption("Saving reuses matching molecules. Each dataset keeps its own names, properties and structure versions.")
    with st.expander("Where these molecules appear"):
        st.caption("The same molecule can appear in several datasets. Matching sequences can have different coordinates.")
        for group, hits in found[:12]:
            st.text(f"{group['name']} · {group['visibility'].title()} · {hits:,} of {len(identities):,}")
        if len(found) > 12:
            st.caption(f"Plus {len(found)-12:,} more matching datasets.")
        complete = [group for group, hits in found if hits == len(identities)]
        if complete:
            options = {g["id"]: f"{g['name']} · {g['visibility'].title()} · {g['id'][:8]}" for g in complete}
            existing = st.selectbox("Contains all selected molecules", list(options), format_func=options.get,
                                    key="molecular-import-reuse")
            if st.button("Open existing dataset without saving", key="molecular-import-open-existing",
                         help="Discard this import, including any new coordinates, properties and report."):
                st.session_state["datasets-open-group"] = existing
                ui._reset_import()


def _save(database, user, projects, project, instance):
    records, audit, content, selected = st.session_state["molecular-import-reviewed-data"]
    destination = ui._import_destination(database, user, projects, dataset_mode=True, default_reference_project=project)
    group = destination["group_id"]
    identities = (set(ui._compound_fingerprints(tuple(r["components"][0]["smiles"] for r in records)).values())
                  if audit else {imports.canonical_components(r["components"])[1] for r in records})
    library_matches(database, user, identities)
    if audit:
        matched = ui._compound_matches(database, user, group, records, audit)
        rows = ui._count(audit["summary"]["rows"], "row", "rows")
        if records:
            st.markdown(f"**{len(records)-len(matched):,} new to destination** · {len(matched):,} already saved · "
                        f"{rows} in the validation report")
        else:
            st.markdown(f"**Validation report only** · {rows}. No molecules will be added.")
        summary = audit["summary"]
        excluded = summary["invalid_rows"] + summary["empty_rows"]
        if excluded or summary.get("reviewed_rows") or summary["duplicate_rows"]:
            duplicates = ui._count(summary["duplicate_rows"], "duplicate", "duplicates")
            st.caption(f"{summary.get('reviewed_rows', 0):,} corrected · {duplicates} · {excluded:,} in the report only")
            with st.expander("Check corrections and exclusions"):
                changed = [row for row in audit["rows"] if row.get("review") or row["status"] != "valid"]
                start = 0
                if len(changed) > 100:
                    pages = (len(changed) + 99) // 100
                    page = st.number_input(f"Changes page (1–{pages})", min_value=1, max_value=pages,
                                           key="molecular-import-changes-page-" + audit["batch_id"])
                    start = (page - 1) * 100
                details = [ui._import_report_row(row) for row in changed[start:start + 100]]
                fields = ("Row", "Name", "Input SMILES", "Replacement SMILES", "Review method", "Outcome")
                st.dataframe([{k: row[k] for k in fields} for row in details], width="stretch", hide_index=True)
        if matched:
            existing = ui._count(len(matched), "unique structure is", "unique structures are")
            st.caption(f"{existing} already in this destination. Existing names and properties are kept. "
                       "Missing properties can be filled.")
            with st.expander("Already saved"):
                st.dataframe([{"Name": row["name"], "SMILES": row["canonical_smiles"]}
                              for row in audit["rows"] if row["matched_existing"]], hide_index=True, width="stretch")
    else:
        matched = ui._preview_members(records, database, user, group, coordinate_preview=selected is not None)
    if not group:
        st.caption("Personal · Only you and administrators can open it. Use Sharing after import to grant access. "
                   "Project references help you find it.")
    else:
        from mn_molecular_design_studio.dataset_sharing_ui import audience_label
        from mn_molecular_design_studio.datasets_ui import _project_names

        target = database.group(group, user)
        if target["visibility"] != "personal":
            st.warning("These additions will be shared · " + audience_label(target, _project_names(projects)))
    previous = st.session_state.get("molecular-import-matches")
    preview = (group, matched, destination.get("expected_revision"))
    st.session_state["molecular-import-matches"] = preview
    ready = bool(destination["name"])
    footer = _footer(3)
    prepare = False
    if selected is not None and any(c.get("sequence") for c in records[selected]["components"]):
        prepare = footer.button("Import and prepare", key="molecular-import-prepare", disabled=not ready,
                                help="Open preparation for the structure selected during inspection.")
    label = "Save validation report" if not records else "Add to dataset" if group else "Create dataset"
    save = footer.button(label, type="primary", disabled=not ready, key="molecular-import-commit")
    if ready and (save or prepare):
        if previous != preview:
            st.warning("The destination changed. Check the updated matches and confirm again.")
            return
        ui._save_import(database, user, destination, records, audit, content, instance, matched,
                        dataset_mode=True, prepare_index=selected if prepare else None)


def render_wizard(database, user, projects, project):
    kind = st.session_state.get("molecular-import-kind", "")
    instance = st.session_state.setdefault("molecular-import-instance", uuid.uuid4().hex)
    step = st.session_state.get("molecular-import-step", 0)
    if st.session_state.get("molecular-import-example"):
        hints = ("Inspect the two sample rows. Each line contains a SMILES string and a name.",
                 "Check that the two compounds were recognised, then review the import.",
                 "Check the report, confirm you reviewed it, then choose a destination.",
                 "Check the destination. Create a personal dataset to practice selecting inputs or close to cancel.")
        st.caption("Guided example · " + hints[step])
    if kind == "prepared" and not step:
        st.session_state["molecular-import-source-data"] = {"method": "Prepared structure"}
        step = st.session_state["molecular-import-step"] = 1
    steps = (("Choose run", "Choose outputs", "Review selection", "Save dataset")
             if st.session_state.get("molecular-import-source") == "From Results" else STEPS)
    st.markdown("  ›  ".join(f"**{i+1} {title}**" if i == step else f":gray[{i+1} {title}]"
                              for i, title in enumerate(steps)))
    try:
        source = st.session_state.get("molecular-import-source")
        if step == 0:
            source = st.segmented_control("Choose source", SOURCES, default=SOURCES[0], required=True,
                label_visibility="collapsed", key="molecular-import-source", persist_state="session")
        if source == "From Results":
            from mn_molecular_design_studio.dataset_result_import_ui import render_result_import
            render_result_import(database, user, projects, project, step)
        elif step == 0:
            _choose_source(kind, source)
        elif step == 1:
            _inspect(user, instance, kind)
        elif step == 2:
            _review(database, user, instance)
        else:
            _save(database, user, projects, project, instance)
    except (*ERRORS, EOFError) as exc:
        if isinstance(exc, UnicodeDecodeError):
            st.error("This file is not UTF-8 text. Save it as UTF-8 or upload the original spreadsheet.")
        else:
            st.error(str(exc))
        if step == 0:
            _footer(0)
        else:
            _footer(step, back=(kind != "prepared" or step > 1) and (kind != "retry" or step > 2))
        if "Library preparation" in str(exc) and st.button("Open Library preparation", key="molecular-import-large-library"):
            from mn_molecular_design_studio.navigation import open_workflow_tool
            discard_import(st.session_state)
            open_workflow_tool(st.session_state, "library.prepare")
            st.rerun(scope="app")
