"""Prepare external compound libraries without importing compounds into Database."""
from __future__ import annotations

from pathlib import Path
import secrets

import streamlit as st

from mn_molecular_design_studio.studio_layout import render_submission_checks, render_tool_header

from mn_molecular_design_studio.result_details_ui import render_result_details
from mn_molecular_design_studio.external_libraries import LibraryCatalog, source_columns
from mn_molecular_design_studio.engine.workflow_engine.vendor.ligand_runtime.mn_ligand.runtime import cpu_process_limit
from mn_molecular_design_studio.cluster import config as cluster_config
from mn_molecular_design_studio.workspace import parallel_cpu_workers


FINGERPRINT_OPTION_NAMES = {"id_column", "name_column", "smiles_column", "selection_mode", "max_records", "sample_seed"}


def _worker_choices(owner_id=None):
    from mn_molecular_design_studio.cluster.store import Store

    organizer_id = cluster_config.identity()
    settings = cluster_config.load()
    local_limit = cpu_process_limit()
    by_id = {}
    if settings["mode"] != "disabled":
        try:
            from mn_molecular_design_studio.cluster.workstation_access import usable
            for node in Store().workstation_reports(owner_id):
                snapshot = node.get("snapshot") or {}
                if not usable(node):
                    continue
                resources = snapshot.get("resources") or {}
                total = int(resources.get("cpu_total") or 1)
                free = int(resources.get("cpu_free") or 0)
                node_id = str(node["id"])
                local = node_id == organizer_id
                if not local and free < 1:
                    continue
                available = min(256, max(1, total if local else (free or total)))
                name = cluster_config.display_name(node.get("name"))
                by_id[node_id] = {"node_id": node_id, "name": name, "local": local,
                                  "cpu_available": available, "cpu_total": total,
                                  "availability": node.get("availability", "unknown")}
        except (OSError, ValueError, KeyError):
            pass
    if settings["mode"] == "disabled":
        name = cluster_config.display_name(settings.get("name") or "This workstation")
        by_id[organizer_id] = {"node_id": organizer_id, "name": name, "local": True,
                               "cpu_available": local_limit, "cpu_total": local_limit}
    return sorted(by_id.values(), key=lambda item: (not item["local"], item["name"].casefold()))


def render_fingerprint_options(initial, *, key, sdf_only=False, dataset=False):
    """Edit source columns and row selection in both library setup surfaces."""
    if dataset:
        id_column, name_column, smiles_column = "id", "name", "smiles"
        st.caption("The dataset supplies compound IDs, names and SMILES.")
    else:
        fields = st.columns(3)
        id_column = fields[0].text_input(
            "ID column / SDF property", value=initial.get("id_column", "id"),
            help="For SDF, leave blank to generate IDs from file and record order.",
            key=key + "-id",
        )
        name_column = fields[1].text_input(
            "Name column / SDF property (optional)", value=initial.get("name_column", ""),
            help="Leave blank to use the compound ID as the display name.", key=key + "-name-column",
        )
        smiles_column = fields[2].text_input(
            "SMILES column (blank for SDF)", value=initial.get("smiles_column", "" if sdf_only else "smiles"),
            help="Required for tables. For SDF, Studio can derive SMILES from the structure.", key=key + "-smiles",
        )
    modes = {"first_rows": "First rows (0 = all rows)", "random_sample": "Random sample across all source rows"}
    mode = st.selectbox(
        "Record selection", list(modes), index=list(modes).index(initial.get("selection_mode", "first_rows")),
        format_func=modes.get, key=key + "-selection-mode",
        help="Random sampling scans the full source and selects rows uniformly without replacement.",
    )
    random_sample = mode == "random_sample"
    records_text = st.text_input(
        "Random sample size" if random_sample else "Rows to process (0 = all rows)",
        value=str(initial.get("max_records", 0)), key=key + "-max-records",
    )
    seed = initial.get("sample_seed", 42)
    if random_sample:
        seed = st.number_input("Random sample seed", min_value=0, max_value=2**31 - 1, value=seed, step=1,
                               key=key + "-sample-seed", help="The same seed and unchanged source select the same rows.")
    records = None
    try:
        records = int(records_text)
    except ValueError:
        pass
    ready = records is not None and records >= int(random_sample)
    if not ready:
        st.error("Enter a positive random sample size." if random_sample else "Enter a whole number of zero or greater.")
    return {
        "id_column": id_column.strip(), "name_column": name_column.strip(), "smiles_column": smiles_column.strip(),
        "selection_mode": mode, "max_records": records, "sample_seed": seed,
    }, ready


def render_setup(schema, *, user, project_selector, submit):
    render_tool_header("Prepare library",
                       "Register a compound source and prepare Morgan fingerprints for the library. Similarity analysis and centroid generation are a separate tile.")
    st.caption("Input: a table with ID and SMILES (Name optional), or SDF. The Studio Database stores library metadata and file locations; compounds and fingerprints stay in external files.")
    project_id = project_selector("library-preparation")
    if user.get("role") != "admin":
        st.info("An administrator can register external library paths on this workstation.")
        return

    catalog = LibraryCatalog()
    records = catalog.list()
    choices = {row["id"]: row for row in records}
    selected = st.selectbox(
        "Library record", ["new", *choices],
        format_func=lambda key: "Register a new library" if key == "new" else choices[key]["name"] + " · " + key[-8:],
        key="library-prepare-choice",
    )
    record = choices.get(selected)
    prefix = "library-prep-" + selected
    nodes = _worker_choices(user.get("id"))
    local_node = next((item for item in nodes if item["local"]), None)
    if not local_node:
        st.info("The computer holding the source files is offline or restricted.")
        return
    if record and record.get("owner_node_id") and record["owner_node_id"] != local_node["node_id"]:
        st.info(f"This library record points to source files on workstation {record['owner_node_id']}. Select files that exist on this organizer, or open the tile on their owning workstation.")

    library_name = st.text_input("Library name", value=record["name"] if record else "", key=prefix + "-name")
    files_text = st.text_area(
        "Source file paths on this organizer",
        value="\n".join(item["path"] for item in record["sources"] if item.get("owner_node_id") in {None, local_node["node_id"]}) if record else "",
        help="One or more absolute paths on the organizer. Supported tables: CSV, TSV, Parquet, Feather, Arrow; SDF is also supported. Rows stream from disk.",
        key=prefix + "-files",
    )
    paths = [line.strip() for line in files_text.splitlines() if line.strip()]
    sdf_only = bool(paths) and all(Path(path).suffix.lower() == ".sdf" for path in paths)
    if st.button("Inspect source fields", disabled=not paths, key=prefix + "-inspect"):
        try:
            render_result_details(st, {str(path): source_columns(Path(path).expanduser().resolve(strict=True)) for path in paths})
        except (OSError, ValueError) as exc:
            st.error(str(exc))

    option_defaults = {"id_column": record["id_column"], "name_column": record.get("name_column") or "",
                       "smiles_column": record.get("smiles_column") or ""} if record else {}
    options, options_ready = render_fingerprint_options(option_defaults, key=prefix, sdf_only=sdf_only)
    output = st.text_input(
        "External project folder on this organizer",
        help="Choose the library project folder on the organizer. Studio writes the fingerprint Parquet table here and leaves the original library in place.",
        key=prefix + "-output",
    )

    # Preserve the data-local default. This tile reads organizer-only paths.
    limit = local_node["cpu_available"]
    local_workers = int(st.number_input("CPU processes", min_value=1, max_value=limit,
                                        value=min(limit, parallel_cpu_workers()), key=prefix + "-cpu"))
    worker_nodes = [{"node_id": local_node["node_id"], "cpu_cores": local_workers}]

    ssh_user = "compute"

    step_cols = st.columns(3)
    step_cols[0].markdown("**1 · Library source**  \nID + SMILES table or SDF")
    step_cols[1].markdown("**2 · Prepare fingerprints**  \nOpenVS Morgan · radius 2 · 1024 bits")
    step_cols[2].markdown("**3 · Compact library table**  \nID + optional Name + SMILES + packed fingerprint")
    st.caption("Valid records are written as Zstandard-compressed Parquet. Fingerprints use feature Morgan radius 2, 1024 bits, feature atom invariants and chirality. CPU processes stream bounded batches; invalid records are written separately. Limited runs retain their selected source rows as Parquet. Random mode makes a reproducible uniform sample across the full source without replacement.")
    st.info("Preparation runs where the source library is stored.")

    ready = render_submission_checks(
        project_id, ("library name", library_name.strip()), ("library source", paths),
        ("ID column", options["id_column"] or sdf_only), ("project folder", output.strip()),
        ("available workers", local_workers and worker_nodes and ssh_user.strip()), ("valid settings", options_ready),
        parameters={"cpu_cores": local_workers, "gpu_device": "none"},
    )
    if st.button("Queue fingerprint preparation", type="primary", disabled=not ready, key=prefix + "-submit"):
        parameters = {
            **options, "source_files": paths, "library_name": library_name.strip(), "output_directory": output.strip(),
            "cpu_cores": int(local_workers), "worker_nodes": worker_nodes,
            "ssh_user": ssh_user.strip(),
        }
        try:
            submit(schema, "library.prepare", parameters, project_id,
                   {"_execution": {"placement": "local", "idempotency_key": secrets.token_urlsafe(24)}},
                   "Library fingerprint preparation")
        except (OSError, ValueError) as exc:
            st.error(str(exc))

    if record:
        with st.expander("Database record for this external library"):
            render_result_details(st, record)
