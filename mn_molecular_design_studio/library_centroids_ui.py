"""Studio tile for creating a separately cataloged centroid set."""
from __future__ import annotations

import secrets

import streamlit as st

from mn_molecular_design_studio.studio_layout import render_submission_checks, render_tool_header

from mn_molecular_design_studio.result_details_ui import render_result_details
from mn_molecular_design_studio.external_libraries import LibraryCatalog, FEATURE_SCHEMA
from mn_molecular_design_studio.cluster import config as cluster_config
from mn_molecular_design_studio.library_preparation_ui import _worker_choices
from mn_molecular_design_studio.workspace import parallel_cpu_workers


CLUSTERING_DEFAULTS = {
    "clustering_method": "sampled", "similarity_threshold": 0.6, "source_sample_size": 0,
    "chunk_size": 300_000, "chunk_count": 0, "final_candidate_count": 300_000, "random_seed": 42,
    "max_merge_rounds": 0, "target_reduction_factor": 10, "plateau_reduction_percent": 1.0,
    "plateau_consecutive_rounds": 3,
}


def render_clustering_options(initial, *, key, row_count=None):
    """Edit clustering settings with or without a resolved fingerprint manifest."""
    methods = {
        "sampled": "Random chunks → sample representatives → final clustering",
        "hierarchical": "Random chunks → merge all representatives in further rounds",
        "exact": "Global exact clustering (serial reference method)",
    }
    values = {name: initial.get(name, default) for name, default in CLUSTERING_DEFAULTS.items()}
    method = st.selectbox("Clustering method", list(methods), format_func=methods.get,
                          index=list(methods).index(values["clustering_method"]), key=key + "-method")
    threshold = st.number_input("Tanimoto threshold", min_value=0.0, max_value=1.0,
                                value=float(values["similarity_threshold"]), step=0.01,
                                key=key + "-threshold")
    values.update(clustering_method=method, similarity_threshold=threshold)
    ready = threshold > 0
    if not ready:
        st.error("Enter a positive Tanimoto threshold.")
    if method == "exact":
        values["source_sample_size"] = 0
        st.caption("Exact clustering uses a disk-backed index on one CPU.")
        return values, ready

    sample_size = st.number_input(
        "Random input sample for a pilot (0 = use the full library)", min_value=0, max_value=row_count,
        value=values["source_sample_size"], step=1_000_000, key=key + "-source-sample-size",
        help="Select a deterministic random subset from the prepared fingerprints.",
    )
    active_rows = sample_size or row_count
    values["source_sample_size"] = sample_size
    sizing_options = {"size": "Target compounds per chunk", "count": "Number of chunks"}
    chunk_size, chunk_count = values["chunk_size"], values["chunk_count"]
    sizing = st.radio("Size the chunks by", list(sizing_options), index=int(chunk_count > 0),
                      format_func=sizing_options.get, horizontal=True, key=key + "-sizing")
    if sizing == "size":
        chunk_count = 0
        chunk_size = st.number_input("Target compounds per chunk", min_value=1, value=chunk_size,
                                     step=10_000, key=key + "-chunk-size")
    else:
        default_count = (active_rows + chunk_size - 1) // chunk_size if active_rows else 1
        chunk_count = st.number_input("Number of random chunks", min_value=1, value=chunk_count or default_count,
                                      key=key + "-chunk-count")
        if active_rows:
            chunk_size = (active_rows + chunk_count - 1) // chunk_count
    values.update(chunk_size=chunk_size, chunk_count=chunk_count)
    if active_rows:
        count = chunk_count or (active_rows + chunk_size - 1) // chunk_size
        if count > active_rows:
            st.error("Choose at most one chunk per compound.")
            ready = False
        else:
            minimum, extra = divmod(active_rows, count)
            st.caption(f"{active_rows:,} compounds → {count:,} random chunks of {minimum:,}–{minimum + bool(extra):,} compounds.")
    if method == "sampled":
        values["final_candidate_count"] = st.number_input(
            "Maximum representatives in the final comparison", min_value=1,
            value=values["final_candidate_count"], step=10_000, key=key + "-final-size",
            help="The final clustering compares a sample of representatives from each chunk.",
        )
        st.caption("Final cluster sizes count the sampled representatives. Some source compounds may fall outside the similarity threshold of every retained representative.")
    else:
        values["max_merge_rounds"] = st.number_input(
            "Maximum additional merge rounds (0 = stopping criteria or stable)", min_value=0,
            value=values["max_merge_rounds"], key=key + "-merge-rounds",
        )
        columns = st.columns(3)
        values["target_reduction_factor"] = columns[0].number_input(
            "Stop at reduction factor (0 disables)", min_value=0, value=values["target_reduction_factor"],
            key=key + "-stop-factor", help="A factor of 10 stops at one tenth of the input count.",
        )
        values["plateau_reduction_percent"] = columns[1].number_input(
            "Plateau threshold (%) (0 disables)", min_value=0.0, max_value=100.0,
            value=float(values["plateau_reduction_percent"]), step=0.1, key=key + "-plateau-percent",
        )
        values["plateau_consecutive_rounds"] = columns[2].number_input(
            "Consecutive plateau rounds", min_value=1, value=values["plateau_consecutive_rounds"],
            key=key + "-plateau-rounds",
        )
        if values["target_reduction_factor"] == 1:
            st.error("Use a reduction factor of at least 2, or 0 to disable it.")
            ready = False
    values["random_seed"] = st.number_input("Random seed", min_value=0, max_value=2**53 - 1,
                                            value=values["random_seed"], key=key + "-seed")
    return values, ready


def render_setup(schema, *, user, project_selector, submit):
    render_tool_header("Create centroids",
                       "Cluster a prepared fingerprint library in random, balanced chunks. CPU workers on permitted computers select representative compounds; Studio stores the final compressed table externally and registers its metadata.")
    project_id = project_selector("library-centroids")
    if user.get("role") != "admin":
        st.info("An administrator can select external library paths and create centroid preparations.")
        return

    catalog = LibraryCatalog()
    records = catalog.list()
    choices = {item["id"]: item for item in records}
    if not choices:
        st.info("Register a library and prepare fingerprints first.")
        return
    library_id = st.selectbox(
        "External library", list(choices),
        format_func=lambda key: choices[key]["name"] + " · " + key[-8:], key="library-centroid-library",
    )
    record = choices[library_id]
    selected_node = record.get("owner_node_id") or cluster_config.identity()
    remote_target = selected_node != cluster_config.identity()
    placement = selected_node if remote_target else "local"
    st.caption("Studio uses the computer that owns the fingerprint files.")
    prepared = [item for item in record.get("preparations", [])
                if item.get("schema_version") == FEATURE_SCHEMA
                and item.get("owner_node_id") in {None, selected_node}]
    if not prepared:
        st.info("This library has no registered fingerprint preparation yet.")
        return
    manifest_index = st.selectbox(
        "Prepared fingerprint table", range(len(prepared)),
        format_func=lambda index: f"{prepared[index].get('rows', 0):,} compounds · {prepared[index].get('created_at', 'unknown date')}",
        key="library-centroid-manifest",
    )
    selected_manifest = prepared[manifest_index]

    if remote_target:
        st.info("Centroid preparation reads the fingerprint files on the computer that owns the files. After completion, Studio copies the compressed centroid table and manifest to the organizer; the compute-side files remain in place.")

    options, options_ready = render_clustering_options(
        {}, key="library-centroid", row_count=int(selected_manifest.get("rows") or 0),
    )
    source_sample_size = options["source_sample_size"]
    worker_nodes, source_cpus = [], 1
    ssh_user = "compute"
    workers_ready = True
    if options["clustering_method"] != "exact":
        nodes = _worker_choices(user.get("id"))
        workers_ready = any(node["node_id"] == selected_node for node in nodes)
        if not workers_ready:
            st.warning("The computer holding the source files is offline or restricted.")
        for node in nodes:
            count = min(node["cpu_available"], parallel_cpu_workers())
            source = node["node_id"] == selected_node
            worker_nodes.append({"node_id": node["node_id"], "cpu_cores": count,
                                 "chunk_weight": 1 if source else 4,
                                 "max_parallel_chunks": 1 if source else count})
            if source:
                source_cpus = count
        st.caption(f"{len(worker_nodes)} available computers · Access is checked again on submission.")
    output_directory = st.text_input(
        "New centroid output directory on the source computer",
        help="Use an absolute path outside the Studio workspace and choose a new folder.", key="library-centroid-output",
    )
    organizer_output = ""
    if remote_target:
        organizer_output = st.text_input(
            "New destination directory on this organizer",
            help="Generated centroid outputs are copied here after the job finishes. The original fingerprint files stay on the compute workstation.",
            key="library-centroid-organizer-output",
        )

    ready = render_submission_checks(
        project_id, ("output directory", output_directory.strip()), ("fingerprint file", selected_manifest.get("path")),
        ("available workers", workers_ready and ssh_user.strip()), ("valid settings", options_ready),
        ("destination directory", not remote_target or organizer_output.strip()),
        parameters={"cpu_cores": source_cpus, "gpu_device": "none"},
    )
    if st.button("Queue centroid creation", type="primary", disabled=not ready, key="library-centroid-submit"):
        parameters = {
            "library_id": library_id,
            "feature_manifest": selected_manifest["path"],
            "output_directory": output_directory.strip(),
            **options, "cpu_cores": source_cpus, "worker_nodes": worker_nodes, "ssh_user": ssh_user.strip(),
        }
        try:
            submit(schema, "library.centroids", parameters, project_id,
                   {"_execution": {"placement": placement, "idempotency_key": secrets.token_urlsafe(24),
                                   **({"organizer_output_directory": organizer_output.strip()} if remote_target else {})}},
                   (f"Library centroid pilot · {source_sample_size:,} input compounds"
                    if source_sample_size else "Library centroid creation"))
        except (OSError, ValueError) as exc:
            st.error(str(exc))

    with st.expander("External library record"):
        render_result_details(st, record)
