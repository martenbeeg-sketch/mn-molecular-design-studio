"""Shared navigation and on-demand utilities for a single authorized result."""
from pathlib import Path
import re

import streamlit as st

from .result_details_ui import render_result_details


def section_key(reference):
    # A run ID alone is not unique across task groups and workstations.
    return "job-detail-tabs-" + reference


def section(reference, *, pipeline=False, files=True, logs=True, actions=True):
    views = ["Results"]
    if pipeline:
        views.append("Steps")
    if files:
        views.append("Files")
    if logs:
        views.append("Logs")
    views.append("Run details")
    if actions:
        views.append("Use results")
    key = section_key(reference)
    if st.session_state.get(key, "Results") not in views:
        st.session_state[key] = "Results"
    return st.segmented_control(
        "Run workspace", views, default="Results", required=True, key=key,
        label_visibility="collapsed", persist_state="session", wrap=True,
    )


def selection_link(reference, run_dir, *, job=None):
    """Saved selections can be reopened before inspecting the full specialist view."""
    from .result_continuation_ui import saved_controls

    if job or not str(run_dir).startswith("cluster:"):
        saved_controls(reference, None if job else run_dir, job=job)
    path, kind = st.session_state.get("result-selection-source", ("", ""))
    if path != str(run_dir):
        return

    def choose():
        st.session_state[section_key(reference)] = "Results"

    with st.container(border=True):
        st.markdown("**Continue with selected records**")
        start = "Open a shortlist or saved evaluation." if kind == "ranking" else (
            "Select one record or turn on **Evaluate** and open your shortlist.")
        st.caption(start + " Choose **Use selected data** for compatible analyses, tools and pipelines.")
        st.button("Choose records", icon=":material/checklist:", on_click=choose,
                  key="choose-records-" + reference)


def is_log(name):
    path = Path(name)
    return path.suffix.casefold() in {".log", ".out", ".err"} or bool(
        re.search(r"(^|[._-])(logs?|stdout|stderr)([._-]|$)", path.name.casefold())
    )


def file_kind(name):
    if is_log(name):
        return "Logs"
    suffix = Path(name).suffix.casefold()
    if suffix in {".pdb", ".cif", ".mmcif", ".sdf", ".mol2", ".pdbqt"}:
        return "Structures"
    if suffix == ".json":
        return "JSON records"
    if suffix in {".csv", ".tsv", ".parquet", ".jsonl", ".xlsx"}:
        return "Tables"
    if suffix in {".png", ".svg", ".jpg", ".jpeg", ".pdf", ".html"}:
        return "Figures and reports"
    if suffix in {".xtc", ".dcd", ".trr", ".nc"}:
        return "Trajectories"
    return "Other"


def choose_file(rows, key, *, logs=False):
    """Filter the displayed manifest only. Return an index into the authorized list."""
    if not rows:
        st.info("No log files are indexed for this job." if logs else "No files are indexed for this job yet.")
        return None
    options = list(range(len(rows)))
    if len(rows) > 8:
        bar = st.container(horizontal=True)
        query = bar.text_input("Find file", placeholder="Search filenames", key=key + "-search",
                               icon=":material/search:", label_visibility="collapsed").strip().casefold()
        kinds = sorted({file_kind(row["File"]) for row in rows})
        kind = "All file types"
        if len(kinds) > 1:
            kind = bar.selectbox("File type", [kind, *kinds], key=key + "-kind", label_visibility="collapsed")
        options = [i for i in options if query in rows[i]["File"].casefold()
                   and (kind == "All file types" or kind == file_kind(rows[i]["File"]))]
        st.caption(f"{len(options):,} of {len(rows):,} files")
        if not options:
            st.info("No files match. Try a shorter name or clear the file filter.")
            return None
    if not logs:
        st.dataframe([rows[i] for i in options], hide_index=True, width="stretch", height=min(325, len(options) * 36 + 42))
    # Keep a path selected across refreshes even if the manifest order changes.
    paths = {rows[i]["File"]: i for i in options}
    if st.session_state.get(key) not in paths:
        st.session_state.pop(key, None)
    selected = st.selectbox("Log file" if logs else "Choose a file to download", list(paths), key=key)
    return paths.get(selected)


def format_bytes(size: int) -> str:
    value = max(0, int(size))
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if value < 1024 or unit == "TB":
            return f"{value:.0f} {unit}" if unit == "B" else f"{value:.1f} {unit}"
        value /= 1024
    return f"{value:.1f} TB"


def _citation_values(value: object, path: str = "") -> list[tuple[str, object]]:
    found: list[tuple[str, object]] = []
    if isinstance(value, dict):
        for key, nested in value.items():
            key_text = str(key)
            key_path = f"{path}.{key_text}" if path else key_text
            if any(marker in key_text.casefold() for marker in ("citation", "doi", "paper", "publication", "reference")):
                if nested not in (None, "", [], {}):
                    found.append((key_path, nested))
            else:
                found.extend(_citation_values(nested, key_path))
    elif isinstance(value, list):
        for index, nested in enumerate(value):
            found.extend(_citation_values(nested, f"{path}[{index}]"))
    return found


def needs_report(summary, status):
    return (summary.profile.key in {"library", "screen", "generic", "benchmark", "backfill", "campaign"}
            or str(status).casefold() in {"failed", "error", "partial", "cancelled", "canceled",
                                         "lost", "aborted", "interrupted", "timed_out"})


def report_rows(summary, metrics, *, limit=10):
    """Prioritize the profile's labelled measurements and keep raw nested data in Run details."""
    from math import isfinite
    from .result_details_ui import result_field_label

    known = {m.field for m in summary.measurements}
    rows = [{"Measurement": m.label, "Recorded value": m.display} for m in summary.measurements]
    if isinstance(metrics, dict):
        for field, value in metrics.items():
            if len(rows) >= limit:
                break
            if field in known or type(value) not in (int, float):
                continue
            if type(value) is float and not isfinite(value):
                continue
            display = f"{value:,}" if type(value) is int else f"{value:,.6g}"
            rows.append({"Measurement": result_field_label(field), "Recorded value": display})
    return rows[:limit]


def recorded_report(reference, summary, metrics, files, *, allow_files=True, recovery=False):
    """Give report-only jobs and interrupted runs a useful landing view."""
    from collections import Counter
    from .result_details_ui import _main_measurements

    visible, _ = _main_measurements(summary)
    rows = [row for row in report_rows(summary, metrics)
            if (row["Measurement"], row["Recorded value"]) not in visible]
    counts = Counter(file_kind(name) for name in files)
    st.subheader("Run report")
    failed = next((m for m in summary.measurements if m.field == "failed_compounds" and m.value > 0), None)
    if failed:
        noun = "compound" if failed.value == 1 else "compounds"
        st.warning(f"The run reported failures for {failed.display} {noun}. Check the saved files for details.")
    if rows:
        st.dataframe(rows, hide_index=True, width="stretch", height="content")
    if counts:
        st.caption("Indexed files · " + " · ".join(f"{kind} ({count:,})" for kind, count in counts.most_common()))
    elif not rows and not visible:
        st.caption("No measurements or indexed files are available for this run.")
    else:
        st.caption("No files are indexed for this run.")
    with st.container(horizontal=True):
        if not recovery and counts.get("Logs"):
            st.button("Review logs", key="report-logs-" + reference, icon=":material/description:",
                      on_click=st.session_state.update, args=({section_key(reference): "Logs"},))
        if allow_files:
            st.button("Browse files" if counts else "Open run files", key="report-files-" + reference,
                      icon=":material/folder_open:", on_click=st.session_state.update,
                      args=({section_key(reference): "Files"},))
        if not recovery:
            st.button("Check settings", key="report-settings-" + reference, icon=":material/tune:",
                      on_click=st.session_state.update, args=({section_key(reference): "Run details"},))


def run_details(reference, inputs, metadata, result, *, campaign=None):
    """Keep provenance, source material and citations separate from the primary viewer."""
    if campaign:
        from .distributed_campaign_ui import render_campaign_context
        render_campaign_context(st, campaign)
    st.subheader("Inputs and recorded settings")
    if inputs or metadata:
        render_result_details(st, {"input": inputs, "metadata": metadata})
    else:
        st.caption("No settings were recorded for this run.")
    if result.get("metrics"):
        with st.expander("Run metrics", key="run-metrics-" + reference, on_change="rerun") as panel:
            if panel.open:
                render_result_details(st, result["metrics"])
    with st.expander("Citations", key="run-citations-" + reference, on_change="rerun") as panel:
        if panel.open:
            rows = _citation_values({"input": inputs, "metadata": metadata, "result": result})
            if not rows:
                st.caption("No citations were recorded for this job.")
            for label, citation in rows:
                st.text(label)
                st.write(citation)


LOG_BYTES = 200_000


def log_tail(content, size):
    if not content:
        st.caption("This log is empty.")
        return
    st.code(content[-LOG_BYTES:].decode("utf-8", errors="replace"), language="text")
    if size > LOG_BYTES:
        st.caption("Showing the last 200 KB.")


def local_files(reference, artifacts, run_dir, details, *, logs=False, failure=None):
    if logs:
        artifacts = [(item, path) for item, path in artifacts if is_log(path.name)]
        if failure:
            artifacts.sort(key=lambda pair: (
                not bool(pair[0].get("size_bytes")), "stderr" not in pair[1].name.casefold(),
                pair[1].parent != run_dir, pair[1].name,
            ))
    else:
        st.subheader("Job files")
        record = run_dir / "result.json"
        if record.is_file() and record.resolve().parent == run_dir:
            st.download_button("Download run record (JSON)", data=record.read_bytes, file_name=record.name,
                               mime="application/json", key="run-json-" + reference)
        path = details.get("campaign_result_path")
        if path:
            source = Path(path).resolve()
            if source.is_relative_to(run_dir) and source.is_file() and source != record:
                st.download_button(f"Download {source.name}", data=source.read_bytes, file_name=source.name,
                                   key="run-data-" + reference)
    rows = []
    for item, path in artifacts:
        try:
            size = format_bytes(item.get("size_bytes") or path.stat().st_size)
        except (OSError, ValueError, TypeError):
            size = "Unknown"
        rows.append({"File": str(item.get("relative_path") or path.name),
                     "Type": file_kind(path.name), "Size": size, "Modified": str(item.get("modified_at") or "—")})
    key = ("job-log-" if logs else "job-file-") + reference
    position = choose_file(rows, key, logs=logs)
    if position is None:
        return
    path = artifacts[position][1]
    if not logs:
        st.download_button(f"Download {path.name}", data=path.read_bytes, file_name=path.name,
                           mime="application/octet-stream", key="job-artifact-download-" + reference)
        return
    try:
        with path.open("rb") as log_file:
            size = log_file.seek(0, 2)
            log_file.seek(max(0, size - LOG_BYTES))
            log_tail(log_file.read(LOG_BYTES), size)
    except OSError as exc:
        st.error(f"Could not read this log: {exc}")
