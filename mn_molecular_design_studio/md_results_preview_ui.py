"""Read and display small saved analysis previews for the selected MD segment."""
from __future__ import annotations

import csv
import hashlib
import io
import json
from urllib.parse import urlencode

import streamlit as st

from mn_molecular_design_studio.cluster import config
from mn_molecular_design_studio.md_browser import MDArtifactReader, MAX_ARTIFACT_BYTES
from mn_molecular_design_studio.md_results_ui import _finite


def rmsd_preview(report, segment_id, replica, read_text):
    """Use only the saved backbone RMSD series identified for this production segment."""
    if report.get("success") is not True:
        return []
    if report.get("source") and report.get("units"):
        path = (report.get("artifacts") or {}).get("timeseries_csv")
        if not path:
            return []
        contents = read_text(path, "saved RMSD series")
        if contents is None:
            return None
        points = ((_finite(row.get("time_ns")), _finite(row.get("protein_aligned_backbone_rmsd_angstrom")))
                  for row in csv.DictReader(io.StringIO(contents)))
    else:
        identities = [row for row in report.get("replicas", []) if isinstance(row, dict)
                      and str(row.get("replica")) == str(replica)]
        if len(identities) != 1 or str(identities[0].get("run_id") or "") != segment_id:
            return []
        series = [row for row in report.get("replica_series", []) if isinstance(row, dict)
                  and str(row.get("replica")) == str(replica)]
        if len(series) != 1 or str(series[0].get("run_id") or segment_id) != segment_id:
            return []
        times = series[0].get("time_ns")
        values = series[0].get("backbone_rmsd_angstrom")
        if not isinstance(times, list) or not isinstance(values, list):
            return []
        points = ((_finite(time), _finite(value)) for time, value in zip(times, values))
    # Keep both endpoints and limit browser chart data even for long reports.
    valid = [(time, value) for time, value in points if time is not None and value is not None]
    if len(valid) > 400:
        valid = [valid[i * (len(valid) - 1) // 399] for i in range(400)]
    return [{"Time (ns)": time, "Backbone RMSD (Å)": value} for time, value in valid]


def _fetch_report_text(source, relative, description, *, token, user_id, key):
    from mn_molecular_design_studio.cluster.ui import _fetch_remote_artifact_bytes

    node, group, run_id = source
    job_id = config.job_id(node, f"{group}/{run_id}")
    signature = hashlib.sha256(json.dumps([user_id, job_id, relative]).encode()).hexdigest()[:20]
    data = _fetch_remote_artifact_bytes(job_id, relative, token, f"{key}-{signature}", description,
                                       max_bytes=MAX_ARTIFACT_BYTES)
    return data.decode("utf-8") if data is not None else None


def render_saved_analysis(database, user, record, token, *, key):
    st.markdown("**Existing analysis**")
    reports = {report["id"]: report for report in record["reports"]}
    if not reports:
        st.caption("No analysis is linked to this segment in the Results index.")
        return
    report_key = f"{key}-analysis-{record['id']}"
    choice = st.selectbox("Saved analysis", list(reports), key=report_key,
                          format_func=lambda value: f"{reports[value]['date'][:10]} · {reports[value]['name']}")
    report = reports[choice]
    node = report["node"] or config.identity()
    reference = (f"{report['task_group']}/{report['run_id']}" if node == config.identity() else
                 "cluster:" + config.job_id(node, f"{report['task_group']}/{report['run_id']}"))
    action, details = st.columns(2)
    details.link_button("Open analysis Results", "?" + urlencode({"job_ref": reference}))
    preview_key = report_key + "-open"
    if action.button("View existing analysis", key=report_key + "-view"):
        st.session_state[preview_key] = choice
    if st.session_state.get(preview_key) != choice:
        return

    # Load and reauthorize the selected saved observation, then let the same
    # reader as Data Browser verify its exact source and retained report hash.
    with database.connection() as connection:
        found = connection.execute("SELECT * FROM molecule_observations WHERE id=? AND namespace='md.analysis'", (choice,)).fetchone()
    if found is None:
        st.info("The saved analysis is no longer available.")
        return
    obs = {**dict(found), "context": json.loads(found["context"]), "metrics": json.loads(found["metrics"])}
    reader = MDArtifactReader(database, user, obs, {
        "node": node, "task_group": report["task_group"], "run_id": report["run_id"],
        "owner_id": report["owner"], "project_id": report["project_id"],
    }, fetch_text=lambda source, relative, desc: _fetch_report_text(
        source, relative, desc, token=token, user_id=user["id"], key=report_key))
    try:
        # Remote report transfer is asynchronous. Refresh checks the same
        # operation instead of queuing additional file requests.
        report_data = reader.report()
        if report_data is None:
            st.button("Refresh analysis preview", key=report_key + "-refresh")
            return
        points = rmsd_preview(report_data, record.get("segment_id", ""), record.get("replica", ""), reader.text)
        if points is None:
            st.button("Refresh analysis preview", key=report_key + "-refresh")
            return
    except (OSError, ValueError, UnicodeError, csv.Error, RuntimeError) as exc:
        st.warning(f"Could not preview this saved analysis: {exc}")
        return
    mean = obs["metrics"].get("backbone_rmsd_mean_angstrom")
    if _finite(mean) is not None:
        st.caption(f"Recorded mean backbone RMSD · {float(mean):.3g} Å")
    if points:
        st.line_chart(points, x="Time (ns)", y="Backbone RMSD (Å)", height=165)
    else:
        st.caption("No backbone RMSD series was recorded for this segment in this report.")
