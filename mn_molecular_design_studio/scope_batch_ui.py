"""Preview bounded batches of normal, independently scheduled analysis jobs."""
from __future__ import annotations

import sqlite3

import streamlit as st

from . import scope_analysis as analysis, scope_interactions as interactions
from . import screening_index as screening, small_molecule_scope as scope
from .database_actions_ui import read_only_workspace
from .runtime import app_home

_BATCH = 20
_ERRORS = (ValueError, OSError, RuntimeError, sqlite3.Error, ImportError)


def resolve(database, user, group, row):
    if group:
        record = next((r for r in screening.comparison(group, row["identity"])
                       if interactions.row_id(r) == interactions.row_id(row)), None)
        if not record or record["pose"].get("sha256") != row["checksum"]:
            raise ValueError("The indexed pose changed.")
        data = screening.registered_pose(user, row["run"], row["candidate"], record["pose"])
        if not data:
            raise ValueError("Waiting for the verified pose to sync.")
        name, receptor = record["pose"]["artifact"], None
    else:
        _, path, receptor = scope.library_pose(database, user, row)
        if not path:
            raise ValueError("No matching coordinates.")
        data, name = path.read_bytes(), path.name
    prepared = analysis.prepared_pose(data, name, receptor, row["identity"][1])
    return data, prepared


def assess(database, user, group, rows, frame=None):
    verified, blocked = [], []
    for row in rows:
        try:
            data, prepared = resolve(database, user, group, row)
            if frame and prepared[3] != frame:
                raise ValueError("The Pharmit query belongs to a different receptor frame.")
            verified.append((row, data, prepared))
        except _ERRORS as exc:
            blocked.append({"Compound": row["identity"][0], "Reason": str(exc)[:240]})
    return verified, blocked


def enqueue(database, user, verified, method, parameters, workflow_schema, submit):
    """Stop at a submission error. Existing jobs can be reused by normal admission."""
    results = []
    schema = workflow_schema(method)
    for row, data, prepared in verified:
        try:
            project = row["project"]
            selected = analysis.save_input(database, user, project, row, data, prepared)
            result = submit(schema, method, dict(parameters, database_source=selected), project, {},
                            analysis.METHODS[method][0])
            job = (result or {}).get("job")
            if not job:
                raise ValueError("Submission was not confirmed.")
            results.append({"Compound": row["identity"][0], "Job": job.get("job_code") or job.get("run_id")})
        except _ERRORS as exc:
            results.append({"Compound": row["identity"][0], "Error": str(exc)[:240]})
            break
    return results


def render(database, user, group, focus, rows, observations, reports, workflow_schema, submit, picked, key, filtered=()):
    from .engine.workflow_engine.workflows.pharmit_pose import parse_reference, stage_reference

    st.markdown("**Analyze poses in the focus run**")
    selected = set(picked).intersection(rows)
    options = {"filtered": f"All {len(rows):,} filtered compounds", "single": "One pose"}
    from_map = set(filtered).intersection(rows)
    if from_map and len(from_map) < len(rows):
        options = {"contacts": f"{len(from_map):,} compounds from the last interaction filter", **options}
    if selected:
        options = {"selected": f"{len(selected):,} selected compounds", **options}
    a, b = st.columns(2)
    mode = a.selectbox("Include", list(options), format_func=options.get, key=key+"-batch-mode")
    method = b.selectbox("Analysis", list(analysis.METHODS),
                         format_func=lambda m: analysis.METHODS[m][0], key=key+"-analysis")
    included = {"contacts": from_map, "selected": selected}.get(mode, rows)
    candidates = sorted((r for r in focus if r["identity"] in included),
                        key=lambda r: (r["identity"], r["candidate"]))
    if not candidates:
        st.info("No poses from this run match your selection.")
        return
    if mode == "single":
        pos = st.selectbox("Pose", range(len(candidates)), format_func=lambda i:
                           f"{candidates[i]['identity'][0]} · {candidates[i]['candidate']}", key=key+"-one")
        candidates = [candidates[pos]]
    key += scope.digest([mode, method, [interactions.row_id(r) for r in candidates]])
    missing = st.checkbox("Only missing measurements", True, key=key+"-missing",
                          help="Zero contacts and failed PoseBusters checks are measurements.")
    counts, eligible = interactions.plan(candidates, method, observations, missing_only=missing)
    cols = st.columns(4)
    for col, label, n in zip(cols, ["Recorded", "Missing", "No pose link", "To verify"],
                             [counts["recorded"], counts["missing"], counts["unlinked"], len(eligible)]):
        col.metric(label, f"{n:,}")
    if method == "analysis.native_ligand_interactions":
        n = sum(interactions.row_id(r) in reports for r in candidates)
        st.caption(f"{n:,} saved contact maps. Imported counts without atom pairs are still measurements. "
                   "New analyses use the original pose, which may differ from a refined assessment.")
    if not missing:
        st.caption("Includes measured poses. New measurements stay separate. Identical requests may reuse a job.")
    if not eligible:
        st.info("No jobs to queue with these settings.")
        return
    project = candidates[0]["project"]
    if (read_only_workspace() or database.root.resolve() != (app_home() / "database").resolve()
            or not workflow_schema or not submit or (not project and candidates[0]["owner"] != user["id"])):
        st.caption("Queueing is unavailable in this view.")
        return
    frame = None
    params = {}
    if method == "analysis.pharmit_pose_match":
        upload = st.file_uploader("Pharmit query in the same receptor frame", type=["json"], key=key+"-query")
        if not upload:
            return
        try:
            frame = parse_reference(upload.getvalue())["frame"]["receptor_sha256"]
        except (ValueError, KeyError) as exc:
            st.warning(str(exc))
            return
    if method == "analysis.rosetta_fastrelax":
        a, b = st.columns(2)
        params["relax_repeats"] = a.number_input("Relax repeats", 1, 5, 1, key=key+"-repeats")
        params["pocket_radius"] = b.number_input("Pocket radius (Å)", 0., 12., 0., key=key+"-radius")
    if len(eligible) > _BATCH:
        st.caption(f"Review up to {_BATCH} poses at a time. Each verified pose uses one scheduler request.")
        start = st.selectbox("Review batch", range(0, len(eligible), _BATCH),
                             format_func=lambda i: f"{i+1}–{min(i+_BATCH, len(eligible))} of {len(eligible):,}",
                             key=key+"-batch-"+str(missing))
        eligible = eligible[start:start+_BATCH]
    key += scope.digest([missing, params, frame, [interactions.row_id(r) for r in eligible]])
    if not st.toggle("Check inputs before queueing", key=key+"-check"):
        return
    with st.spinner("Checking saved coordinates, receptors and ligand identity…"):
        verified, blocked = assess(database, user, group, eligible, frame)
    st.markdown(f"**{len(verified)} ready** · {len(blocked)} blocked")
    if blocked:
        st.dataframe(blocked, hide_index=True, width="stretch")
    if not verified:
        return
    st.dataframe([{"Compound": r["identity"][0], "Pose": r["candidate"], "Target": r["target"]}
                  for r, _, _ in verified], hide_index=True, width="stretch")
    st.caption("Verified inputs are saved in Evaluated structures, in the same project or personal library. "
               "Assessment results are linked back to their original poses.")
    if st.button(f"Save inputs and queue {len(verified)} " + ("job" if len(verified)==1 else "jobs"),
                 key=key+"-queue-"+scope.digest([r["candidate"] for r, _, _ in verified]), type="primary"):
        if frame:
            params["pharmacophore_query"] = str(stage_reference(user["id"], upload.getvalue()))
        results = enqueue(database, user, verified, method, params, workflow_schema, submit)
        if results and "Error" in results[-1]:
            st.error(f"Stopped after {len(results)-1} confirmed submissions. Review the error before retrying.")
        st.dataframe(results, hide_index=True, width="stretch")
