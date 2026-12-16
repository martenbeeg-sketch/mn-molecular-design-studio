"""Small, project-scoped MD Results records for browsing without opening artifacts."""
from __future__ import annotations

from collections import defaultdict
import hashlib
import json
import re
import unicodedata
from urllib.parse import urlsplit


def _node(context, origin):
    return str(context.get("_replica_node") or context.get("source_node") or context.get("source_node_id")
               or origin.get("_replica_node") or origin.get("source_node") or "")


def _study_key(row, context, origin):
    return (_node(context, origin), row["owner_id"], row["molecule_id"], str(context.get("study_id") or ""),
            str(context.get("selected_complex_run_id") or ""), str(context.get("target_pdb_id") or ""))


def _identifier(parts):
    return hashlib.sha256(json.dumps(parts).encode()).hexdigest()[:20]


def md_engine(value):
    clean = str(value or "").strip()
    if "openmm" in clean.casefold():
        return "OpenMM"
    if "gromacs" in clean.casefold():
        return "GROMACS"
    return clean or "Engine unrecorded"


def indexed_production_segments(database, user, project_id):
    """Query authorized production and report metadata once per browse, without report contents."""
    from mn_molecular_design_studio.auth import require_project_access

    if not project_id:
        return []
    try:
        require_project_access(user, project_id)
    except PermissionError:
        return []
    with database.connection() as connection:
        rows = connection.execute(
            """SELECT o.id, o.group_id, o.molecule_id, o.namespace, o.run_id, o.created_at, g.owner_id,
                      m.name AS molecule_name, g.name AS group_name,
                      json_extract(g.origin,'$._replica_node') AS replica_node,
                      json_extract(g.origin,'$.source_node') AS group_node,
                      json_extract(g.origin,'$.task_group') AS group_task,
                      json_object('study_id', json_extract(o.context,'$.study_id'),
                          'selected_complex_run_id', json_extract(o.context,'$.selected_complex_run_id'),
                          'target_pdb_id', json_extract(o.context,'$.target_pdb_id'),
                          'target_receptor', json_extract(o.context,'$.target_receptor'),
                          'experiment_label', json_extract(o.context,'$.experiment_label'),
                          'compound_id', json_extract(o.context,'$.compound_id'),
                          'dataset_name', json_extract(o.context,'$.dataset_name'),
                          '_replica_node', json_extract(o.context,'$._replica_node'),
                          'source_node', json_extract(o.context,'$.source_node'),
                          'source_node_id', json_extract(o.context,'$.source_node_id'),
                          'source_workstation', json_extract(o.context,'$.source_workstation'),
                          'workstation', json_extract(o.context,'$.workstation'),
                          'source_task_group', json_extract(o.context,'$.source_task_group'),
                          'source_run_id', json_extract(o.context,'$.source_run_id'),
                          'source_production_run_id', json_extract(o.context,'$.source_production_run_id'),
                          'production_status', json_extract(o.context,'$.production_status'),
                          'source_segments', json_extract(o.context,'$.source_segments'),
                          'source_created_at', json_extract(o.context,'$.source_created_at'),
                          'source_completed_at', json_extract(o.context,'$.source_completed_at'),
                          'replica_index', json_extract(o.context,'$.replica_index'),
                          'continuation_of_run_id', json_extract(o.context,'$.continuation_of_run_id'),
                          'trajectory_appended', json_extract(o.context,'$.trajectory_appended'),
                          'requested_ns', json_extract(o.context,'$.requested_target_duration_ns'),
                          'engine', coalesce(json_extract(o.context,'$.md_engine'),json_extract(o.context,'$.settings.md_engine')),
                          'report', json_extract(o.context,'$.source_summary_relative_path'),
                          'report_sha', json_extract(o.context,'$.source_summary_sha256'),
                          'analysis_run_id', json_extract(o.context,'$.analysis_run_id'),
                          'duration_ns', coalesce(json_extract(o.metrics,'$.production_actual_duration_ns'),
                                                  json_extract(o.metrics,'$.production_recorded_segment_duration_ns'))
                      ) AS browse
               FROM molecule_observations o JOIN molecule_groups g ON g.id=o.group_id
               LEFT JOIN molecule_members m ON m.molecule_id=o.molecule_id AND m.group_id=o.group_id
               WHERE o.namespace IN ('md.production','md.analysis')
                 AND g.project_id=? AND coalesce(json_extract(g.origin,'$.project_deleted'),0)=0
               ORDER BY o.created_at DESC, o.id""", (project_id,)
        ).fetchall()

    segments = {}
    saved_reports = defaultdict(dict)
    for row in rows:
        context = json.loads(row["browse"])
        origin = {"_replica_node": row["replica_node"], "source_node": row["group_node"], "task_group": row["group_task"]}
        study = _study_key(row, context, origin)
        if not study[3]:
            continue
        node, owner = study[:2]
        run = str(context["source_run_id"] or row["run_id"])
        segment = str(context["source_production_run_id"] or "")
        date = context["source_completed_at"] or context["source_created_at"] or row["created_at"]
        if row["namespace"] == "md.analysis":
            if not context["report"]:
                continue
            report = {"id": row["id"], "name": context["analysis_run_id"] or run, "date": date,
                      "node": node, "owner": owner, "project_id": project_id, "run_id": run,
                      "task_group": context["source_task_group"] or origin.get("task_group") or "md-analysis",
                      "sha256": context["report_sha"], "path": context["report"]}
            exact = context.get("source_segments") or []
            if segment:
                saved_reports[(study, segment, "")][(run, report["path"])] = report
            for source in exact:
                if isinstance(source, dict) and source.get("study_id") == study[3] and source.get("run_id"):
                    source_run = str(source.get("source_run_relative_path") or "").removeprefix("ligand-md/")
                    saved_reports[(study, str(source["run_id"]), source_run)][(run, report["path"])] = report
            continue
        if (str(context["production_status"] or "").casefold() not in {"completed", "success", "succeeded"}
                or (context["source_task_group"] or origin.get("task_group")) != "ligand-md" or not run or not segment):
            continue
        replica = str(context["replica_index"]) if context["replica_index"] is not None else ""
        ligand = row["molecule_name"] or context["compound_id"] or ""
        collection = context["dataset_name"] or row["group_name"]
        title = context["experiment_label"] or " · ".join(filter(None, (context["target_receptor"], study[-1], ligand))) or collection
        record = {"id": row["id"], "node_id": node, "owner_id": owner, "run_id": run, "study_id": study[3],
                  "segment_id": segment, "study_key": _identifier(study), "title": title, "collection": collection,
                  "target": context["target_receptor"] or "", "pdb": study[-1], "ligand": ligand,
                  "compound_id": context["compound_id"] or "", "engine": md_engine(context["engine"]),
                  "replica": replica, "duration": context["duration_ns"], "date": date,
                  "continuation_of": context["continuation_of_run_id"],
                  "trajectory_appended": None if context["trajectory_appended"] is None else bool(context["trajectory_appended"]),
                  "requested_ns": context["requested_ns"],
                  "workstation": context["workstation"] or context["source_workstation"] or ""}
        segments.setdefault((study, run, segment), record)
    for (study, run, segment), record in segments.items():
        reports = saved_reports.get((study, segment, ""), {}) | saved_reports.get((study, segment, run), {})
        record["reports"] = sorted(reports.values(), key=lambda row: (row["date"], row["id"]), reverse=True)
    _attach_replica_timelines(segments.values())
    return list(segments.values())


def _attach_replica_timelines(records):
    """Keep complete recorded chains visible even if a search filters out a segment."""
    from mn_molecular_design_studio.md_browser import experiment_production

    replicas = defaultdict(list)
    for row in records:
        if row["replica"]:
            replicas[row["study_key"], row["replica"]].append(row)
    for replica in replicas.values():
        by_id = {row["segment_id"]: row for row in replica}
        if len(by_id) != len(replica):
            continue
        observations = [{"namespace": "md.production",
                         "metrics": {"production_actual_duration_ns": row["duration"]},
                         "context": {"source_production_run_id": row["segment_id"], "replica_index": row["replica"],
                                     "continuation_of_run_id": row["continuation_of"], "production_status": "completed",
                                     "trajectory_appended": row["trajectory_appended"],
                                     "requested_target_duration_ns": row["requested_ns"]}} for row in replica]
        timelines = defaultdict(list)
        for chain in experiment_production(observations):
            if len(chain["segments"]) > 1:
                details = [{field: by_id[segment][field] for field in ("segment_id", "engine", "duration", "date")}
                           for segment in chain["segments"]]
                last = chain["segments"][-1]
                timeline = {"duration": chain["duration_ns"], "segments": details,
                            "appended_segment": last if by_id[last]["trajectory_appended"] is True else None}
                for segment in chain["segments"]:
                    timelines[segment].append(timeline)
        for segment, linked in timelines.items():
            if len(linked) == 1:
                by_id[segment]["timeline"] = linked[0]


def source_workstation(reference, job):
    from mn_molecular_design_studio.cluster.config import display_name

    return display_name(job.get("node_name") or urlsplit(reference).netloc or "This workstation")


def browse_records(indexed, jobs):
    """Unify registered segments and completed jobs without duplicating indexed runs."""
    sources = {}
    local_node = None
    if any(entry["node_id"] for entry in indexed):
        from mn_molecular_design_studio.cluster.config import identity

        local_node = identity()
    for reference, job in jobs.items():
        node = urlsplit(reference).netloc
        job_identity = job["run_id"], str(job.get("owner_id") or "")
        sources[(node, *job_identity)] = reference
        if not node and local_node:
            sources[(local_node, *job_identity)] = reference
    rows = []
    covered = set()
    for entry in indexed:
        source = sources.get((entry["node_id"], entry["run_id"], entry["owner_id"]))
        job = jobs.get(source, {})
        if source:
            covered.add(source)
        rows.append({**entry, "source": source, "job_name": job.get("campaign_name") or "", "job_code": job.get("job_code"),
                     "workstation": source_workstation(source, job) if source else entry["workstation"],
                     "available": bool(source) and job.get("availability", "online") == "online"})
    for source, job in jobs.items():
        if source in covered:
            continue
        title = job.get("campaign_name") or job.get("display_tool") or job.get("tool") or "MD run"
        identifier = _identifier((source,))
        rows.append({"id": identifier, "study_key": identifier, "title": title, "collection": "",
                     "engine": md_engine(job.get("current_engine") or job.get("tool")), "replica": "",
                     "run_id": job["run_id"], "source": source, "job_name": title, "job_code": job.get("job_code"),
                     "workstation": source_workstation(source, job), "available": job.get("availability", "online") == "online",
                     "date": job.get("completed_at") or job.get("created_at") or "", "reports": []})
    return rows


def _search_text(value):
    value = unicodedata.normalize("NFKC", value).casefold().replace("α", "alpha").replace("β", "beta")
    value = re.sub(r"\bt(?:h)?r\s*[-–·]?\s*(?:alpha|a)\b", "thra", value)
    value = re.sub(r"\bt(?:h)?r\s*[-–·]?\s*(?:beta|b)\b", "thrb", value)
    return " ".join(re.findall(r"\w+", value))


def matching_studies(rows, *, query="", engines=(), workstation="", availability="", analysis=""):
    """Match individual segments before grouping results and paging them in the UI."""
    normalized = _search_text(query)
    replica_filter = re.search(r"\breplica (\d+)\b", normalized)
    terms = re.sub(r"\breplica \d+\b", "", normalized).split()
    matches = defaultdict(list)
    for row in rows:
        if replica_filter and int(replica_filter[1]) != (int(row["replica"]) if row["replica"].isdigit() else None):
            continue
        if (engines and row["engine"] not in engines) or (workstation and row["workstation"] != workstation):
            continue
        if availability and row["available"] != (availability == "Available Results jobs"):
            continue
        if analysis and bool(row["reports"]) != (analysis == "Has linked analysis"):
            continue
        if terms:
            target = _search_text(row.get("target", ""))
            if target and any(term in {"thra", "thrb"} and term not in target.split() for term in terms):
                continue
            label = " ".join(str(row.get(field) or "") for field in (
                "title", "target", "pdb", "ligand", "compound_id", "collection", "job_name", "job_code",
                "engine", "workstation", "run_id", "segment_id",
            ))
            text = _search_text(label + " replica " + row["replica"])
            if not all(term in text for term in terms):
                continue
        matches[row["study_key"]].append(row)
    for records in matches.values():
        records.sort(key=lambda row: (row["date"], row["id"]), reverse=True)
    return sorted(matches.values(), key=lambda records: (records[0]["date"], records[0]["study_key"]), reverse=True)
