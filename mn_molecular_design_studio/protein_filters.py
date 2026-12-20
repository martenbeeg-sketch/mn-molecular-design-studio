"""Read saved Foldseek assignments and match exact lists within an authorized browser folder."""
from __future__ import annotations

from collections import Counter
import csv
import io
import json

from .database_browser import _key

STRUCTURES = "Structure IDs"
NAMES = "Names or IDs"
SEQUENCES = "Protein sequences"
HEADERS = {STRUCTURES: ("structure id",), NAMES: ("molecule id", "candidate id", "candidate", "name", "design"),
           SEQUENCES: ("sequence", "protein sequence")}
ANY = "Any run"
EVERY = "Every run"
FIRST = "First run only"


def parse_list(text, kind):
    """One exact value per line, FASTA records, or one named column from a browser export."""
    text = text.lstrip("\ufeff").strip()
    if not text:
        return []
    lines = text.splitlines()
    if text.startswith(">"):
        if kind != SEQUENCES:
            raise ValueError("Choose Protein sequences to use FASTA.")
        values = []
        for line in lines:
            if line.startswith(">"):
                values.append([])
            else:
                values[-1].append(line.strip())
        if not all("".join(parts) for parts in values):
            raise ValueError("A FASTA record has no sequence.")
        values = ["".join(parts) for parts in values]
    elif "," in lines[0] or "\t" in lines[0] or lines[0].casefold() in HEADERS[kind]:
        reader = csv.reader(io.StringIO(text), delimiter="\t" if "\t" in lines[0] else ",")
        header = [item.strip().casefold().replace("_", " ") for item in next(reader)]
        column = next((header.index(name) for name in HEADERS[kind] if name in header), None)
        if column is None:
            raise ValueError("Use one value per line or a column headed " + HEADERS[kind][0] + ".")
        values = [row[column] for row in reader if len(row) > column]
    else:
        values = lines
    if kind == SEQUENCES:
        values = ["".join(value.split()).upper() for value in values]
    elif kind == STRUCTURES:
        values = [sid for item in values for sid in item.split(";")]
    elif kind == NAMES:
        values = [value.casefold() for value in values]
    return list(dict.fromkeys(value.strip() for value in values if value.strip()))


def list_matches(index, entries, kind, values):
    requested = set(values)
    matched, filtered = set(), []
    for entry in entries:
        row = entry["result"]
        if kind == STRUCTURES:
            candidates = {entry["structure_id"]}
        elif kind == SEQUENCES:
            chains = [(c.get("chain") or "?", "".join(c["sequence"].split()).upper())
                      for c in index["molecules"][row["molecule_id"]]["components"]
                      if c.get("type") == "protein" and c.get("sequence")]
            candidates = {sequence for _, sequence in chains}
            candidates.add(";".join(f"{chain}:{sequence}" for chain, sequence in chains).upper())
        else:
            result = entry["outcome"]
            originals = [row] if entry["structure_id"] else result["originals"]
            candidates = {str(value).strip().casefold() for value in
                          [entry["label"], result["name"], row["molecule_id"], *result.get("aliases", []),
                           *(item.get("candidate") for item in originals)] if value}
        hits = candidates & requested
        if hits:
            filtered.append(entry)
            matched.update(hits)
    return filtered, [value for value in values if value not in matched]


def _first(metrics, *keys):
    return next((metrics[key] for key in keys if metrics.get(key) not in (None, "")), None)


def _assignment(metrics):
    cluster = _first(metrics, "foldseek_cluster", "cluster_id", "cluster", "diversity_cluster", "diversity.cluster")
    if type(cluster) not in (str, int, float):
        return None
    flag = _first(metrics, "is_representative", "representative", "diversity_representative", "diversity.representative")
    representative = {"true": True, "false": False, "1": True, "0": False}.get(str(flag).casefold())
    size = _first(metrics, "foldseek_cluster_size", "cluster_size", "diversity_cluster_size")
    return str(cluster), representative, size


def saved_runs(database, index, entries):
    """Join through authorized observation and structure IDs. Never match on names or cluster numbers."""
    targets = {(e["result"]["molecule_id"], e["structure_id"]): e["result"].get("model_digests", {}).get(e["structure_id"])
               for e in entries if e["structure_id"]}
    if not targets:
        return {}
    groups = json.dumps(list(index["groups"]))
    molecules = json.dumps(sorted({mid for mid, _ in targets}))
    runs = {}
    with database.connection() as connection:
        rows = connection.execute("""
            SELECT o.id, o.molecule_id, o.context, o.metrics, o.created_at, s.id AS sid, s.group_id
            FROM molecule_observations o JOIN molecule_structures s
              ON s.id=coalesce(nullif(json_extract(o.context,'$.source_structure_id'),''),
                               json_extract(o.context,'$.representation_id'))
             AND s.molecule_id=o.molecule_id
            WHERE o.group_id IN (SELECT value FROM json_each(?))
              AND s.group_id IN (SELECT value FROM json_each(?))
              AND o.molecule_id IN (SELECT value FROM json_each(?))
              AND (lower(coalesce(nullif(json_extract(o.context,'$.candidate.source_tool'),''),o.namespace))
                  IN ('foldseek','analysis.foldseek') OR
                  (lower(o.namespace)='visual_pipeline' AND lower(json_extract(o.metrics,'$.diversity_method'))='foldseek'))
            """, (groups, groups, molecules))
        for row in rows:
            sid, mid = row["sid"], row["molecule_id"]
            run_key = index["evidence_runs"].get(("molecule_observations", row["id"]))
            run = index["runs"].get(run_key)
            if (mid, sid) not in targets or not run:
                continue
            context, metrics = json.loads(row["context"]), json.loads(row["metrics"])
            if any(context.get(field) and context[field] != expected for field, expected in
                   (("source_group_id", row["group_id"]), ("source_molecule_id", mid))):
                continue
            digest = context.get("source_structure_digest") or context.get("structure_digest")
            if digest and str(digest).lower() != targets[mid, sid]:
                continue
            node = str(context.get("node_id") or "")
            key = _key([run_key, node])
            item = runs.setdefault(key, {"name": run["run_id"], "node": node, "date": "", "assignments": {},
                                         "conflicts": set(), "missing": set(), "settings": set()})
            item["date"] = max(item["date"], row["created_at"] or "")
            settings = context.get("settings") or {}
            for name, value in (("Threshold", settings.get("similarity_threshold", metrics.get("diversity_threshold"))),
                                ("Coverage", settings.get("coverage"))):
                if type(value) in (float, int, str):
                    item["settings"].add(f"{name} {value}")
            value = _assignment(metrics)
            statuses = (metrics.get("qc_status"), metrics.get("analysis_status"), context.get("status"))
            if not value or any(status and str(status).casefold() not in ("completed", "complete", "succeeded", "success", "ok")
                                for status in statuses):
                item["missing"].add(sid)
                continue
            if item["assignments"].setdefault(sid, value) != value:
                item["conflicts"].add(sid)

    names = Counter((run["name"], run["node"]) for run in runs.values())
    for key, run in runs.items():
        for sid in run["conflicts"]:
            run["assignments"].pop(sid, None)
        run["missing"].difference_update(run["assignments"], run["conflicts"])
        label = (run["name"], run["node"])
        run["label"] = " · ".join(filter(None, (*label, key[:8] if names[label] > 1 else "")))
    return dict(sorted(runs.items(), key=lambda pair: (pair[1]["date"], pair[0]), reverse=True))


def filter_runs(entries, runs, rules, combine):
    """Apply each run's own cluster filter, then combine the resulting sets of structure IDs."""
    matches = []
    for key, rule in rules.items():
        assignments = runs[key]["assignments"]
        clusters = set(rule["clusters"])
        matches.append({sid for sid, (cluster, representative, _) in assignments.items()
                        if (not clusters or cluster in clusters) and
                        (not rule["representatives"] or representative is True)})
    if combine == EVERY:
        keep = set.intersection(*matches)
    elif combine == FIRST:
        keep = matches[0].difference(*matches[1:])
    else:
        keep = set.union(*matches)
    return [entry for entry in entries if entry["structure_id"] in keep]


def assignment_label(run, sid):
    if sid in run["conflicts"]:
        return "Conflicting records"
    if sid in run["missing"]:
        return "No assignment"
    if sid not in run["assignments"]:
        return "—"
    cluster, flag, size = run["assignments"][sid]
    role = {True: "Rep", False: "Member", None: "?"}[flag]
    return f"{cluster} · {role}" + (f" ({size})" if size is not None else "")


def export_assignments(rows, entries, selected):
    """Give each run its own machine-readable fields across all matching pages."""
    exported = []
    for row, entry in zip(rows, entries, strict=True):
        item = dict(row)
        sid = entry["structure_id"]
        for letter, run in zip("ABCD", selected):
            prefix = f"Foldseek {letter} · "
            item[prefix + "Run"] = run["label"]
            values = run["assignments"].get(sid)
            item[prefix + "Status"] = "Assigned" if values else assignment_label(run, sid)
            for name, value in zip(("Cluster", "Representative", "Cluster size"), values or (None, None, None)):
                item[prefix + name] = value
        exported.append(item)
    return exported
