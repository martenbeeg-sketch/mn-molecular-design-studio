"""On-demand compound coverage from visible records. No extra result copies."""
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path

from . import analysis_files
from .small_molecule_scope import ENGINES, number


def _members(conn, group):
    return [dict(row) for row in conn.execute("""
        SELECT m.molecule_id AS id, m.name, json_extract(m.metadata,'$.compound_id') AS cid,
               (SELECT count(*) FROM molecule_structures s
                WHERE s.group_id=m.group_id AND s.molecule_id=m.molecule_id) AS inputs
        FROM molecule_members m
        WHERE m.group_id=? AND EXISTS (SELECT 1 FROM json_each(m.components) c
                                     WHERE json_extract(c.value,'$.type')='small_molecule')
        ORDER BY m.name COLLATE NOCASE,m.molecule_id
    """, (group,))]


def _observations(conn, group, visible):
    groups = [row[0] for row in conn.execute("""
        SELECT g.id FROM molecule_groups src JOIN molecule_groups g ON
          (g.id=src.id OR (src.project_id!='' AND g.project_id=src.project_id AND g.owner_id=src.owner_id))
        WHERE src.id=? AND g.id IN (SELECT value FROM json_each(?))
    """, (group, json.dumps(visible)))]
    return conn.execute("""
        SELECT o.id, o.molecule_id, o.group_id, o.namespace, o.run_id,
               json_extract(o.context,'$.legacy_run_id') AS attempt,
               json_extract(o.context,'$.target_structure_digest') AS receptor,
               coalesce(json_extract(o.context,'$.row.replicate'),json_extract(o.context,'$.replicate')) AS replicate,
               json_extract(o.context,'$.row.compound_id') AS cid,
               json_extract(o.context,'$.compound_form') AS form,
               json_extract(o.context,'$.campaign_evidence') AS evidence,
               json_extract(o.context,'$.status') AS status,
               coalesce(json_extract(o.metrics,'$.estimated_dg_reu'),
                        json_extract(o.metrics,'$.best_score_kcal_mol'),
                        json_extract(o.metrics,'$.cnn_score'),
                        json_extract(o.metrics,'$.score')) AS score,
               s.id AS pose, s.path AS local_path, s.format AS format,
               json_extract(s.context,'$.portable_sha256') AS sha
          FROM molecule_observations o
          LEFT JOIN molecule_structures s ON s.id=json_extract(o.context,'$.representation_id')
                 AND s.group_id=o.group_id AND s.molecule_id=o.molecule_id
         WHERE o.group_id IN (SELECT value FROM json_each(?))
           AND (json_extract(o.context,'$.task_group') IN ('docking','ligand-docking')
                OR json_extract(o.context,'$.workflow_role')='docking')
           AND coalesce(json_extract(o.context,'$.input_role'),'')=''
    """, (json.dumps(groups),))


def _report_ready(root, evidence, ready):
    key = evidence.get("node"), evidence.get("bundle")
    if key not in ready:
        try:
            path = analysis_files.location(root, *key)
            ready[key] = bool(analysis_files.receipt(path))
        except (OSError, ValueError, TypeError, KeyError):
            ready[key] = False
    return ready[key]


def coverage(database, user, group_id):
    """Distinguish source evidence from a coincidentally shared molecular identity."""
    allowed = database._visible_ids(user, scope="all", collection="all")
    if group_id not in allowed:
        raise PermissionError("Dataset is not accessible")
    with database.connection() as conn:
        conn.execute("BEGIN")
        group = database._group(conn, group_id, user)
        origin = group["origin"]
        source = origin.get("source_import_run_id") if origin.get("source_application") == "MN-Ligand" else None
        members = _members(conn, group_id)
        unique = Counter(m["cid"] for m in members)
        by_id = {m["cid"]: m["id"] for m in members if m["cid"] and unique[m["cid"]] == 1}
        by_molecule = {m["id"]: m["cid"] for m in members}
        found = defaultdict(list)
        ready = {}
        for r in _observations(conn, group_id, allowed):
            if r["status"] not in (None, "", "completed", "success"):
                continue
            form = json.loads(r["form"]) if r["form"] else {}
            if r["group_id"] == group_id:
                key, link = r["molecule_id"], "Dataset"
            elif source and form.get("import_id") == source:
                if form.get("attempt") != r["attempt"] or form.get("compound_id") != r["cid"]:
                    continue
                key, link = by_id.get(r["cid"]), "Import"
            elif (not form.get("import_id") and r["cid"]
                  and by_molecule.get(r["molecule_id"]) == r["cid"]):
                # Exact stored molecule plus supplier ID. This is not a provenance link.
                key, link = r["molecule_id"], "Same compound"
            else:
                continue
            if key not in by_molecule:
                continue
            evidence = json.loads(r["evidence"]) if r["evidence"] else {}
            attempt = (r["namespace"], r["run_id"], r["attempt"], r["receptor"], form.get("smiles"))
            found[key].append(dict(engine=ENGINES.get(r["namespace"], r["namespace"]), link=link,
                                   note=form.get("selection") if link == "Import" else None,
                                   file=(r["local_path"], r["format"], r["sha"]) if r["pose"] else None,
                                   archive=(evidence.get("node"), evidence.get("bundle")) if evidence else None,
                                   attempt=attempt, replicate=r["replicate"], pose=r["pose"],
                                   scored=number(r["score"]) is not None, report=bool(evidence.get("count")),
                                   available=bool(evidence and _report_ready(database.root, evidence, ready))))
    return [(member, found[member["id"]]) for member in members]


def overview(items, engine=None):
    rows = []
    for m, observations in items:
        selected = [o for o in observations if not engine or o["engine"] == engine]
        attempts = {o["attempt"] for o in selected}
        slots = defaultdict(set)
        for o in selected:
            if o["pose"]:
                slots[o["attempt"], o["replicate"]].add(o["pose"])
        rows.append({
            "Compound": m["cid"] or m["name"], "Name": m["name"],
            "Link": ", ".join(sorted({o["link"] for o in selected})) or "No link",
            "Input 3D": m["inputs"], "Engines": ", ".join(sorted({o["engine"] for o in selected})),
            "Attempts": len(attempts), "Scores": sum(o["scored"] for o in selected),
            "Poses": sum(map(len, slots.values())),
            "Analysed": sum(o["report"] and o["available"] for o in selected),
            "Pending": sum(o["report"] and not o["available"] for o in selected),
            "Extra": sum(len(ids) - 1 for ids in slots.values()),
        })
    return rows


def pose_breakdown(items, engine=None):
    """Count independent replicates within each compound, engine and target attempt."""
    counts = Counter()
    for _, observations in items:
        repeats = defaultdict(set)
        for o in observations:
            if o["pose"] and (not engine or engine == o["engine"]):
                repeats[o["attempt"]].add(str(o["replicate"] or ""))
        counts.update(map(len, repeats.values()))
    return counts


def storage(root, items, engine=None):
    """Verify local, content-addressed copies only. Never fetch or open a Results path."""
    root = Path(root).resolve()
    files, archives = set(), set()
    totals = Counter()
    for _, records in items:
        for r in records:
            if engine and r["engine"] != engine:
                continue
            if r.get("file"):
                files.add(r["file"])
            if r.get("archive"):
                archives.add(r["archive"])
    for name, fmt, sha in files:
        try:
            if not sha or not analysis_files.SHA.fullmatch(sha) or not name or not str(fmt).isalnum():
                raise ValueError
            path = root / "molecular_files" / sha[:2] / (sha + "." + fmt.lower())
            if str(path) != name or path.resolve() != path or not path.is_file():
                raise ValueError
            models = 0
            first = None
            if fmt.lower() == "pdbqt":
                h = hashlib.sha256()
                size = 0
                with path.open("rb") as stream:
                    for line in stream:
                        size += len(line)
                        h.update(line)
                        if line.startswith(b"MODEL "):
                            models += 1
                        if first is None and line.startswith(b"ENDMDL"):
                            first = size
                actual = h.hexdigest()
            else:
                actual = analysis_files.checksum(path)
                size = path.stat().st_size
            if actual != sha:
                raise ValueError
            totals["local"] += 1
            totals["bytes"] += size
            if models > 1:
                totals["multi"] += 1
                totals["extra_models"] += models - 1
                if first is not None:
                    totals["after_first"] += size - first
        except (ValueError, OSError, TypeError):
            totals["unverified"] += 1
    for node, bundle in archives:
        try:
            path = analysis_files.location(root, node, bundle)
            if path.resolve() != path or not analysis_files.receipt(path):
                raise ValueError
            totals["archives"] += 1
            totals["archive_bytes"] += path.stat().st_size
        except (KeyError, ValueError, OSError, TypeError):
            totals["unavailable"] += 1
    return totals
