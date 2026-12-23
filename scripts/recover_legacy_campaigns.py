"""Restore MN-Ligand campaign evidence on its owner. Plan only unless a checked digest is supplied."""
import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import re

from mn_molecular_design_studio.compound_forms import attempt_forms
from mn_molecular_design_studio.library_curation import encoded
from mn_molecular_design_studio.molecular_database import MolecularDatabase
from scripts.recover_legacy_rosetta import (
    check, check_attempt, connect, digest, indexed, read, records, table,
)


def inside(root, relative):
    path = root / relative
    check(not Path(relative).is_absolute() and path.is_relative_to(root) and path.resolve() == path and path.is_file(), "Missing or unsafe source")
    return path


def completed(run, project, owner):
    marker = read(inside(run, "molecular_design_studio.json"))
    meta = read(inside(run, "metadata.json"))
    aggregate = read(inside(run, "mn_ligand_aggregate.json"))
    manifest = read(inside(run, "artifacts/replicates/manifest.json"))
    check(marker["studio_owner_id"] == meta["studio_owner_id"] == owner
          and marker["project_id"] == meta["project_id"] == project
          and marker["migration_source"] == "MN-Ligand" and project
          and meta["status"] == "completed" and read(inside(run, "result.json"))["success"] is True,
          "Foreign or unfinished campaign")
    attempts = indexed(manifest["attempts"], "run_id")
    check(run.name == manifest["aggregate_run_id"] == meta["run_id"]
          and set(aggregate["source_run_ids"]) == {a for a, in attempts}
          and len(aggregate["source_run_ids"]) == len(attempts), "Inconsistent aggregate")
    for (aid,), entry in attempts.items():
        check(re.fullmatch(r"[a-zA-Z0-9_-]+", aid), "Unsafe attempt")
        folder = run / "artifacts/replicates" / aid
        child = read(inside(folder, "metadata.json"))
        check(child["run_id"] == aid and child["status"] == entry["status"], "Conflicting attempt")
        if entry["status"] in ("failed", "cancelled", "paused"):
            continue
        check(entry["status"] == "completed" and child["studio_owner_id"] == owner
              and child["project_id"] == project, "Foreign or incomplete attempt")
        yield folder, entry, child, marker, aggregate


class References:
    """Resolve ligand form and receptor independently, inside one local owner/project."""

    def __init__(self, conn, project, owner):
        self.ligands = defaultdict(set)
        self.targets = defaultdict(set)
        for row in conn.execute("""
            SELECT o.group_id,o.molecule_id,o.context,m.components,g.origin,g.import_method
            FROM molecule_observations o JOIN molecule_members m USING (group_id,molecule_id)
            JOIN molecule_groups g ON g.id=o.group_id
            WHERE g.project_id=? AND g.owner_id=? AND o.namespace IN ('gnina','vina','udp')
        """, (project, owner)):
            ctx = json.loads(row["context"])
            if ctx.get("_replica_node") or json.loads(row["origin"]).get("_replica_node"):
                continue
            if row["import_method"] != "tool_inputs" or ctx.get("status") != "completed":
                continue
            group = row["group_id"]
            components = json.loads(row["components"])
            if len(components) == 1 and components[0].get("smiles"):
                self.ligands[ctx["row"]["compound_id"], components[0]["smiles"]].add((group, row["molecule_id"]))
            self.targets[group, ctx["target_pdb_id"], ctx["prepared_target_run_id"],
                         ctx["target_structure_digest"]].add((ctx["target_molecule_id"], ctx["target_structure_id"]))

    def resolve(self, conn, source):
        members, groups = {}, set()
        for cid, smiles in source["ligands"].items():
            matches = self.ligands[cid, smiles]
            check(len(matches) == 1, "Missing or ambiguous compound form")
            group, members[cid] = next(iter(matches))
            groups.add(group)
        check(len(groups) == 1, "Conflicting ligand groups")
        group = groups.pop()
        rec = source["receptor"]
        sha = rec["target_structure_digest"]
        matches = self.targets[group, rec["target_pdb_id"], rec["prepared_target_run_id"], sha]
        check(len(matches) == 1, "Missing or ambiguous receptor preparation")
        target, structure = next(iter(matches))
        saved = conn.execute("SELECT path FROM molecule_structures WHERE group_id=? AND molecule_id=? AND id=?",
                             (group, target, structure)).fetchone()
        check(saved and digest(Path(saved[0]).read_bytes()) == sha, "Stored receptor mismatch")
        return group, members, dict(rec, target_molecule_id=target, target_structure_id=structure,
                                    target_path=saved[0], receptor_match="saved_preparation_and_input_sha256")


def rosetta(conn, database, run, project, owner, refs):
    for folder, attempt, child, marker, aggregate in completed(run, project, owner):
        check(aggregate["tool"].lower() in ("rosettaligand", "openvs") and child["engine"] == "openvs"
              and not (folder / "input/recovery_manifest.json").exists(), "Unexpected engine or merged retry")
        for name in ("input.json", "input/compounds.tsv", "input/receptor.pdb", "openvs_replicate_summary.csv"):
            inside(folder, name)
        if (folder / "excluded_compounds.tsv").exists():
            inside(folder, "excluded_compounds.tsv")
        scores = indexed(table(inside(folder, "openvs_scores.csv")), "compound_id", "replicate")
        check(scores, "Empty completed attempt")
        meta = dict(child, pdb_id=aggregate["pdb_id"], campaign_name=aggregate["campaign_name"])
        source = check_attempt(run, meta, folder, scores, attempt, [], campaign=True)
        links = refs.resolve(conn, source)
        for structure, observation in records(database, run, marker["workstation_name"].upper(), source, links):
            ctx = json.loads(observation[6])
            yield structure, observation, source["poses"][ctx["compound_id"], ctx["replicate"]][0]


def campaigns(catalog, base, project, owner):
    for row in catalog.execute("""
        SELECT j.run_relative_path,j.run_id,j.tool,j.task_group,r.path AS root_path FROM jobs j
        JOIN storage_roots r ON r.id=j.storage_root_id
        WHERE j.project_id=? AND j.owner_id=? AND j.status='completed' AND j.run_id GLOB 'mnligand-*'
        AND j.task_group IN ('docking','refolding','pose-validation','interaction-analysis')
        ORDER BY j.run_id
    """, (project, owner)):
        if Path(row["root_path"]).resolve() != base:
            continue
        run = base / row["task_group"] / row["run_id"]
        check(re.fullmatch(r"mnligand-[a-zA-Z0-9_-]+", run.name) and run.name == row["run_id"]
              and run.relative_to(base).as_posix() == row["run_relative_path"] and run.resolve() == run
              and run.is_dir(), "Catalog path mismatch")
        yield run, row["tool"]

def selector(ctx):
    """Stable attempt, compound and replicate, independent of peer-local SQL keys."""
    if ctx.get("legacy_run_id") and ctx.get("row"):
        row = ctx["row"]
        check(row["legacy_run_id"] == ctx["legacy_run_id"], "Conflicting attempt in score")
        return ctx["legacy_run_id"], row["compound_id"], str(int(row["replicate"]))
    parts = ctx.get("candidate_id", "").split("::")
    if len(parts) == 3 and re.fullmatch("legacy-replicate-[0-9]+", parts[2]):
        return parts[0], parts[1], str(int(parts[2].rsplit("-", 1)[1]))


def report_table(folder, tool):
    quality = tool == "PoseBusters"
    inputs = indexed(table(inside(folder, "input/validation_inputs.csv" if quality
                                  else "input/interaction_inputs.csv")), "pose_id")
    summaries = indexed(table(inside(folder, "posebusters_summary.csv" if quality
                                     else "interaction_summary.csv")), "pose_id")
    check(inputs and inputs.keys() == summaries.keys(), "Incomplete report")
    contacts = defaultdict(list)
    if not quality:
        for hit in table(inside(folder, "interactions.csv")):
            key = (hit["pose_id"],)
            check(key in inputs and hit["compound_id"] == inputs[key]["compound_id"]
                  and hit["replicate"] == inputs[key]["replicate"], "Interaction identity mismatch")
            contacts[key].append(hit)
    for key, row in inputs.items():
        summary = summaries[key]
        check(all(row[field] == summary[field] for field in
                  ("compound_id", "replicate", "source_engine", "prediction")), "Report identity mismatch")
        if not quality and summary.get("interaction_count"):
            check(len(contacts[key]) == int(summary["interaction_count"]), "Incomplete interaction table")
        yield row, summary, contacts[key]


def checked_coordinate(folder, item, cache):
    name = item["mol_pred"] or item["complex_file"]
    path = folder / name
    check(path.parent in (folder / "input/poses", folder / "input/complexes")
          and path.suffix in (".sdf", ".pdb", ".cif") and path.stem == item["pose_id"],
          "Unexpected report coordinate path")
    if path not in cache:
        data = inside(folder, name).read_bytes()
        check(data and len(data) <= 32 * 1024**2, "Invalid report coordinates")
        cache[path] = digest(data)
    return path, cache[path]


def evidence(run, tool, project, owner, parents, lookup, cache, counts):
    for folder, attempt, child, marker, aggregate in completed(run, project, owner):
        parent = child["parent_run_id"]
        job = read(inside(folder, "input.json"))["source_job"]
        check(parent in parents and job["run_id"] == parent and job["task_group"] == child["source_task_group"]
              and aggregate["tool"] == tool, "Missing or conflicting report parent")
        source_run, source_engine = parents[parent]
        check(job["task_group"] == source_run.parent.name
              and job["tool"] == ("openvs" if source_engine == "RosettaLigand" else source_engine),
              "Conflicting source engine")
        for item, summary, contacts in report_table(folder, tool):
            key = (parent, item["compound_id"], str(int(item["replicate"])))
            check(key in lookup, "Unknown compound or replicate in " + folder.name)
            oid, context = lookup[key]
            check(context["run_id"] == source_run.name, "Wrong parent aggregate")
            path, sha = checked_coordinate(folder, item, cache)
            relative = item["source_artifact_path"]
            if job["task_group"] == "docking":
                row = context["row"]
                if source_engine in ("RosettaLigand", "openvs"):
                    check(relative == row["pose_file"] and item["prediction"] == "pose 1"
                          and sha == context["structure_digest"], "Rosetta pose mismatch")
                else:
                    check(Path(relative).suffix == ".sdf" and
                          Path(relative).with_suffix(".pdbqt").as_posix() == row["pose_file"]
                          and re.fullmatch("pose [1-9][0-9]*", item["prediction"]), "Conflicting docking artifact")
            else:
                check(relative.startswith("output/") and item["compound_id"] in Path(relative).name
                      and relative.endswith(".cif"), "Conflicting model artifact")
            # A different pose or prediction in this replicate is related evidence only.
            match = sha == context.get("structure_digest")
            counts["exact" if match else "related"] += 1
            yield oid, path, dict(method=tool, run=run.name, attempt=folder.name, parent=parent,
                                  matched=match, coordinate=sha + path.suffix, source=relative,
                                  summary=summary, contacts=contacts)
        counts[tool] += 1

def exact_checks(reports):
    """Only unambiguous measurements on identical coordinates can drive pose filters."""
    values = defaultdict(set)
    for result in reports:
        if not result["matched"]:
            continue
        row = result["summary"]
        if result["method"] == "PoseBusters" and not row.get("input_preparation_error"):
            for field in ("passed_all", "passed_test_count", "failed_test_count"):
                if row.get(field):
                    values["posebusters_" + field].add(row[field])
        if result["method"] == "Native MD geometry" and row.get("success", "").lower() == "true":
            if row.get("contacted_residue_count"):
                values["native_ligand_contact_residues"].add(row["contacted_residue_count"])
    return {field: next(iter(items)) for field, items in values.items() if len(items) == 1}


class Plan:
    def __init__(self, database, node, project, owner):
        self.database = database
        self.node = node
        self.access = dict(owner_id=owner, project_id=project)
        self.counts = Counter()
        self.inserts = {}
        self.updates = {}
        self.bundles = {}
        self.observations = {}
        self.coordinates = {}

    def add_campaign(self, conn, jobs):
        project, owner = self.access["project_id"], self.access["owner_id"]
        refs = References(conn, project, owner)
        parents, lookup = {}, {}
        existing, forms = {}, {}
        for run, tool in jobs:
            if run.parent.name not in ("docking", "refolding") or tool == "Nesso-1":
                continue
            for folder, *_ in completed(run, project, owner):
                check(folder.name not in parents, "Parent belongs to multiple aggregates")
                parents[folder.name] = run, tool
                if run.parent.name == "docking":
                    forms[folder.name] = attempt_forms(folder)
            saved = {r["id"]: tuple(r) for r in conn.execute("""
                SELECT o.* FROM molecule_observations o JOIN molecule_groups g ON o.group_id=g.id
                WHERE o.run_id=? AND g.project_id=? AND g.owner_id=?
                  AND json_extract(g.origin,'$._replica_node') IS NULL
            """, (run.name, project, owner))}
            existing.update(saved)
            if tool.lower() in ("rosettaligand", "openvs"):
                generated = {}
                for s, o, path in rosetta(conn, self.database, run, project, owner, refs):
                    check(o[0] not in self.inserts, "Duplicate generated score")
                    self.inserts[o[0]] = s, o, path
                    generated[o[0]] = o
                check(not saved or generated.keys() == saved.keys(), "Partial Rosetta import")
                saved = generated
            for oid, obs in saved.items():
                ctx = json.loads(obs[6])
                key = selector(ctx)
                if key is None:
                    continue
                check(key[0] in parents and parents[key[0]][0] == run and key not in lookup
                      and ctx.get("status") == "completed" and not ctx.get("_replica_node"),
                      "Ambiguous or foreign parent observation")
                if key[0] in forms:
                    form = forms[key[0]].get(key[1])
                    check(form and ctx.get("compound_form", form) == form, "Missing or conflicting docking input")
                    ctx["compound_form"] = form
                    obs = (*obs[:6], encoded(ctx), obs[7])
                    self.counts["forms"] += 1
                    if oid in self.inserts:
                        s, _, path = self.inserts[oid]
                        self.inserts[oid] = s, obs, path
                lookup[key] = oid, ctx
                self.observations[oid] = obs
        cache = {}
        reports = defaultdict(list)
        for run, tool in jobs:
            if run.parent.name not in ("interaction-analysis", "pose-validation"):
                continue
            check(tool in ("Native MD geometry", "PLIP", "PandaMap", "PoseBusters"), "Unsupported analysis")
            for oid, path, item in evidence(run, tool, project, owner, parents, lookup, cache, self.counts):
                self.coordinates[item["coordinate"]] = path
                reports[oid].append(item)
        self.attach(reports, conn, existing)
        self.counts["poses"] = len(self.inserts)
        for oid in self.inserts.keys() & existing.keys():
            s, o, _ = self.inserts[oid]
            saved = conn.execute("SELECT * FROM molecule_structures WHERE id=?", (s[0],)).fetchone()
            check(existing[oid] == o and saved and tuple(saved) == s
                  and digest(Path(s[3]).read_bytes()) == json.loads(s[6])["content_sha256"], "Conflicting saved pose")
            del self.inserts[oid]
        for oid, obs in self.observations.items():
            if oid in self.inserts or oid not in existing or obs == existing[oid]:
                continue
            previous = json.loads(existing[oid][6])
            check(not previous.get("campaign_evidence") or
                  previous["campaign_evidence"] == json.loads(obs[6]).get("campaign_evidence"),
                  "Conflicting previous analysis")
            self.updates[oid] = obs[6], existing[oid][6]

    def attach(self, reports, conn, existing):
        from mn_molecular_design_studio import analysis_files as files
        per_run = defaultdict(dict)
        for oid, details in reports.items():
            obs = self.observations[oid]
            run = obs[4]
            members = per_run[run]
            ctx = json.loads(obs[6])
            previous = json.loads(existing[oid][6]).get("campaign_evidence") if oid in existing else None
            # Retain the immutable layout of archives already published by older releases.
            reuse = not previous or previous.get("coordinate_storage") == "representation"
            if reuse and any(r["matched"] for r in details):
                if oid in self.inserts:
                    structure, _, source = self.inserts[oid]
                    check(structure[:3] == (ctx["representation_id"], obs[1], obs[2])
                          and digest(source.read_bytes()) == ctx["structure_digest"], "Unverified pose")
                else:
                    stored = files.representation(conn, obs[2], obs[1], ctx.get("representation_id"))
                    reuse = bool(files.verified_coordinate(self.database.root, stored, ctx["structure_digest"]))
                    check(reuse or not previous, "Missing shared coordinates")
            for report in details:
                name = report["coordinate"]
                if reuse and report["matched"]:
                    check(Path(name).stem == ctx["structure_digest"], "Conflicting pose identity")
                    report["coordinate_storage"] = "representation"
                    self.counts["shared_coordinates"] += 1
                    continue
                members[name] = self.coordinates[name], Path(name).stem
            data = encoded(dict(observation=oid, run=run, reports=details)).encode()
            members[oid + ".json"] = data, digest(data)
        for run, members in per_run.items():
            inventory = sorted((name, sha) for name, (_, sha) in members.items())
            bundle = files.key("mn-ligand-reports-v1", self.node, self.access, run, inventory)
            self.bundles[bundle] = members
            for name, (payload, sha) in members.items():
                if not name.endswith(".json"):
                    continue
                oid = name[:-5]
                obs = self.observations[oid]
                ctx = json.loads(obs[6])
                ctx["campaign_evidence"] = dict(node=self.node, bundle=bundle, sha256=sha,
                                                count=len(reports[oid]), checks=exact_checks(reports[oid]))
                if any(r.get("coordinate_storage") for r in reports[oid]):
                    ctx["campaign_evidence"]["coordinate_storage"] = "representation"
                obs = (*obs[:6], encoded(ctx), obs[7])
                self.observations[oid] = obs
                if oid in self.inserts:
                    s, _, path = self.inserts[oid]
                    self.inserts[oid] = s, obs, path

    def summary(self):
        facts = [self.access, self.node, sorted(self.bundles),
                 sorted((oid, digest(encoded((s, o)).encode())) for oid, (s, o, _) in self.inserts.items()),
                 sorted((oid, digest(new.encode()), digest(old.encode())) for oid, (new, old) in self.updates.items())]
        portable = {s[3]: path for s, _, path in self.inserts.values() if not Path(s[3]).exists()}
        coordinate_bytes = sum(path.stat().st_size for path in portable.values())
        from mn_molecular_design_studio import analysis_files as files
        analysis_bytes = sum(len(data) if isinstance(data, bytes) else data.stat().st_size
                             for key, members in self.bundles.items()
                             if not files.receipt(files.location(self.database.root, self.node, key))
                             for data, _ in members.values())
        return dict(**self.counts, add=len(self.inserts), update=len(self.updates),
                    new_coordinate_bytes=coordinate_bytes, new_analysis_bytes_uncompressed=analysis_bytes,
                    bundles=len(self.bundles), digest=digest(encoded(facts).encode()))

    def store(self):
        from mn_molecular_design_studio import analysis_files as files
        import zipfile
        for s, _, path in self.inserts.values():
            data = path.read_bytes()
            check(digest(data) == json.loads(s[6])["content_sha256"], "Pose changed after planning")
            saved = self.database._store_file(path.name, data)
            check(str(saved) == s[3] and digest(saved.read_bytes()) == digest(data), "Stored pose changed")
        for identifier, members in self.bundles.items():
            path = files.location(self.database.root, self.node, identifier)
            files.write(path, ((name, data, sha) for name, (data, sha) in members.items()), access=self.access)
            check(files.verify(path).get("access") == self.access, "Conflicting report access")
            with zipfile.ZipFile(path) as archive:
                check({info.filename: info.comment.decode() for info in archive.infolist()}
                      == {name: v[1] for name, v in members.items()}, "Conflicting stored report")

    def publish(self, conn):
        check(conn.in_transaction, "Recovery requires a transaction")
        conn.executemany("INSERT INTO molecule_structures VALUES (?,?,?,?,?,?,?,?)",
                         (s for s, _, _ in self.inserts.values()))
        conn.executemany("INSERT INTO molecule_observations VALUES (?,?,?,?,?,?,?,?)",
                         (o for _, o, _ in self.inserts.values()))
        for oid, (new, old) in self.updates.items():
            cur = conn.execute("UPDATE molecule_observations SET context=? WHERE id=? AND context=?", (new, oid, old))
            check(cur.rowcount == 1, "Observation changed before import")


def fingerprint(conn, owner, project):
    """Cover both changed rows and the exact local members/targets on which the plan relies."""
    import hashlib
    h = hashlib.sha256()
    for name in ("molecule_groups", "molecule_members", "molecule_structures", "molecule_observations"):
        group = "id" if name == "molecule_groups" else "group_id"
        for row in conn.execute(f"""
            SELECT * FROM {name} WHERE {group} IN
            (SELECT id FROM molecule_groups WHERE owner_id=? AND project_id=?
             AND json_extract(origin,'$._replica_node') IS NULL)
            ORDER BY 1,2
        """, (owner, project)):
            h.update(encoded(tuple(row)).encode())
    return h.hexdigest()


def recover(root, base, project, admin_id, *, apply_digest=None, backup=None):
    root, base = root.resolve(), base.resolve()
    check(root.is_dir() and base.is_dir() and project and admin_id, "Expected existing database and runs")
    database = MolecularDatabase(root)
    node = (root.parent / "cluster/node-id").read_text().strip()
    storage = read(root.parent / "cluster/storage-location.json")
    check(node and node == storage["node_id"] and base == Path(storage["root"]).resolve(),
          "Use the owning workstation's active storage")
    with connect(root / "user_access.sqlite3") as access:
        check(access.execute("SELECT id FROM users WHERE id=? AND role='admin' AND disabled=0",
                             (admin_id,)).fetchone(), "Require an enabled owner admin")
    plan = Plan(database, node, project, admin_id)
    with connect(root / "job_catalog.sqlite3") as catalog:
        jobs = list(campaigns(catalog, base, project, admin_id))
    check(jobs, "No local campaign for this owner and project")
    with connect(database.path) as conn:
        conn.execute("BEGIN")
        before = fingerprint(conn, admin_id, project)
        plan.add_campaign(conn, jobs)
    summary = plan.summary()
    summary["digest"] = digest(encoded([summary, before]).encode())
    if not apply_digest or not (plan.inserts or plan.updates):
        return summary
    check(apply_digest == summary["digest"], "Plan changed")
    check(backup and not backup.samefile(database.path), "Require separate pre-import snapshot")
    with connect(backup) as conn:
        check(conn.execute("PRAGMA quick_check").fetchone()[0] == "ok"
              and fingerprint(conn, admin_id, project) == before, "Invalid recovery snapshot")
    plan.store()
    with connect(database.path, "rw") as conn, conn:
        conn.execute("BEGIN IMMEDIATE")
        check(fingerprint(conn, admin_id, project) == before, "Source library changed")
        plan.publish(conn)
    return dict(summary, applied=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True, help="Local Studio database directory")
    parser.add_argument("--base", type=Path, required=True, help="Local Studio workdir/runs")
    parser.add_argument("--project", required=True)
    parser.add_argument("--admin-id", required=True)
    parser.add_argument("--apply-digest")
    parser.add_argument("--backup", type=Path)
    print(encoded(recover(**vars(parser.parse_args()))))
