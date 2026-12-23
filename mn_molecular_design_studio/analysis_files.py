"""Immutable analysis bundles. The database authorizes reads, never a Results path.

Keys include the owning node and the exact registration. A receipt is installed
last, after the complete bundle has been verified. No ZIP member is extracted.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import re
import tempfile
import zipfile
import zlib

from .cluster import config
from .md_artifacts import safe_relative_parts

MAX_MEMBER = 128 * 1024**2
SHA = re.compile("[0-9a-f]{64}")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def key(*parts):
    return sha(json.dumps(parts, sort_keys=True, separators=(",", ":")).encode())


def location(root, node, identifier):
    if not node or not SHA.fullmatch(identifier):
        raise ValueError("Invalid bundle identity")
    return Path(root) / "analysis_files" / key(node) / (identifier + ".zip")


def checksum(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def representation(conn, group, molecule, identifier):
    """Resolve only a representation of this observation in its authorized group."""
    row = conn.execute("""
        SELECT path,json_extract(context, '$.portable_sha256') FROM molecule_structures
        WHERE group_id=? AND molecule_id=? AND id=?
        AND json_extract(context, '$.portable')=1
        AND (json_extract(context, '$.content_sha256') IS NULL OR
             json_extract(context, '$.portable_sha256')=json_extract(context, '$.content_sha256'))
    """, (group, molecule, identifier)).fetchone()
    return row[0] if row and Path(row[0]).stem == row[1] else None


def verified_coordinate(root, path, digest):
    """A report cannot request another file by path or by hash alone."""
    if not path or not SHA.fullmatch(digest):
        return None
    path = Path(path)
    if path.suffix.lower() not in {".pdb", ".cif", ".mmcif", ".sdf"}:
        return None
    expected = Path(root).resolve() / "molecular_files" / digest[:2] / (digest + path.suffix)
    if (path.absolute() != expected or path.resolve() != expected or not path.is_file()
            or path.stat().st_size > MAX_MEMBER):
        return None
    data = path.read_bytes()
    return data if sha(data) == digest else None


class Report(dict):
    """A local authorized binding is never taken from (or exported in) report JSON."""

    def __init__(self, data, root, path):
        super().__init__(data)
        self.root, self.path = root, path

    def coordinates(self, archive, name, digest):
        if self.get("coordinate_storage") == "representation":
            return verified_coordinate(self.root, self.path, digest)
        return read(archive, name)


def receipt(path):
    marker = path.with_suffix(".json")
    if marker.is_file() and path.is_file():
        value = json.loads(marker.read_text())
        if value["id"] == path.stem and path.stat().st_size == value["size"]:
            if path.stat().st_mtime_ns > marker.stat().st_mtime_ns and checksum(path) != value["sha256"]:
                return None
            return value


def install(path, temporary, facts):
    path.parent.mkdir(parents=True, mode=0o700, exist_ok=True)
    temporary.chmod(0o600)
    os.replace(temporary, path)
    config.atomic_json(path.with_suffix(".json"), facts)


def member(bundle, name):
    try:
        info = bundle.getinfo(name)
        if info.file_size > MAX_MEMBER:
            raise ValueError("Analysis file exceeds the supported size")
        data = bundle.read(info)
        if sha(data).encode() != info.comment:
            raise ValueError("Analysis file digest mismatch")
        return data
    except (zipfile.BadZipFile, KeyError, zlib.error, RuntimeError) as exc:
        raise ValueError("Invalid or missing analysis file") from exc


def verify(path):
    facts = receipt(path)
    if not facts or checksum(path) != facts["sha256"]:
        raise ValueError("Incomplete or corrupt analysis bundle")
    with zipfile.ZipFile(path) as bundle:
        names = set(bundle.namelist())
        if len(names) != facts["count"] or len(bundle.infolist()) != len(names):
            raise ValueError("Invalid bundle inventory")
        for name in names:
            member(bundle, name)
    return facts


def write(path, files, *, access=None):
    """Stream verified original bytes. Only the producer can create a bundle."""
    if receipt(path):
        return
    path.parent.mkdir(parents=True, mode=0o700, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        temporary = Path(tmp) / path.name
        with zipfile.ZipFile(temporary, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=1) as bundle:
            for name, file, expected in files:
                if name in bundle.NameToInfo:
                    if expected and bundle.getinfo(name).comment.decode() != expected:
                        raise ValueError("Conflicting analysis file identity")
                    continue
                size = len(file) if isinstance(file, bytes) else file.stat().st_size
                if size > MAX_MEMBER:
                    raise ValueError("Analysis file exceeds the supported size")
                data = file if isinstance(file, bytes) else file.read_bytes()
                actual = sha(data)
                if expected and actual != expected:
                    raise ValueError("Original file disagrees with the saved checksum")
                bundle.writestr(name, data)
                bundle.getinfo(name).comment = actual.encode()
            count = len(bundle.infolist())
        if not count:
            return
        facts = dict(id=path.stem, size=temporary.stat().st_size, sha256=checksum(temporary), count=count)
        if access:
            facts["access"] = access
        install(path, temporary, facts)


def read_many(path, names):
    """Open the bundle directory once for a selection of authorized members."""
    if not receipt(path):
        return {}
    try:
        with zipfile.ZipFile(path) as bundle:
            return {name: member(bundle, name) for name in set(names) if name in bundle.NameToInfo}
    except zipfile.BadZipFile as exc:
        raise ValueError("Invalid analysis bundle") from exc


def read(path, name):
    return read_many(path, [name]).get(name)


def md_key(group, run, manifest):
    return key("md", group, run, manifest or "legacy")


def md_preparation_pdb(path, selected, digest):
    """Find a renamed original within this preparation, never in another run or topology."""
    if not receipt(path) or not re.fullmatch(r"[A-Za-z0-9_-]+", selected) or not SHA.fullmatch(digest):
        return None
    prefix = f"artifacts/legacy/{selected}/"
    expected = digest.encode()
    with zipfile.ZipFile(path) as bundle:
        for info in bundle.infolist():
            if (info.filename.startswith(prefix) and info.filename.lower().endswith(".pdb")
                    and info.comment == expected):
                safe_relative_parts(info.filename)
                # The inventory is only a hint. member() verifies the actual bytes.
                return member(bundle, info.filename)
    return None


def md_files(run, required):
    # Positive list of scientific outputs only. Never copy a trajectory, a
    # restart, a job environment, a log or an arbitrary path from metadata.
    types = {".csv", ".tsv", ".pdb", ".cif", ".mmcif", ".gro", ".sdf", ".mol2",
             ".dat", ".xvg", ".png", ".svg", ".pdf", ".npz"}
    skip = {"input.json", "command.json", "metadata.json", "artifacts.json", "molecular_design_studio.json",
            "source_input.json", "legacy_copy_manifest.json", "mn_ligand_migration.json"}
    base = run / "artifacts"
    todo = set(required) | {"artifacts/md/study.json"}
    for file in base.rglob("*"):
        if (file.suffix.lower() in types or (file.suffix.lower() == ".json" and file.name not in skip)) and file.is_file():
            todo.add(file.relative_to(run).as_posix())
    for name in sorted(todo):
        file = run.joinpath(*safe_relative_parts(name))
        if (file.resolve() != file or not file.is_relative_to(base)
                or file.suffix.lower() not in types | {".json"} or file.name in skip):
            raise ValueError("Unsafe MD analysis file")
        yield name, file, required.get(name)


def save_md(root, node, run, revision, contexts, *, access):
    required = {}
    for context in contexts:
        name = context["source_summary_relative_path"]
        expected = context["source_summary_sha256"]
        if not expected or required.setdefault(name, expected) != expected:
            raise ValueError("Ambiguous MD report identity")
        if context.get("contact_map_artifact_sha256"):
            required[context["contact_map_artifact_relative_path"]] = context["contact_map_artifact_sha256"]
        for field in ("ligand_interactions_json", "ligand_atom_pairs_csv"):
            item = context.get(field)
            if item:
                required[item["relative_path"]] = item["sha256"]
    if not required:
        return
    manifest = contexts[0].get("study_manifest_sha256")
    if manifest:
        required["artifacts/md/study.json"] = manifest
    path = location(root, node, md_key(run.parent.name, run.name, revision))
    write(path, md_files(run, required), access=access)
    if receipt(path).get("access") != access:
        raise PermissionError("MD report ownership changed")
    with zipfile.ZipFile(path) as bundle:
        for name, expected in required.items():
            if name not in bundle.NameToInfo or bundle.getinfo(name).comment.decode() != expected:
                raise ValueError("Stored MD report version disagrees with this observation")
    return path


def screen_key(item, facts):
    return key("poses", item.run, item.owner, item.project, item.signature, facts["pages"])


def pose_info(locator):
    node = locator.get("workstation_id")
    reference = locator.get("job_reference", "")
    artifact = locator.get("artifact", "")
    prefix = f"cluster://{node}/{reference}/"
    if not node or not isinstance(artifact, str) or not artifact.startswith(prefix) or reference.count("/") != 1:
        raise ValueError("Incomplete pose identity")
    group, run = reference.split("/")
    relative = artifact[len(prefix):]
    if (not relative.startswith("artifacts/") or Path(relative).as_posix() != relative
            or ".." in Path(relative).parts or Path(relative).suffix.lower() not in {".pdb", ".pdbqt", ".cif", ".mmcif"}
            or any(part in {"", ".", ".."} for part in (group, run))
            or not SHA.fullmatch(str(locator.get("sha256") or ""))):
        raise ValueError("Invalid pose path or digest")
    return node, group, run, relative


def local_pose_files(item, node):
    from . import screening_index as screening

    jobs = set()
    with screening._open(item) as db:
        screening._check(db, item)
        for row in db.execute("SELECT pose FROM candidates WHERE pose!='{}'"):
            locator = json.loads(row[0])
            owner, group, run, relative = pose_info(locator)
            if owner != node:
                continue
            if (group, run) not in jobs:
                job = next(screening._catalog({"role": "admin"}, {}, (group, run)), None)
                if not job or (job["owner_id"], job["project_id"] or "") != (item.owner, item.project):
                    raise PermissionError("Unverified pose source or mismatched project")
                jobs.add((group, run))
            file = screening.runs_root() / group / run / relative
            if file.resolve() != file or file.stat().st_size > 32 * 1024**2:
                raise ValueError("Unsafe screening artifact")
            yield locator["sha256"], file, locator["sha256"]


def save_poses(root, node, item, facts):
    path = location(root, node, screen_key(item, facts))
    write(path, local_pose_files(item, node))
    return path
