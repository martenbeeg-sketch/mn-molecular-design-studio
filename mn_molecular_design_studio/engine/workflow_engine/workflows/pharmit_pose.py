"""Compare Pharmit features in a verified receptor coordinate frame."""

import hashlib
import json
import math
from pathlib import Path
import re
import subprocess


def points(payload):
    features = payload.get("points", []) if isinstance(payload, dict) else []
    if not isinstance(features, list) or not 1 <= len(features) <= 256:
        raise ValueError("A Pharmit query needs between 1 and 256 feature points.")
    enabled = []
    for point in features:
        if not isinstance(point, dict):
            raise ValueError("Each Pharmit feature must be an object.")
        if point.get("enabled", True) is False:
            continue
        try:
            position = tuple(float(point[axis]) for axis in "xyz")
            radius = float(point.get("radius", 1.0))
            kind = point["name"]
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError("A Pharmit feature needs a type and finite coordinates.") from exc
        if not all(math.isfinite(value) for value in position) or not 0 < radius <= 10 or not isinstance(kind, str) or not kind:
            raise ValueError("A Pharmit feature needs a type, finite coordinates and a radius from 0 to 10 Å.")
        enabled.append((kind, position, radius))
    if not enabled:
        raise ValueError("Enable at least one Pharmit feature.")
    return enabled


def load_reference(path):
    if path.stat().st_size > 2_000_000:
        raise ValueError("The Pharmit query exceeds 2 MB.")
    return parse_reference(path.read_bytes())


def parse_reference(content):
    if len(content) > 2_000_000:
        raise ValueError("The Pharmit query exceeds 2 MB.")
    query = json.loads(content)
    points(query)
    frame = query.get("frame") or {}
    digest = frame.get("receptor_sha256") if isinstance(frame, dict) else None
    if not isinstance(digest, str) or not re.fullmatch(r"[a-f0-9]{64}", digest):
        raise ValueError("Use a Pharmit query with the SHA-256 of its receptor coordinate frame.")
    return query


def stage_reference(owner_id, content):
    from mn_molecular_design_studio.auth import user_input_root

    parse_reference(content)
    digest = hashlib.sha256(content).hexdigest()
    path = user_input_root(owner_id) / "ligand_tools" / "pharmacophores" / f"pharmit-{digest}.json"
    path.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    if not path.exists():
        path.write_bytes(content)
        path.chmod(0o600)
    return path


def matched_points(query, observed):
    """Find a one-to-one feature matching that leaves the pose fixed."""
    neighbors = [
        [index for index, (candidate_type, candidate_center, _) in enumerate(observed)
         if candidate_type == query_type and math.dist(query_center, candidate_center) <= radius]
        for query_type, query_center, radius in query
    ]
    assignments = {}

    def assign(index, visited):
        for neighbor in neighbors[index]:
            if neighbor in visited:
                continue
            visited.add(neighbor)
            if neighbor not in assignments or assign(assignments[neighbor], visited):
                assignments[neighbor] = index
                return True
        return False

    for index in range(len(query)):
        assign(index, set())
    return sorted(assignments.values())


def evaluate_pose(item, settings, output):
    query = load_reference(Path(settings["pharmacophore_query"]))
    with Path(item["receptor_file"]).open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if query["frame"]["receptor_sha256"] not in {digest, item.get("verified_pose_frame_receptor_sha256")}:
        raise ValueError("The pose receptor is in a different coordinate frame. Align the query to the saved docking receptor first.")
    destination = output / "pose_features.json"
    result = subprocess.run(["pharmit", "pharma", "-in", item["ligand_file"], "-out", str(destination)],
                            capture_output=True, text=True, timeout=60, check=False)
    if result.returncode or not destination.is_file():
        raise ValueError("Pharmit feature extraction failed. " + result.stderr[-400:])
    required = points(query)
    ligand_payload = json.loads(destination.read_bytes())
    observed = points(ligand_payload) if ligand_payload.get("points") else []
    matched = matched_points(required, observed)
    return {"pharmit_features_matched": len(matched), "pharmit_features_required": len(required),
            "pharmit_fraction_matched": len(matched) / len(required),
            "pharmit_all_features_matched": len(matched) == len(required)}
