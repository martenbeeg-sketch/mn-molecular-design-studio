"""Private, immutable pipeline inputs. They are never published as Results jobs."""
from contextlib import contextmanager
import json
import re
import shutil
import uuid

GROUP = "_selection_inputs"


def is_reference(reference):
    return bool(re.fullmatch(GROUP + r"/[0-9a-f]{32}", str(reference)))


@contextmanager
def stage(user, project_id, name):
    from .engine.workflow_engine.core.jobs import runs_root, write_json

    root = runs_root().resolve()
    parent = root / GROUP
    parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    if parent.resolve() != parent:
        raise ValueError("The selection storage directory is unavailable.")
    folder = parent / uuid.uuid4().hex
    folder.mkdir(mode=0o700)
    try:
        yield folder
        # The source readers use the same candidate contract as prior frozen
        # selections. Only publish the ready marker after every file exists.
        write_json(folder / "molecular_design_studio.json", {"owner_id": user["id"], "project_id": project_id})
        write_json(folder / "metadata.json", {
            "task_group": GROUP, "run_id": folder.name, "tool": "database_selection",
            "job_type": "selection_input", "job_name": name, "hidden": True, "status": "completed",
        })
    except BaseException:
        shutil.rmtree(folder, ignore_errors=True)
        raise


def access_record(root, identifier):
    """Read the input's identity without registering it in the shared catalog."""
    reference = f"{GROUP}/{identifier}"
    if not is_reference(reference):
        return None
    folder = root.resolve() / reference
    try:
        if folder.resolve() != folder:
            return None
        def read(name):
            path = folder / name
            if path.is_symlink() or not path.is_file():
                return {}
            data = json.loads(path.read_text())
            return data if isinstance(data, dict) else {}

        metadata = read("metadata.json")
        identity = read("molecular_design_studio.json")
        if (metadata.get("run_id") != identifier or metadata.get("job_type") != "selection_input"
                or not identity.get("owner_id") or not identity.get("project_id")):
            return None
        snapshot = read("selection_snapshot.json")
        if any(identity[key] != snapshot.get(key) for key in ("owner_id", "project_id")):
            return None
    except (OSError, ValueError, RuntimeError):
        return None
    return {"owner_id": identity["owner_id"], "project_id": identity["project_id"],
            "task_group": GROUP, "run_id": identifier, "run_relative_path": reference,
            "private_input": True, "hidden": True, "status": "completed"}
