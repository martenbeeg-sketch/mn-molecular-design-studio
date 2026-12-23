"""Client for Workshop's private identity socket and Studio's project-only directory."""
from contextlib import closing
import json
import os
from pathlib import Path
import re
import socket
import sqlite3
import tempfile

SOCKET = "LAB_WORKSHOP_IDENTITY_SOCKET"
DATABASE = "workshop_projects.sqlite3"
FIELDS = ("id", "username", "display_name", "role", "must_change_password", "disabled", "created_at", "updated_at")


class Unavailable(OSError):
    def __init__(self):
        super().__init__("Workshop sign-in is unavailable. Try again shortly.")


def enabled():
    return SOCKET in os.environ


def local_only():
    if enabled():
        raise PermissionError("Manage lab accounts and passwords in Workshop.")


def request(operation, **fields):
    try:
        path = Path(os.environ[SOCKET])
        info = path.parent.stat()
        if (not path.is_absolute() or path.parent.is_symlink() or info.st_uid != os.getuid() or info.st_mode & 0o077
                or path.is_symlink() or not path.is_socket() or path.stat().st_uid != os.getuid()):
            raise Unavailable()
        message = json.dumps(dict(operation=operation, **fields)).encode() + b"\n"
        with socket.socket(socket.AF_UNIX) as client:
            client.settimeout(8)
            client.connect(str(path))
            client.sendall(message)
            with client.makefile("rb") as stream:
                raw = stream.readline(4194304)
        if not raw.endswith(b"\n"):
            raise Unavailable()
        body = json.loads(raw)
        if not isinstance(body, dict):
            raise Unavailable()
        if body.get("ok") is True:
            return body["result"]
    except (OSError, KeyError, ValueError) as exc:
        raise Unavailable() from exc
    if body.get("error") == "denied":
        raise PermissionError("This Workshop account or session does not have Studio access.")
    if body.get("error") == "invalid":
        raise ValueError("Check your account details and choose a different password of at least 12 characters.")
    raise Unavailable()


def directory():
    rows = request("directory")
    if not isinstance(rows, list) or not rows or any(
        not isinstance(row, dict) or set(row) != set(FIELDS) | {"studio_launch"}
        or type(row["studio_launch"]) is not bool or row["role"] not in ("admin", "user")
        or not re.fullmatch("[0-9a-f]{32}", row["id"]) for row in rows
    ):
        raise Unavailable()
    return rows


def connection(path):
    try:
        db = sqlite3.connect(path.as_uri() + "?mode=rw", uri=True, timeout=15)
    except sqlite3.Error as exc:
        raise Unavailable() from exc
    db.row_factory = sqlite3.Row
    db.execute("PRAGMA foreign_keys=ON")
    if db.execute("PRAGMA user_version").fetchone()[0] != 1:
        db.close()
        raise Unavailable()
    return db


def _sync(db, people):
    rows = {p["id"]: tuple(p[k] for k in FIELDS) for p in people}
    saved = {r[0]: tuple(r) for r in db.execute("SELECT " + ",".join(FIELDS) + " FROM users")}
    if saved.keys() - rows.keys():
        raise Unavailable()  # A partial directory must never delete users or grants.
    db.executemany("""INSERT INTO users VALUES (?,?,?,?,?,?,?,?)
        ON CONFLICT(id) DO UPDATE SET username=excluded.username,display_name=excluded.display_name,
        role=excluded.role,must_change_password=excluded.must_change_password,
        disabled=excluded.disabled,updated_at=excluded.updated_at""",
                   (value for uid, value in rows.items() if saved.get(uid) != value))


def refresh(path):
    people = directory()
    with closing(connection(path)) as db, db:
        db.execute("BEGIN IMMEDIATE")
        _sync(db, people)
    return people


def prepare(source, *, check_only=False):
    """Verify a peer against Workshop. Rehearsals use only an in-memory destination."""
    source = Path(source).absolute()
    target = source.with_name(DATABASE)
    if target.exists() or target.is_symlink():
        raise FileExistsError("Workshop project permissions are already installed.")
    people = directory()
    with closing(sqlite3.connect(source.as_uri() + "?mode=ro", uri=True)) as old:
        old.execute("PRAGMA query_only=ON")
        old.execute("BEGIN")
        if old.execute("PRAGMA quick_check").fetchone() != ("ok",) or old.execute("PRAGMA foreign_key_check").fetchone():
            raise ValueError("Check the source user and project database before switching.")
        before = set(old.execute("SELECT id,username,role,disabled,must_change_password FROM users"))
        after = {(p["id"], p["username"], p["role"], p["disabled"], p["must_change_password"]) for p in people}
        if before != after or len(after) != len(people):
            raise ValueError("The accounts on this workstation differ from Workshop. Reconcile them before switching.")
        if any(not p["disabled"] and not p["studio_launch"] for p in people):
            raise ValueError("An active account lacks Workshop Launch access to Studio. Review grants first.")
        grants = old.execute("SELECT project_id,user_id,granted_by,granted_at FROM project_memberships").fetchall()
    temp = ":memory:"
    if not check_only:
        fd, temp = tempfile.mkstemp(dir=source.parent, prefix=".workshop-projects-")
        os.close(fd)
    try:
        with closing(sqlite3.connect(temp)) as db, db:
            db.executescript("""
                PRAGMA foreign_keys=ON;
                CREATE TABLE users (id TEXT PRIMARY KEY, username TEXT, display_name TEXT, role TEXT,
                    must_change_password INTEGER, disabled INTEGER, created_at TEXT, updated_at TEXT);
                CREATE TABLE project_memberships (project_id TEXT NOT NULL,
                    user_id TEXT NOT NULL REFERENCES users(id), granted_by TEXT NOT NULL,
                    granted_at TEXT NOT NULL, PRIMARY KEY(project_id,user_id));
                CREATE INDEX project_memberships_by_user ON project_memberships(user_id);
                PRAGMA user_version=1;
            """)
            _sync(db, people)
            db.executemany("INSERT INTO project_memberships VALUES (?,?,?,?)", grants)
            if set(db.execute("SELECT * FROM project_memberships")) != set(grants):
                raise ValueError("Project grants did not match.")
        if not check_only:
            os.link(temp, target)
    finally:
        if not check_only:
            Path(temp).unlink(missing_ok=True)
    return len(people), len(grants)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--prepare-from", type=Path, help="Install project permissions once")
    mode.add_argument("--check-from", type=Path, help="Verify account and project migration in memory")
    mode.add_argument("--probe", action="store_true", help="Check Workshop connectivity without writing to Studio")
    args = parser.parse_args()
    if args.probe:
        users = directory()
        enabled = sum(not p["disabled"] and p["studio_launch"] for p in users)
        print(f"Workshop reachable. {enabled} of {len(users)} accounts can launch Studio.")
    else:
        users, grants = prepare(args.check_from or args.prepare_from, check_only=bool(args.check_from))
        action = "Verified" if args.check_from else "Prepared"
        print(f"{action} {users} accounts and {grants} project memberships.")
