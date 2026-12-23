"""Rename a Studio login while retaining its account identity."""
import sqlite3

from mn_molecular_design_studio import auth


def rename_user(user_id: str, username: str, *, expected_username: str, actor: dict) -> str:
    auth.workshop.local_only()
    auth._require_admin_actor(actor)
    if auth.is_development_mode():
        raise PermissionError("Use a production administrator account to rename users.")
    normalized = auth._normalize_username(username)
    try:
        # Studio's normal identity transaction also records changes for peer sync.
        with auth._connection() as db:
            db.execute("BEGIN IMMEDIATE")
            row = db.execute("SELECT username FROM users WHERE id=?", (user_id,)).fetchone()
            if row is None:
                raise ValueError("User account not found.")
            if row["username"] != expected_username:
                raise ValueError("The username changed. Refresh the account and try again.")
            if normalized != row["username"]:
                db.execute(
                    "UPDATE users SET username=?, updated_at=? WHERE id=?",
                    (normalized, auth._stamp(), user_id),
                )
    except sqlite3.IntegrityError as exc:
        raise ValueError("That username already exists.") from exc
    return normalized
