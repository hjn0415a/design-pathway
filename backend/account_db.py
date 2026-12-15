import os
import shutil
import sqlite3
import uuid
from contextlib import contextmanager
from datetime import date, datetime, timedelta, timezone
from pathlib import Path

DB_PATH = os.environ.get("DB_PATH", "/data/app.db")
USERS_ROOT = Path(os.environ.get("USERS_ROOT", "/users"))
KST = timezone(timedelta(hours=9))
WORKSPACE_TTL_DAYS = 14
DEFAULT_WORKSPACE_LIMIT = 10  # used when an admin has not set a per-user limit
MAX_WORKSPACE_LIMIT = 100
UNLIMITED_WORKSPACES = -1  # stored in users.workspace_limit; NULL still means DEFAULT_WORKSPACE_LIMIT

SCHEMA = """
CREATE TABLE IF NOT EXISTS users (
    id            INTEGER PRIMARY KEY AUTOINCREMENT,
    google_sub    TEXT NOT NULL UNIQUE,
    email         TEXT NOT NULL,
    name          TEXT NOT NULL DEFAULT '',
    picture       TEXT NOT NULL DEFAULT '',
    is_admin      INTEGER NOT NULL DEFAULT 0,
    role          TEXT NOT NULL DEFAULT 'user',
    created_at    TEXT NOT NULL,
    last_login_at TEXT NOT NULL,
    workspace_limit INTEGER  -- NULL = DEFAULT_WORKSPACE_LIMIT, -1 = unlimited
);

CREATE TABLE IF NOT EXISTS workspaces (
    id         TEXT PRIMARY KEY,
    user_id    INTEGER NOT NULL REFERENCES users(id),
    name       TEXT NOT NULL,
    memo       TEXT NOT NULL DEFAULT '',
    created_at TEXT NOT NULL,
    updated_at TEXT NOT NULL,
    expires_at TEXT NOT NULL DEFAULT ''
);
CREATE INDEX IF NOT EXISTS idx_workspaces_user ON workspaces(user_id, updated_at);

CREATE TABLE IF NOT EXISTS subscriptions (
    id         INTEGER PRIMARY KEY AUTOINCREMENT,
    user_id    INTEGER NOT NULL REFERENCES users(id),
    start_date TEXT NOT NULL,
    end_date   TEXT NOT NULL,
    memo       TEXT NOT NULL DEFAULT '',
    source     TEXT NOT NULL DEFAULT 'manual',
    created_by INTEGER REFERENCES users(id),
    created_at TEXT NOT NULL
);
CREATE INDEX IF NOT EXISTS idx_subscriptions_user ON subscriptions(user_id, end_date);

CREATE TABLE IF NOT EXISTS datasets (
    id TEXT PRIMARY KEY,
    workspace_id TEXT NOT NULL REFERENCES workspaces(id) ON DELETE CASCADE,
    display_name TEXT NOT NULL,
    analysis_mode TEXT NOT NULL CHECK(analysis_mode IN ('mrna', 'mirna')),
    data_format TEXT NOT NULL,
    original_name TEXT NOT NULL,
    uploaded_by INTEGER REFERENCES users(id) ON DELETE SET NULL,
    created_at TEXT NOT NULL,
    row_count INTEGER NOT NULL,
    column_count INTEGER NOT NULL
);
CREATE INDEX IF NOT EXISTS idx_datasets_workspace ON datasets(workspace_id, created_at);

"""


def now_kst() -> str:
    return datetime.now(KST).isoformat(timespec="seconds")


def today_kst() -> date:
    return datetime.now(KST).date()


def admin_emails() -> set[str]:
    raw = os.environ.get("ADMIN_EMAILS", "")
    return {e.strip().lower() for e in raw.split(",") if e.strip()}


@contextmanager
def connect():
    Path(DB_PATH).parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(DB_PATH, timeout=10)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys = ON")
    try:
        yield conn
        conn.commit()
    except Exception:
        conn.rollback()
        raise
    finally:
        conn.close()


def init_db() -> None:
    with connect() as conn:
        conn.executescript(SCHEMA)
        # Migration for DBs created before expires_at existed.
        columns = {row["name"] for row in conn.execute("PRAGMA table_info(workspaces)")}
        if "expires_at" not in columns:
            conn.execute("ALTER TABLE workspaces ADD COLUMN expires_at TEXT NOT NULL DEFAULT ''")
        conn.execute(
            "UPDATE workspaces SET expires_at = datetime(updated_at, ?) WHERE expires_at = ''",
            (f"+{WORKSPACE_TTL_DAYS} days",),
        )
        conn.execute("CREATE INDEX IF NOT EXISTS idx_workspaces_expires ON workspaces(expires_at)")
        # Migration for DBs created before per-user workspace limits existed.
        user_columns = {row["name"] for row in conn.execute("PRAGMA table_info(users)")}
        if "role" not in user_columns:
            conn.execute("ALTER TABLE users ADD COLUMN role TEXT NOT NULL DEFAULT 'user'")
        if "workspace_limit" not in user_columns:
            conn.execute("ALTER TABLE users ADD COLUMN workspace_limit INTEGER")


def user_key(user_id: int) -> str:
    return f"u{user_id}"


def subscription_status(conn: sqlite3.Connection, user_id: int) -> dict:
    today = today_kst().isoformat()
    active = conn.execute(
        "SELECT MAX(end_date) AS end_date FROM subscriptions "
        "WHERE user_id = ? AND start_date <= ? AND end_date >= ?",
        (user_id, today, today),
    ).fetchone()["end_date"]
    if active:
        return {"state": "active", "active": True, "end_date": active}
    last = conn.execute(
        "SELECT MAX(end_date) AS end_date FROM subscriptions WHERE user_id = ?",
        (user_id,),
    ).fetchone()["end_date"]
    if last:
        return {"state": "expired", "active": False, "end_date": last}
    return {"state": "none", "active": False, "end_date": None}


def workspace_limit(row: sqlite3.Row) -> int | None:
    """The user's workspace cap, or None when an admin has made it unlimited."""
    if row["role"] == "tester":
        return 1
    limit = row["workspace_limit"]
    if limit is None:
        return DEFAULT_WORKSPACE_LIMIT
    return None if limit == UNLIMITED_WORKSPACES else limit


def user_payload(conn: sqlite3.Connection, row: sqlite3.Row) -> dict:
    sub = subscription_status(conn, row["id"])
    is_admin = bool(row["is_admin"])
    return {
        "user_id": row["id"],
        "user_key": user_key(row["id"]),
        "email": row["email"],
        "name": row["name"],
        "picture": row["picture"],
        "is_admin": is_admin,
        "role": "admin" if is_admin else row["role"],
        "subscription": sub,
        "can_analyze": sub["active"] or is_admin or row["role"] == "tester",
        "workspace_limit": workspace_limit(row),
    }


def upsert_user(conn: sqlite3.Connection, google_sub: str, email: str, name: str, picture: str) -> sqlite3.Row:
    now = now_kst()
    is_admin = 1 if email.lower() in admin_emails() else 0
    existing = conn.execute("SELECT id FROM users WHERE google_sub = ?", (google_sub,)).fetchone()
    if existing is None:
        # A plain INSERT here (never INSERT ... ON CONFLICT) so a returning user's
        # repeat login only UPDATEs their row below and never advances the
        # AUTOINCREMENT counter — ids stay dense (1, 2, 3, ...) for real users.
        conn.execute(
            "INSERT INTO users (google_sub, email, name, picture, is_admin, created_at, last_login_at) "
            "VALUES (?, ?, ?, ?, ?, ?, ?)",
            (google_sub, email.lower(), name, picture, is_admin, now, now),
        )
    else:
        conn.execute(
            "UPDATE users SET email = ?, name = ?, picture = ?, is_admin = ?, last_login_at = ? "
            "WHERE google_sub = ?",
            (email.lower(), name, picture, is_admin, now, google_sub),
        )
    return conn.execute("SELECT * FROM users WHERE google_sub = ?", (google_sub,)).fetchone()


def get_user(conn: sqlite3.Connection, user_id: int) -> sqlite3.Row | None:
    return conn.execute("SELECT * FROM users WHERE id = ?", (user_id,)).fetchone()


def new_workspace_id() -> str:
    return str(uuid.uuid1())


def new_expiry() -> str:
    return (datetime.now(KST) + timedelta(days=WORKSPACE_TTL_DAYS)).isoformat(timespec="seconds")


def sweep_expired_workspaces(conn: sqlite3.Connection) -> list[dict]:
    """Delete workspaces whose expires_at has passed: DB row plus this
    container's own disk folder. Returns {"id", "user_id"} for each one swept
    (across all users, since this runs on any list/open request) so callers
    can, e.g., report the current user's own deleted ids back to the frontend,
    which has a separate /users volume this function cannot reach and must
    clean up on its own using that list. Called at the start of the endpoints
    that list or open workspaces, so expiry is enforced without a separate
    scheduler process."""
    now = now_kst()
    rows = conn.execute(
        "SELECT id, user_id FROM workspaces WHERE expires_at != '' AND expires_at < ?",
        (now,),
    ).fetchall()
    for row in rows:
        conn.execute("DELETE FROM workspaces WHERE id = ?", (row["id"],))
        folder = USERS_ROOT / row["id"]
        if folder.is_dir():
            shutil.rmtree(folder, ignore_errors=True)
    return [{"id": row["id"], "user_id": row["user_id"]} for row in rows]


def extend_workspace(conn: sqlite3.Connection, workspace_id: str, user_id: int) -> sqlite3.Row | None:
    """Push a workspace's expiry back out to a fresh 14-day window from now.
    Returns the updated row, or None if it doesn't exist or isn't owned by user_id."""
    row = conn.execute(
        "SELECT * FROM workspaces WHERE id = ? AND user_id = ?", (workspace_id, user_id)
    ).fetchone()
    if row is None:
        return None
    expires_at = new_expiry()
    conn.execute("UPDATE workspaces SET expires_at = ? WHERE id = ?", (expires_at, workspace_id))
    return conn.execute("SELECT * FROM workspaces WHERE id = ?", (workspace_id,)).fetchone()


def count_workspaces(conn: sqlite3.Connection, user_id: int) -> int:
    return conn.execute("SELECT COUNT(*) AS n FROM workspaces WHERE user_id = ?", (user_id,)).fetchone()["n"]


def delete_workspace(conn: sqlite3.Connection, workspace_id: str, user_id: int) -> bool:
    """Delete one workspace row plus this container's own disk folder. Returns
    False if it doesn't exist or isn't owned by user_id. The frontend's /users
    volume is separate, so the frontend deletes its own copy of the folder."""
    row = conn.execute(
        "SELECT id FROM workspaces WHERE id = ? AND user_id = ?", (workspace_id, user_id)
    ).fetchone()
    if row is None:
        return False
    conn.execute("DELETE FROM workspaces WHERE id = ?", (workspace_id,))
    folder = USERS_ROOT / workspace_id
    if folder.is_dir():
        shutil.rmtree(folder, ignore_errors=True)
    return True


def delete_user(conn: sqlite3.Connection, user_id: int) -> None:
    """Remove a user, their subscriptions/workspaces rows, and their result
    folder on this container's own /users volume. The frontend's own /users
    volume is a separate filesystem the backend cannot reach, so its copy of
    the folder is left behind as a harmless orphan (no DB row points to it)."""
    workspace_ids = [
        r["id"] for r in conn.execute("SELECT id FROM workspaces WHERE user_id = ?", (user_id,)).fetchall()
    ]
    conn.execute("DELETE FROM subscriptions WHERE user_id = ?", (user_id,))
    conn.execute("DELETE FROM workspaces WHERE user_id = ?", (user_id,))
    conn.execute("DELETE FROM users WHERE id = ?", (user_id,))
    for workspace_id in workspace_ids:
        folder = USERS_ROOT / workspace_id
        if folder.is_dir():
            shutil.rmtree(folder, ignore_errors=True)
