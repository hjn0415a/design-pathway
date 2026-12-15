import hmac
import os
from datetime import date

from fastapi import APIRouter, Depends, Header, HTTPException
from pydantic import BaseModel, Field

import account_db as db


def require_internal_key(x_internal_key: str | None = Header(default=None)) -> None:
    expected = os.environ.get("INTERNAL_API_KEY", "")
    if not expected or not hmac.compare_digest(x_internal_key or "", expected):
        raise HTTPException(status_code=401, detail="Unauthorized")


router = APIRouter(
    prefix="/account",
    tags=["Account"],
    dependencies=[Depends(require_internal_key)],
)

db.init_db()


class LoginRequest(BaseModel):
    google_sub: str = Field(min_length=1, max_length=255)
    email: str = Field(min_length=3, max_length=320)
    name: str = Field(default="", max_length=200)
    picture: str = Field(default="", max_length=1000)


class WorkspaceCreate(BaseModel):
    name: str = Field(min_length=1, max_length=100)
    memo: str = Field(default="", max_length=500)


class SubscriptionCreate(BaseModel):
    acting_user_id: int
    target_user_id: int
    start_date: date
    end_date: date
    memo: str = Field(default="", max_length=500)


class SubscriptionRevoke(BaseModel):
    acting_user_id: int
    target_user_id: int


class UserDelete(BaseModel):
    acting_user_id: int
    target_user_id: int


class WorkspaceLimitSet(BaseModel):
    acting_user_id: int
    target_user_id: int
    limit: int = Field(ge=0, le=db.MAX_WORKSPACE_LIMIT)
    unlimited: bool = False  # when true, `limit` is ignored


class WorkspaceExtend(BaseModel):
    acting_user_id: int


class WorkspaceDelete(BaseModel):
    acting_user_id: int


def _workspace_dict(row) -> dict:
    return {
        "id": row["id"],
        "name": row["name"],
        "memo": row["memo"],
        "created_at": row["created_at"],
        "updated_at": row["updated_at"],
        "expires_at": row["expires_at"],
    }


def _require_user(conn, user_id: int):
    row = db.get_user(conn, user_id)
    if row is None:
        raise HTTPException(status_code=404, detail="User not found")
    return row


def _require_admin(conn, acting_user_id: int):
    row = _require_user(conn, acting_user_id)
    if not row["is_admin"]:
        raise HTTPException(status_code=403, detail="Admin only")
    return row


@router.post("/login")
def login(req: LoginRequest):
    with db.connect() as conn:
        row = db.upsert_user(conn, req.google_sub, req.email.strip(), req.name.strip(), req.picture.strip())
        return db.user_payload(conn, row)


@router.get("/users/{user_id}/status")
def status(user_id: int):
    with db.connect() as conn:
        return db.user_payload(conn, _require_user(conn, user_id))


@router.get("/users/{user_id}/workspaces")
def list_workspaces(user_id: int):
    with db.connect() as conn:
        user = _require_user(conn, user_id)
        swept = db.sweep_expired_workspaces(conn)
        rows = conn.execute(
            "SELECT * FROM workspaces WHERE user_id = ? ORDER BY updated_at DESC",
            (user_id,),
        ).fetchall()
        expired_ids = [s["id"] for s in swept if s["user_id"] == user_id]
        return {
            "workspaces": [_workspace_dict(r) for r in rows],
            "expired_ids": expired_ids,
            "workspace_limit": db.workspace_limit(user),
        }


@router.post("/users/{user_id}/workspaces")
def create_workspace(user_id: int, req: WorkspaceCreate):
    with db.connect() as conn:
        conn.execute("BEGIN IMMEDIATE")
        user = _require_user(conn, user_id)
        if user["role"] == "tester":
            raise HTTPException(403, "Tester workspaces must be assigned by an admin")
        if not db.user_payload(conn, user)["can_analyze"]:
            raise HTTPException(status_code=403, detail="Subscription required")
        db.sweep_expired_workspaces(conn)
        limit = db.workspace_limit(user)
        if limit is not None and db.count_workspaces(conn, user_id) >= limit:
            raise HTTPException(status_code=409, detail=f"Workspace limit reached ({limit})")
        wid = db.new_workspace_id()
        now = db.now_kst()
        conn.execute(
            "INSERT INTO workspaces (id, user_id, name, memo, created_at, updated_at, expires_at) "
            "VALUES (?, ?, ?, ?, ?, ?, ?)",
            (wid, user_id, req.name.strip(), req.memo.strip(), now, now, db.new_expiry()),
        )
        row = conn.execute("SELECT * FROM workspaces WHERE id = ?", (wid,)).fetchone()
        return _workspace_dict(row)


@router.post("/users/{user_id}/workspaces/{workspace_id}/open")
def open_workspace(user_id: int, workspace_id: str):
    with db.connect() as conn:
        user = _require_user(conn, user_id)
        if not db.user_payload(conn, user)["can_analyze"]:
            raise HTTPException(status_code=403, detail="Subscription required")
        db.sweep_expired_workspaces(conn)
        row = conn.execute(
            "SELECT * FROM workspaces WHERE id = ? AND user_id = ?", (workspace_id, user_id)
        ).fetchone()
        if row is None:
            raise HTTPException(status_code=404, detail="Workspace not found")
        conn.execute("UPDATE workspaces SET updated_at = ? WHERE id = ?", (db.now_kst(), workspace_id))
        row = conn.execute("SELECT * FROM workspaces WHERE id = ?", (workspace_id,)).fetchone()
        return _workspace_dict(row)


@router.post("/users/{user_id}/workspaces/{workspace_id}/extend")
def extend_workspace(user_id: int, workspace_id: str, req: WorkspaceExtend):
    if req.acting_user_id != user_id:
        raise HTTPException(status_code=403, detail="Cannot extend another user's workspace")
    with db.connect() as conn:
        user = _require_user(conn, user_id)
        db.sweep_expired_workspaces(conn)
        # Extending doesn't add a workspace, so it's allowed once the count is back
        # to the limit; only a user still *over* a lowered limit is refused, which
        # lets the excess expire on its own instead of living on via extensions.
        limit = db.workspace_limit(user)
        count = db.count_workspaces(conn, user_id)
        if limit is not None and count > limit:
            raise HTTPException(
                status_code=409,
                detail=f"Workspace limit exceeded ({count}/{limit}); delete {count - limit} to extend",
            )
        row = db.extend_workspace(conn, workspace_id, user_id)
        if row is None:
            raise HTTPException(status_code=404, detail="Workspace not found")
        return _workspace_dict(row)


@router.post("/users/{user_id}/workspaces/{workspace_id}/delete")
def delete_workspace(user_id: int, workspace_id: str, req: WorkspaceDelete):
    if req.acting_user_id != user_id:
        raise HTTPException(status_code=403, detail="Cannot delete another user's workspace")
    with db.connect() as conn:
        _require_user(conn, user_id)
        if not db.delete_workspace(conn, workspace_id, user_id):
            raise HTTPException(status_code=404, detail="Workspace not found")
        return {"deleted_workspace_id": workspace_id}


@router.get("/admin/users")
def admin_users(acting_user_id: int):
    with db.connect() as conn:
        _require_admin(conn, acting_user_id)
        rows = conn.execute("SELECT * FROM users ORDER BY created_at DESC").fetchall()
        users = []
        for r in rows:
            payload = db.user_payload(conn, r)
            period = conn.execute(
                "SELECT start_date, end_date FROM subscriptions WHERE user_id = ? "
                "ORDER BY end_date DESC, id DESC LIMIT 1",
                (r["id"],),
            ).fetchone()
            users.append(
                {
                    "user_id": r["id"],
                    "email": r["email"],
                    "name": r["name"],
                    "is_admin": bool(r["is_admin"]),
                    "role": payload["role"],
                    "created_at": r["created_at"],
                    "last_login_at": r["last_login_at"],
                    "subscription": payload["subscription"],
                    "start_date": period["start_date"] if period else None,
                    "end_date": period["end_date"] if period else None,
                    "workspace_limit": payload["workspace_limit"],
                    "workspace_count": db.count_workspaces(conn, r["id"]),
                }
            )
        return {"users": users}


@router.post("/admin/users/workspace-limit")
def admin_set_workspace_limit(req: WorkspaceLimitSet):
    with db.connect() as conn:
        _require_admin(conn, req.acting_user_id)
        target = _require_user(conn, req.target_user_id)
        if target["role"] == "tester":
            raise HTTPException(422, "Tester workspace limit is fixed at one; change role first")
        value = db.UNLIMITED_WORKSPACES if req.unlimited else req.limit
        conn.execute("UPDATE users SET workspace_limit = ? WHERE id = ?", (value, target["id"]))
        return db.user_payload(conn, db.get_user(conn, target["id"]))


@router.post("/admin/subscriptions")
def admin_add_subscription(req: SubscriptionCreate):
    if req.end_date < req.start_date:
        raise HTTPException(status_code=422, detail="end_date must not be before start_date")
    with db.connect() as conn:
        admin = _require_admin(conn, req.acting_user_id)
        target = _require_user(conn, req.target_user_id)
        conn.execute(
            "INSERT INTO subscriptions (user_id, start_date, end_date, memo, source, created_by, created_at) "
            "VALUES (?, ?, ?, ?, 'manual', ?, ?)",
            (target["id"], req.start_date.isoformat(), req.end_date.isoformat(), req.memo.strip(), admin["id"], db.now_kst()),
        )
        return db.user_payload(conn, target)


@router.post("/admin/subscriptions/revoke")
def admin_revoke_subscription(req: SubscriptionRevoke):
    with db.connect() as conn:
        _require_admin(conn, req.acting_user_id)
        target = _require_user(conn, req.target_user_id)
        today = db.today_kst()
        yesterday = date.fromordinal(today.toordinal() - 1).isoformat()
        conn.execute(
            "UPDATE subscriptions SET end_date = ? WHERE user_id = ? AND end_date >= ?",
            (yesterday, target["id"], today.isoformat()),
        )
        conn.execute(
            "UPDATE subscriptions SET start_date = ? WHERE user_id = ? AND end_date = ? AND start_date > ?",
            (yesterday, target["id"], yesterday, yesterday),
        )
        return db.user_payload(conn, target)


@router.post("/admin/users/delete")
def admin_delete_user(req: UserDelete):
    if req.acting_user_id == req.target_user_id:
        raise HTTPException(status_code=422, detail="Admins cannot delete their own account")
    with db.connect() as conn:
        _require_admin(conn, req.acting_user_id)
        _require_user(conn, req.target_user_id)
        db.delete_user(conn, req.target_user_id)
        return {"deleted_user_id": req.target_user_id}
