"""Admin-assigned datasets. Identity is supplied by the trusted Streamlit server."""
import csv
import io
import os
import uuid
from pathlib import Path
from typing import Literal

import numpy as np
import pandas as pd
from fastapi import APIRouter, Depends, File, Form, HTTPException, UploadFile
from fastapi.responses import Response
from pydantic import BaseModel, Field

import account_db as db
from routes.fastapi_account import require_internal_key, _require_admin, _require_user, _workspace_dict

router = APIRouter(prefix="/account", dependencies=[Depends(require_internal_key)])
MAX_BYTES = 50 * 1024 * 1024


class RoleChange(BaseModel):
    acting_user_id: int
    target_user_id: int
    role: Literal["tester", "user"]


class AssignWorkspace(BaseModel):
    acting_user_id: int
    target_user_id: int
    name: str = Field(min_length=1, max_length=100)


class ActivateDataset(BaseModel):
    acting_user_id: int


def owned_workspace(conn, user_id, workspace_id):
    user = _require_user(conn, user_id)
    if not db.user_payload(conn, user)["can_analyze"]:
        raise HTTPException(403, "Subscription required")
    row = conn.execute("SELECT * FROM workspaces WHERE id = ? AND user_id = ?", (workspace_id, user_id)).fetchone()
    if row is None:
        raise HTTPException(404, "Workspace not found")
    if row["expires_at"] and row["expires_at"] < db.now_kst():
        raise HTTPException(410, "Workspace expired")
    return row


def dataset_file(row):
    # Only server-generated IDs from the DB participate in file paths.
    return db.USERS_ROOT / row["workspace_id"] / "_datasets" / (row["id"] + ".csv")


def validate_csv(content, mode, data_format):
    try:
        text = content.decode("utf-8-sig")
        reader = csv.reader(io.StringIO(text), strict=True)
        header = next(reader)
        if not header or any(not c.strip() for c in header) or len(set(header)) != len(header):
            raise ValueError("CSV headers must be nonempty and unique")
        if any(len(row) != len(header) for row in reader):
            raise ValueError("Every CSV row must have the same number of columns")
        frame = pd.read_csv(io.StringIO(text), dtype=str)
    except (UnicodeError, csv.Error, StopIteration, pd.errors.ParserError, pd.errors.EmptyDataError, ValueError) as exc:
        raise HTTPException(422, f"Invalid UTF-8 CSV: {exc}") from exc
    id_columns = ["miRNA"] if mode == "mirna" else ["ENSEMBL", "SYMBOL", "ENTREZID"]
    identifiers = [c for c in id_columns if c in frame.columns]
    if not identifiers:
        raise HTTPException(422, "Required identifier column: " + " or ".join(id_columns))
    if frame.empty:
        raise HTTPException(422, "CSV contains no data")
    if data_format == "results":
        if not {"log2FoldChange", "padj"} <= set(frame.columns):
            raise HTTPException(422, "Results require log2FoldChange and padj columns")
        values = frame[["log2FoldChange", "padj"]].apply(pd.to_numeric, errors="coerce")
        finite = np.isfinite(values).all(axis=1)
        if not finite.any() or not values["padj"].dropna().between(0, 1).all():
            raise HTTPException(422, "Results require finite numeric values and padj between 0 and 1")
        # Missing statistics are allowed, as in DESeq2 output, but malformed text is not.
        for col in values:
            if (frame[col].notna() & values[col].isna()).any() or np.isinf(values[col]).any():
                raise HTTPException(422, f"Invalid numeric values in {col}")
        data = frame
    else:
        if header[0] not in identifiers:
            raise HTTPException(422, "First column must contain gene identifiers")
        annotations = {"ENSEMBL", "SYMBOL", "ENTREZID", "gene_type", "miRNA"}
        samples = [c for c in frame.columns if c not in annotations]
        if len(samples) < 2 or len(frame) < 2:
            raise HTTPException(422, "Expression CSV requires sample columns, a group row, and gene rows")
        groups = frame.iloc[0][samples]
        if groups.isna().any() or groups.str.strip().eq("").any() or groups.nunique() < 2:
            raise HTTPException(422, "First data row must name at least two sample groups")
        data = frame.iloc[1:]
        if frame.iloc[0][[c for c in frame.columns if c in annotations]].notna().any():
            raise HTTPException(422, "Identifier and annotation cells must be empty in the group row")
        ids = data.iloc[:, 0].fillna("").str.strip()
        if ids.eq("").any() or ids.duplicated().any():
            raise HTTPException(422, "First-column gene identifiers must be nonempty and unique")
        if len(samples) <= groups.nunique():
            raise HTTPException(422, "Biological replicates are required for statistical analysis")
        values = data[samples].apply(pd.to_numeric, errors="coerce")
        if not np.isfinite(values.to_numpy()).all():
            raise HTTPException(422, "Sample values must all be finite numbers")
        if data_format == "counts" and ((values < 0).any().any() or (values % 1 != 0).any().any()):
            raise HTTPException(422, "Counts must be nonnegative integers")
    if not data[identifiers].apply(lambda col: col.fillna("").str.strip().ne("")).any(axis=1).all():
        raise HTTPException(422, "Each gene row requires an identifier")
    return len(data), len(frame.columns)


@router.post("/admin/users/role")
def change_role(req: RoleChange):
    with db.connect() as conn:
        conn.execute("BEGIN IMMEDIATE")
        _require_admin(conn, req.acting_user_id)
        target = _require_user(conn, req.target_user_id)
        if target["is_admin"]:
            raise HTTPException(422, "Admin accounts cannot be converted to testers")
        if req.role == "tester" and db.count_workspaces(conn, target["id"]) > 1:
            raise HTTPException(409, "Tester requires at most one workspace; existing data was not changed")
        if target["role"] != req.role:
            conn.execute("UPDATE users SET role = ?, workspace_limit = NULL WHERE id = ?", (req.role, target["id"]))
        return db.user_payload(conn, db.get_user(conn, target["id"]))


@router.get("/admin/users/{user_id}/workspaces")
def admin_workspaces(user_id: int, acting_user_id: int):
    with db.connect() as conn:
        _require_admin(conn, acting_user_id)
        _require_user(conn, user_id)
        rows = conn.execute("SELECT * FROM workspaces WHERE user_id = ? ORDER BY created_at", (user_id,)).fetchall()
        return {"workspaces": [_workspace_dict(r) for r in rows]}


@router.post("/admin/tester-workspaces")
def assign_workspace(req: AssignWorkspace):
    with db.connect() as conn:
        conn.execute("BEGIN IMMEDIATE")
        _require_admin(conn, req.acting_user_id)
        target = _require_user(conn, req.target_user_id)
        if target["role"] != "tester":
            raise HTTPException(422, "Assign the tester role first")
        if db.count_workspaces(conn, target["id"]) >= 1:
            raise HTTPException(409, "Tester already has a workspace")
        if not req.name.strip():
            raise HTTPException(422, "Workspace name is required")
        wid, now = db.new_workspace_id(), db.now_kst()
        conn.execute("INSERT INTO workspaces (id, user_id, name, memo, created_at, updated_at, expires_at) VALUES (?, ?, ?, '', ?, ?, ?)",
                     (wid, target["id"], req.name.strip(), now, now, db.new_expiry()))
        return _workspace_dict(conn.execute("SELECT * FROM workspaces WHERE id = ?", (wid,)).fetchone())


@router.post("/admin/datasets")
def upload_dataset(
    acting_user_id: int = Form(...), target_user_id: int = Form(...), workspace_id: str = Form(...),
    display_name: str = Form(..., min_length=1, max_length=255),
    analysis_mode: Literal["mrna", "mirna"] = Form(...),
    data_format: Literal["counts", "expression", "results"] = Form(...), file: UploadFile = File(...),
):
    path = None
    try:
        with db.connect() as conn:
            _require_admin(conn, acting_user_id)
            owned_workspace(conn, target_user_id, workspace_id)
            if not display_name.strip():
                raise HTTPException(422, "Display name is required")
            if not file.filename or Path(file.filename).suffix.lower() != ".csv":
                raise HTTPException(422, "Only CSV files are supported")
            content = file.file.read(MAX_BYTES + 1)
            if len(content) > MAX_BYTES:
                raise HTTPException(413, "CSV exceeds the 50 MiB limit")
            rows, cols = validate_csv(content, analysis_mode, data_format)
            did = str(uuid.uuid4())
            record = dict(id=did, workspace_id=workspace_id)
            path = dataset_file(record)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(content)
            conn.execute("INSERT INTO datasets VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                         (did, workspace_id, display_name.strip(), analysis_mode, data_format,
                          Path(file.filename.replace(chr(92), '/')).name, acting_user_id, db.now_kst(), rows, cols))
            result = dict(conn.execute("SELECT * FROM datasets WHERE id = ?", (did,)).fetchone())
        return result
    except Exception:
        if path is not None:
            path.unlink(missing_ok=True)
        raise


@router.get("/users/{user_id}/workspaces/{workspace_id}/datasets")
def list_datasets(user_id: int, workspace_id: str):
    with db.connect() as conn:
        owned_workspace(conn, user_id, workspace_id)
        return {"datasets": [dict(r) for r in conn.execute("SELECT * FROM datasets WHERE workspace_id = ? ORDER BY created_at, id", (workspace_id,))]}


@router.post("/users/{user_id}/workspaces/{workspace_id}/datasets/{dataset_id}/activate")
def activate_dataset(user_id: int, workspace_id: str, dataset_id: str, req: ActivateDataset):
    if req.acting_user_id != user_id:
        raise HTTPException(403, "Cannot activate another user's dataset")
    with db.connect() as conn:
        owned_workspace(conn, user_id, workspace_id)
        row = conn.execute("SELECT * FROM datasets WHERE id = ? AND workspace_id = ?", (dataset_id, workspace_id)).fetchone()
        if row is None:
            raise HTTPException(404, "Dataset not found")
        source = dataset_file(row)
        if not source.is_file():
            raise HTTPException(404, "Dataset file not found")
        content = source.read_bytes()
        folder = "mrna" if row["analysis_mode"] == "mrna" else "microrna"
        destination = db.USERS_ROOT / workspace_id / folder / "csv-files"
        destination.mkdir(parents=True, exist_ok=True)
        filename = f"dataset_{dataset_id}.csv"
        temp = destination / f".{uuid.uuid4()}.tmp"
        try:
            temp.write_bytes(content)
            os.replace(temp, destination / filename)
        finally:
            temp.unlink(missing_ok=True)
        return Response(content, media_type="text/csv", headers={"X-Dataset-Filename": filename})
