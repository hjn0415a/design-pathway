import importlib
import sqlite3

import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

import account_db as db

COUNTS = b"ENSEMBL,c1,c2,t1,t2,SYMBOL\n,control,control,case,case,\nENSG1,1,2,3,4,TP53\n"


@pytest.fixture
def api(tmp_path, monkeypatch):
    monkeypatch.setattr(db, "DB_PATH", str(tmp_path / "test.db"))
    monkeypatch.setattr(db, "USERS_ROOT", tmp_path / "users")
    monkeypatch.setenv("INTERNAL_API_KEY", "test-secret")
    monkeypatch.setenv("ADMIN_EMAILS", "admin@example.com")
    db.init_db()
    account = importlib.import_module("routes.fastapi_account")
    datasets = importlib.import_module("routes.fastapi_datasets")
    app = FastAPI()
    app.include_router(account.router)
    app.include_router(datasets.router)
    client = TestClient(app, headers={"X-Internal-Key": "test-secret"})
    ids = []
    for name in ("admin", "customer", "other"):
        ids.append(client.post("/account/login", json={"google_sub": name, "email": name + "@example.com"}).json()["user_id"])
    return client, ids, datasets


def provision(api):
    client, (admin, customer, other), _ = api
    response = client.post("/account/admin/users/role", json={"acting_user_id": admin, "target_user_id": customer, "role": "tester"})
    assert response.status_code == 200
    assert response.json()["can_analyze"]
    assert response.json()["workspace_limit"] == 1
    response = client.post("/account/admin/tester-workspaces", json={"acting_user_id": admin, "target_user_id": customer, "name": "Test"})
    assert response.status_code == 200
    return response.json()["id"]


def upload(api, wid, content=COUNTS, **overrides):
    client, (admin, customer, _), _ = api
    data = dict(acting_user_id=admin, target_user_id=customer, workspace_id=wid, display_name="Customer counts", analysis_mode="mrna", data_format="counts")
    data.update(overrides)
    return client.post("/account/admin/datasets", data=data, files={"file": ("../../counts.csv", content, "text/csv")})


def test_end_to_end_and_conversion(api):
    client, (admin, customer, other), _ = api
    wid = provision(api)
    assert client.post(f"/account/users/{customer}/workspaces", json={"name": "No"}).status_code == 403
    assert client.post("/account/admin/tester-workspaces", json={"acting_user_id": admin, "target_user_id": customer, "name": "No"}).status_code == 409
    response = upload(api, wid)
    assert response.status_code == 200, response.text
    dataset = response.json()
    assert dataset["original_name"] == "counts.csv"
    base = f"/account/users/{customer}/workspaces/{wid}/datasets"
    assert client.get(base).json()["datasets"][0]["id"] == dataset["id"]
    activated = client.post(f"{base}/{dataset['id']}/activate", json={"acting_user_id": customer})
    assert activated.content == COUNTS
    assert (db.USERS_ROOT / wid / "mrna" / "csv-files" / f"dataset_{dataset['id']}.csv").read_bytes() == COUNTS
    # Repeated selection is safe and leaves previously generated results intact.
    output = db.USERS_ROOT / wid / "mrna" / "csv-files" / "output" / "keep.txt"
    output.parent.mkdir(); output.write_text("keep")
    assert client.post(f"{base}/{dataset['id']}/activate", json={"acting_user_id": customer}).status_code == 200
    assert output.read_text() == "keep"
    role = client.post("/account/admin/users/role", json={"acting_user_id": admin, "target_user_id": customer, "role": "user"}).json()
    assert role["workspace_limit"] == 10 and not role["can_analyze"]
    assert client.get(base).status_code == 403
    today = db.today_kst().isoformat()
    client.post("/account/admin/subscriptions", json={"acting_user_id": admin, "target_user_id": customer, "start_date": today, "end_date": today})
    assert client.get(base).json()["datasets"][0]["id"] == dataset["id"]
    for i in range(9):
        assert client.post(f"/account/users/{customer}/workspaces", json={"name": str(i)}).status_code == 200
    assert client.post(f"/account/users/{customer}/workspaces", json={"name": "eleven"}).status_code == 409
    assert client.post("/account/admin/users/role", json={"acting_user_id": admin, "target_user_id": customer, "role": "tester"}).status_code == 409


def test_authorization_and_isolation(api):
    client, (admin, customer, other), _ = api
    wid = provision(api)
    did = upload(api, wid).json()["id"]
    assert client.get("/account/admin/users", params={"acting_user_id": admin}, headers={"X-Internal-Key": "bad"}).status_code == 401
    assert client.post("/account/admin/users/role", json={"acting_user_id": other, "target_user_id": customer, "role": "user"}).status_code == 403
    assert upload(api, wid, acting_user_id=customer).status_code == 403
    client.post("/account/admin/users/role", json={"acting_user_id": admin, "target_user_id": other, "role": "tester"})
    assert client.get(f"/account/users/{other}/workspaces/{wid}/datasets").status_code == 404
    assert upload(api, wid, target_user_id=other).status_code == 404
    base = f"/account/users/{customer}/workspaces/{wid}/datasets/{did}/activate"
    assert client.post(base, json={"acting_user_id": other}).status_code == 403
    assert client.post(base.replace(did, "unknown"), json={"acting_user_id": customer}).status_code == 404


@pytest.mark.parametrize("content,kind", [
    (b"", "counts"),
    (b"SYMBOL,a,a\n,control,case\nG,1,2\n", "counts"),
    (b"SYMBOL,a,b\n,control,case\nG,1\n", "counts"),
    (b"SYMBOL,a,b\n,control,case\nG,-1,2\n", "counts"),
    (b"SYMBOL,a,b\n,control,case\nG,1.5,2\n", "counts"),
    (b"SYMBOL,a,b\n,control,control\nG,1,2\n", "counts"),
    (b"SYMBOL,a,b\n,control,case\nG,inf,2\n", "expression"),
    (b"SYMBOL,log2FoldChange,padj\nG,1,1.5\n", "results"),
    (b"SYMBOL,log2FoldChange,padj\nG,1,bad\n", "results"),
    (b"SYMBOL,log2FoldChange,padj\nG,inf,0.1\n", "results"),
])
def test_invalid_csv_not_registered(api, content, kind):
    wid = provision(api)
    response = upload(api, wid, content, data_format=kind)
    assert response.status_code == 422, response.text
    with db.connect() as conn:
        assert conn.execute("SELECT COUNT(*) FROM datasets").fetchone()[0] == 0
    assert not list(db.USERS_ROOT.rglob("*.csv"))


def test_mirna_results_expiry_and_cleanup(api):
    client, (admin, customer, _), _ = api
    wid = provision(api)
    content = b"miRNA,log2FoldChange,padj\nhsa-miR-1,1.5,0.01\nhsa-miR-2,NA,NA\n"
    response = upload(api, wid, content, analysis_mode="mirna", data_format="results")
    assert response.status_code == 200, response.text
    did = response.json()["id"]
    base = f"/account/users/{customer}/workspaces/{wid}/datasets"
    assert client.post(f"{base}/{did}/activate", json={"acting_user_id": customer}).content == content
    assert list((db.USERS_ROOT / wid / "microrna" / "csv-files").glob("*.csv"))
    with db.connect() as conn:
        conn.execute("UPDATE workspaces SET expires_at = '2000-01-01' WHERE id = ?", (wid,))
    assert client.get(base).status_code == 410
    with db.connect() as conn:
        db.sweep_expired_workspaces(conn)
        assert conn.execute("SELECT COUNT(*) FROM datasets").fetchone()[0] == 0
    assert not (db.USERS_ROOT / wid).exists()


def test_migration_is_idempotent(tmp_path, monkeypatch):
    monkeypatch.setattr(db, "DB_PATH", str(tmp_path / "old.db"))
    with sqlite3.connect(db.DB_PATH) as conn:
        conn.executescript(db.SCHEMA.replace("    role          TEXT NOT NULL DEFAULT 'user',", ""))
        conn.execute("INSERT INTO users (google_sub,email,created_at,last_login_at) VALUES ('old','old@example.com','now','now')")
    db.init_db(); db.init_db()
    with db.connect() as conn:
        row = conn.execute("SELECT * FROM users").fetchone()
        assert row["role"] == "user" and db.workspace_limit(row) == 10


def test_upload_limits_deletion_and_tester_cap(api, monkeypatch):
    client, (admin, customer, _), module = api
    wid = provision(api)
    assert client.post("/account/admin/users/workspace-limit", json={
        "acting_user_id": admin, "target_user_id": customer, "limit": 10,
    }).status_code == 422
    monkeypatch.setattr(module, "MAX_BYTES", 5)
    assert upload(api, wid).status_code == 413
    monkeypatch.setattr(module, "MAX_BYTES", 50 * 1024 * 1024)
    assert upload(api, wid).status_code == 200
    assert client.post(f"/account/users/{customer}/workspaces/{wid}/delete", json={
        "acting_user_id": customer,
    }).status_code == 200
    with db.connect() as conn:
        assert conn.execute("SELECT COUNT(*) FROM datasets").fetchone()[0] == 0
    assert not (db.USERS_ROOT / wid).exists()


@pytest.mark.parametrize("kind", ["counts", "expression"])
def test_entrez_identifier_with_trailing_annotations(api, kind):
    wid = provision(api)
    content = b"ENTREZID,c1,c2,t1,t2,SYMBOL,ENSEMBL\n,control,control,case,case,,\n7157,1,2,3,4,TP53,ENSG1\n4609,5,6,7,8,MYC,ENSG2\n"
    response = upload(api, wid, content, data_format=kind)
    assert response.status_code == 200, response.text
    assert response.json()["row_count"] == 2
    assert response.json()["column_count"] == 7
