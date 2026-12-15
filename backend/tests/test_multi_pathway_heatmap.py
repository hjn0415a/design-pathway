import io
import subprocess
import sys
import zipfile
from pathlib import Path
from types import SimpleNamespace

import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from routes import fastapi_multi_pathway_heatmap as route


@pytest.fixture
def setup(tmp_path):
    app = FastAPI()
    app.include_router(route.router, prefix="/api")
    payload = dict(workspace=str(tmp_path), method="wald_A_B", combo_name="FC2",
                   database="GO", ontology="BP", pathway_ids=["GO:1", "GO:2"],
                   pathway_geneid_type="ENTREZID")
    return TestClient(app), payload


def make_inputs(payload):
    method = Path(payload["workspace"]) / "csv-files/output" / payload["method"]
    combo = method / "deg" / payload["combo_name"]
    analysis = "Reactome" if payload["database"] == "Reactome" else payload["ontology"]
    suffix = "Reactome" if analysis == "Reactome" else f"GO_{analysis}"
    files = [method / f'rld_{payload["method"]}.rds', combo / "filtered_gene_list.csv",
             combo / analysis / f'{payload["method"]}_{payload["combo_name"]}_{suffix}_enrichResult.rds']
    for path in files:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("fixture")


@pytest.mark.parametrize("database", ["GO", "Reactome"])
def test_success_and_cleanup(setup, monkeypatch, database):
    client, payload = setup
    payload["database"] = database
    if database == "Reactome":
        payload["pathway_ids"] = ["R-HSA-1", "R-HSA-2"]
    make_inputs(payload)
    runs = []

    def fake_run(args, **kwargs):
        runs.append(Path(args[2]))
        assert args[3:5] == [payload["method"], payload["combo_name"]]
        assert args[6:] == [database, ",".join(payload["pathway_ids"]), "ENTREZID"]
        assert args[5] == ("BP" if database == "GO" else "Reactome")
        method = Path(args[2]) / "csv-files/output" / args[3]
        assert (method / f"rld_{args[3]}.rds").read_text() == "fixture"
        output = method / "deg" / args[4] / args[5] / "multi_heatmap"
        output.mkdir()
        for name in route.OUTPUT_FILES:
            (output / name).write_text(name)
        (output / "unrelated.txt").write_text("not returned")
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(route.subprocess, "run", fake_run)
    for _ in range(2):
        response = client.post("/api/multi_pathway_heatmap/", json=payload)
        assert response.status_code == 200
        with zipfile.ZipFile(io.BytesIO(response.content)) as archive:
            assert set(archive.namelist()) == set(route.OUTPUT_FILES)
    assert runs[0] != runs[1]
    assert all(not path.exists() for path in runs)


@pytest.mark.parametrize("change", [
    {"pathway_ids": ["GO:1"]}, {"pathway_ids": ["GO:1", "GO:1"]},
    {"pathway_ids": ["GO:1", " "]}, {"pathway_ids": ["GO:1,GO:2", "GO:3"]},
    {"database": "invalid"}, {"ontology": "invalid"}, {"method": "../escape"},
])
def test_invalid_request(setup, change):
    client, payload = setup
    payload.update(change)
    assert client.post("/api/multi_pathway_heatmap/", json=payload).status_code == 422


def test_missing_inputs(setup):
    client, payload = setup
    assert client.post("/api/multi_pathway_heatmap/", json=payload).status_code == 404


@pytest.mark.parametrize("failure, expected", [("r_error", 500), ("timeout", 504), ("missing_output", 500)])
def test_failure_cleanup(setup, monkeypatch, failure, expected):
    client, payload = setup
    make_inputs(payload)
    runs = []

    def fake_run(args, **kwargs):
        runs.append(Path(args[2]))
        if failure == "timeout":
            raise subprocess.TimeoutExpired(args, 600)
        return SimpleNamespace(returncode=int(failure == "r_error"), stdout="", stderr="fixture failure")

    monkeypatch.setattr(route.subprocess, "run", fake_run)
    assert client.post("/api/multi_pathway_heatmap/", json=payload).status_code == expected
    assert not runs[0].exists()
