import importlib.util
import io
import json
from pathlib import Path
from types import SimpleNamespace
import zipfile

import numpy as np
import pandas as pd
import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

spec = importlib.util.spec_from_file_location("tf_api", Path(__file__).resolve().parents[1] / "routes/fastapi_transcription_factor.py")
api = importlib.util.module_from_spec(spec)
spec.loader.exec_module(api)


def test_signature_cleans_duplicates_and_nonfinite():
    matrix, removed = api.prepare_signature(pd.DataFrame({"gene": ["A", "A", "B", "C", "D"], "stat": [1, -3, 2, 0.5, np.inf]}), "gene", "stat")
    assert matrix.loc["contrast", "A"] == -3
    assert removed == 2
    assert set(matrix.columns) == {"A", "B", "C"}


def test_invalid_signature():
    with pytest.raises(ValueError):
        api.prepare_signature(pd.DataFrame({"gene": ["A", "B", "C"], "stat": [1, 1, 1]}), "gene", "stat")


def test_real_ulm_and_commercial_filter(monkeypatch, tmp_path):
    monkeypatch.setattr(api, "SNAPSHOT_DIR", tmp_path)
    import decoupler as dc
    calls = []
    net = pd.DataFrame({"source": ["TF1"] * 5 + ["TF2"] * 5,
                        "target": list("ABCDE") * 2,
                        "weight": [1, 1, -1, -1, 1, -1, -1, 1, 1, -1]})
    def get(url, params, timeout):
        calls.append(params)
        raw = net.rename(columns={"source": "source_genesymbol", "target": "target_genesymbol"}).copy()
        raw["is_stimulation"] = (raw.weight > 0).astype(int)
        raw["is_inhibition"] = (raw.weight < 0).astype(int)
        return SimpleNamespace(text=raw.to_csv(index=False, sep="\t"), raise_for_status=lambda: None)
    monkeypatch.setattr(api.requests, "get", get)
    app = FastAPI()
    app.include_router(api.router)
    client = TestClient(app)
    monkeypatch.setattr(api, "USERS_ROOT", tmp_path / "users")
    result_dir = api.USERS_ROOT / "test-workspace" / "mrna/csv-files/output/wald_case_control"
    result_dir.mkdir(parents=True)
    (result_dir / "merged_results_wald_case_control.csv").write_text(
        "SYMBOL,stat\nA,2\nB,3\nC,-2\nD,-1\nE,0.5\nF,0.2\n"
    )
    response = client.post("/transcription-factor/",
                           data={"workspaceid": "test-workspace", "method": "wald_case_control",
                                 "organism": "human", "min_targets": 3})
    assert response.status_code == 200, response.text
    saved_dir = result_dir / "transcription_factor"
    assert (saved_dir / "transcription_factor_results.zip").read_bytes() == response.content
    assert (saved_dir / "tf_activity.csv").is_file()
    assert (saved_dir / "collectri_commercial.csv").is_file()
    assert json.loads((saved_dir / "metadata.json").read_text())["analysis_method"] == "wald_case_control"
    assert calls[0]["license"] == "commercial"
    assert calls[0]["datasets"] == "collectri"
    with zipfile.ZipFile(io.BytesIO(response.content)) as archive:
        result = pd.read_csv(archive.open("tf_activity.csv"))
        meta = json.loads(archive.read("metadata.json"))
        assert meta["license_filter"] == "commercial"
        assert result.set_index("TF").loc["TF1", "activity"] > 0
        assert result.set_index("TF").loc["TF2", "activity"] < 0
        assert result.padj.between(0, 1).all()


def test_no_matching_targets(monkeypatch):
    dc = SimpleNamespace(op=SimpleNamespace(collectri=lambda **kwargs: pd.DataFrame({"source": ["TF"], "target": ["X"], "weight": [1]})))
    monkeypatch.setattr(api, "fetch_commercial_collectri", lambda dc, organism: dc.op.collectri())
    with pytest.raises(ValueError, match="Insufficient"):
        api.infer_activity(dc, pd.DataFrame([[1, 2, 3]], columns=list("ABC")), "human", 3)


def test_commercial_schema_failure_does_not_fallback(monkeypatch, tmp_path):
    monkeypatch.setattr(api, "SNAPSHOT_DIR", tmp_path)
    calls = []
    def get(url, params, timeout):
        calls.append(params)
        return SimpleNamespace(text="error\nUnavailable\n", raise_for_status=lambda: None)
    monkeypatch.setattr(api.requests, "get", get)
    with pytest.raises(RuntimeError, match="schema"):
        api.fetch_commercial_collectri(None, "human")
    assert len(calls) == 1
    assert calls[0]["license"] == "commercial"


def test_snapshot_works_without_network(monkeypatch, tmp_path):
    pd.DataFrame({"source": ["TF"], "target": ["A"], "weight": [1]}).to_csv(tmp_path / "collectri_commercial.csv", index=False)
    monkeypatch.setattr(api, "SNAPSHOT_DIR", tmp_path)
    def no_request(*args, **kwargs):
        pytest.fail("Snapshot must work without querying OmniPath")
    monkeypatch.setattr(api.requests, "get", no_request)
    assert len(api.fetch_commercial_collectri(None, "human")) == 1


def test_archive_evidence_requires_commercial_license():
    spec = importlib.util.spec_from_file_location("snapshot_builder", Path(__file__).resolve().parents[1] / "scripts/build_collectri_commercial.py")
    builder = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(builder)
    evidence = {"positive": [{"resource": "Open", "via": "CollecTRI", "dataset": "collectri", "references": ["123"]}],
                "negative": [{"resource": "Restricted", "via": "CollecTRI", "dataset": "collectri", "references": ["456"]}]}
    licenses = {"Open_CollecTRI": {"license": {"purpose": "commercial"}},
                "Restricted_CollecTRI": {"license": {"purpose": "academic"}}}
    row = {"source_genesymbol": "TF", "target_genesymbol": "A", "evidences": json.dumps(evidence)}
    result = builder.select_evidence(row, licenses)
    assert result["weight"] == 1
    assert result["resources"] == "Open_CollecTRI"
    assert result["references"] == "123"
    licenses["Restricted_CollecTRI"]["license"]["purpose"] = "commercial"
    assert builder.select_evidence(row, licenses) is None


@pytest.mark.parametrize("workspaceid,method,status", [
    ("../outside", "wald_case_control", 400),
    ("test-workspace", "../outside", 400),
    ("test-workspace", "LRT", 400),
    ("missing", "wald_case_control", 404),
])
def test_workspace_request_rejects_invalid_inputs(monkeypatch, tmp_path, workspaceid, method, status):
    monkeypatch.setattr(api, "USERS_ROOT", tmp_path)
    app = FastAPI()
    app.include_router(api.router)
    response = TestClient(app).post("/transcription-factor/", data={
        "workspaceid": workspaceid, "method": method, "organism": "human", "min_targets": 5,
    })
    assert response.status_code == status


def test_workspace_request_requires_symbol_and_stat(monkeypatch, tmp_path):
    monkeypatch.setattr(api, "USERS_ROOT", tmp_path)
    folder = tmp_path / "example/mrna/csv-files/output/wald_case_control"
    folder.mkdir(parents=True)
    (folder / "merged_results_wald_case_control.csv").write_text("gene,log2FoldChange\nA,1\n")
    app = FastAPI()
    app.include_router(api.router)
    response = TestClient(app).post("/transcription-factor/", data={
        "workspaceid": "example", "method": "wald_case_control", "organism": "human", "min_targets": 5,
    })
    assert response.status_code == 400
    assert "SYMBOL" in response.text and "stat" in response.text



@pytest.mark.parametrize("deg_filter,column", [
    ("FC2_p0.05", "padj"),
    ("FC2_p0.05_pvalue", "pvalue"),
    ("FC2_p0.05_pvalue_up", "pvalue"),
    ("FC2_p0.05_pvalue_down", "pvalue"),
])
def test_ora_uses_saved_deg_and_background(monkeypatch, tmp_path, deg_filter, column):
    from scipy.stats import fisher_exact

    monkeypatch.setattr(api, "USERS_ROOT", tmp_path / "users")
    monkeypatch.setattr(api, "SNAPSHOT_DIR", tmp_path / "snapshot")
    folder = api.USERS_ROOT / "example/mrna/csv-files/output/wald_case_control"
    (folder / "deg" / deg_filter).mkdir(parents=True)
    frame = pd.DataFrame({"SYMBOL": list("ABCDEFGHIJ") + ["A", "EXCLUDED"],
                          "padj": [0.01] * 3 + [0.5] * 7 + [0.01, np.nan],
                          "log2FoldChange": [2] * 12})
    frame.to_csv(folder / "merged_results_wald_case_control.csv", index=False)
    frame.iloc[[0, 1, 2, 10]].to_csv(folder / "deg" / deg_filter / "filtered_gene_list.csv", index=False)
    # Saved membership is authoritative, even when the original differs.
    background = frame.iloc[:11].copy()
    background.loc[0, "padj"] = np.nan
    background.to_csv(folder / "deg" / f"background_{column}.csv", index=False)
    pd.DataFrame({"SYMBOL": ["WRONG"]}).to_csv(
        folder / "deg" / f"background_{'pvalue' if column == 'padj' else 'padj'}.csv", index=False)
    frame.loc[len(frame)] = ["ORIGINAL_ONLY", 0.5, 1]
    frame.to_csv(folder / "merged_results_wald_case_control.csv", index=False)
    net = pd.DataFrame({"source": ["TF1"] * 3 + ["TF2"] * 3,
                        "target": list("ABCDEF"), "weight": [1, -1, 1, 1, 1, 1]})
    monkeypatch.setattr(api, "fetch_commercial_collectri", lambda dc, organism: net)
    app = FastAPI()
    app.include_router(api.router)
    response = TestClient(app).post("/transcription-factor/", data={
        "workspaceid": "example", "method": "wald_case_control", "organism": "human",
        "min_targets": 3, "tf_method": "ORA", "deg_filter": deg_filter,
    })
    assert response.status_code == 200, response.text
    saved = folder / "transcription_factor/ora" / deg_filter
    assert (saved / "transcription_factor_results.zip").read_bytes() == response.content
    result = pd.read_csv(saved / "tf_ora.csv").set_index("TF")
    meta = json.loads((saved / "metadata.json").read_text())
    assert meta["background_genes"] == 10  # unique symbols in the saved file
    assert meta["background_file"] == f"deg/background_{column}.csv"
    assert meta["pvalue_column"] == column
    assert meta["deg_genes"] == 3
    assert result.loc["TF1", "pvalue"] == pytest.approx(fisher_exact([[3, 0], [0, 7]], alternative="greater").pvalue)
    assert result.loc["TF1", "fold_enrichment"] == pytest.approx(10 / 3)
    assert result.loc["TF1", "padj"] == pytest.approx(result.loc["TF1", "pvalue"] * 2)
    assert result.loc["TF2", "overlap_degs"] == 0  # still part of the BH family
    assert not (folder / "transcription_factor/tf_activity.csv").exists()


def test_ora_rejects_deg_outside_background(monkeypatch):
    frame = pd.DataFrame({"SYMBOL": list("ABC"), "padj": [0.1] * 3, "log2FoldChange": [1] * 3})
    with pytest.raises(ValueError, match="subset"):
        api.infer_ora(None, frame, pd.DataFrame({"SYMBOL": ["OUTSIDE"]}), "human", 3)


@pytest.mark.parametrize("deg_filter,column", [
    ("FC2_p0.05", "padj"), ("FC2_p0.05_pvalue", "pvalue"),
])
def test_ora_requires_saved_background(monkeypatch, tmp_path, deg_filter, column):
    monkeypatch.setattr(api, "USERS_ROOT", tmp_path)
    folder = tmp_path / "example/mrna/csv-files/output/wald_case_control"
    deg_dir = folder / "deg" / deg_filter
    deg_dir.mkdir(parents=True)
    pd.DataFrame({"SYMBOL": ["A"]}).to_csv(deg_dir / "filtered_gene_list.csv", index=False)
    pd.DataFrame({"SYMBOL": list("ABC"), "padj": [0.1] * 3,
                  "log2FoldChange": [1] * 3}).to_csv(folder / "merged_results_wald_case_control.csv", index=False)
    app = FastAPI()
    app.include_router(api.router)
    response = TestClient(app).post("/transcription-factor/", data={
        "workspaceid": "example", "method": "wald_case_control",
        "min_targets": 3, "tf_method": "ORA", "deg_filter": deg_filter,
    })
    assert response.status_code == 400
    assert f"background_{column}.csv not found" in response.json()["detail"]


@pytest.mark.parametrize("tf_method", ["ULM", "ORA"])
@pytest.mark.parametrize("marker", ["registry", "region_registry", "venn_info"])
def test_rejects_venn_comparison(monkeypatch, tmp_path, tf_method, marker):
    monkeypatch.setattr(api, "USERS_ROOT", tmp_path)
    output_root = tmp_path / "example/mrna/csv-files/output"
    folder = output_root / "comparison"
    folder.mkdir(parents=True)
    if marker == "venn_info":
        (folder / "venn_info.csv").write_text("data_type\ndeg\n")
    else:
        field = "analysis_type" if marker == "registry" else "deg_method"
        pd.DataFrame([{field: "comparison", "record_type": "venn"}]).to_csv(
            output_root / "analysis_info.csv", index=False)
    app = FastAPI()
    app.include_router(api.router)
    response = TestClient(app).post("/transcription-factor/", data={
        "workspaceid": "example", "method": "comparison", "min_targets": 3,
        "tf_method": tf_method, "deg_filter": "A_and_B",
    })
    assert response.status_code == 400
    assert "Venn Comparison results are not supported" in response.json()["detail"]


def test_tf_input_list_excludes_venn_results(tmp_path):
    import ast

    # Load the discovery function without executing Streamlit page rendering.
    source = Path(__file__).resolve().parents[2] / "frontend/content/rcode/13_transcription_factor.py"
    # Backend-only Docker mount: the source is supplied separately for this check.
    if not source.is_file():
        pytest.skip("Frontend source is not mounted in this runtime")
    module = ast.parse(source.read_text())
    function = next(node for node in module.body if isinstance(node, ast.FunctionDef) and node.name == "registered_inputs")
    namespace = {"Path": Path, "pd": pd}
    exec(compile(ast.Module(body=[function], type_ignores=[]), str(source), "exec"), namespace)
    records = []
    for method, record_type in [("wald", "statistical"), ("venn_result", "venn"), ("legacy_venn", "statistical")]:
        folder = tmp_path / method
        folder.mkdir()
        (folder / f"merged_results_{method}.csv").write_text("SYMBOL,stat\nA,1\n")
        records.append({"analysis_type": method, "record_type": record_type, "data_type": "deg"})
    (tmp_path / "legacy_venn/venn_info.csv").write_text("data_type\ndeg\n")
    pd.DataFrame(records).to_csv(tmp_path / "analysis_info.csv", index=False)
    assert list(namespace["registered_inputs"](tmp_path)) == ["wald"]
