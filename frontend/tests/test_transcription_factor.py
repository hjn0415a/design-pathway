import io
import json
from pathlib import Path
import sys
from types import SimpleNamespace
import zipfile

import pandas as pd
import pytest
import requests
from streamlit.testing.v1 import AppTest


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
PAGE = ROOT / "content/rcode/13_transcription_factor.py"


@pytest.fixture
def workspace(tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, "src.common.common", SimpleNamespace(page_setup=lambda: None))
    root = tmp_path / "example"
    output = root / "mrna/csv-files/output"
    method = output / "dataset_A"
    method.mkdir(parents=True)
    pd.DataFrame({"SYMBOL": list("ABCDEF"), "stat": [3, -2, 1, 0.1, 0.2, 0.3],
                  "padj": [0.01, 0.01, 0.5, 0.5, 0.5, 0.5],
                  "log2FoldChange": [2, -2, 0.1, 0.1, 0.1, 0.1]}).to_csv(
        method / "merged_results_dataset_A.csv", index=False)
    single = "dataset_A/deg/FC2_p0.05/filtered_gene_list.csv"
    common = "comparison/deg/ALL_A_AND_B_AND_C/filtered_gene_list.csv"
    for relative in (single, common):
        path = output / relative
        path.parent.mkdir(parents=True)
        pd.DataFrame({"SYMBOL": ["A", "B"]}).to_csv(path, index=False)
    pd.DataFrame([
        {"analysis_type": "dataset_A"},
        {"analysis_type": "", "record_type": "deg_filter", "deg_method": "dataset_A",
         "deg_filter": "FC2_p0.05", "deg_path": single},
        {"analysis_type": "comparison", "record_type": "venn", "data_type": "deg"},
        {"analysis_type": "", "record_type": "venn", "data_type": "deg", "deg_method": "comparison",
         "deg_filter": "ALL_A_AND_B_AND_C", "deg_path": common},
    ]).fillna("").to_csv(output / "analysis_info.csv", index=False)
    return root


def page(workspace):
    test = AppTest.from_file(str(PAGE), default_timeout=20)
    test.session_state["workspace"] = workspace
    test.session_state["workspace_analysis"] = workspace / "mrna"
    return test.run()


def test_registry_excludes_unregistered_files_and_comparison_from_ulm(workspace):
    output = workspace / "mrna/csv-files/output"
    ghost = output / "unregistered"
    ghost.mkdir()
    (ghost / "merged_results_unregistered.csv").write_text("SYMBOL,stat\nA,1\n")
    test = page(workspace)
    assert not test.exception
    assert test.selectbox[1].options == ["dataset_A"]
    assert not test.button[0].disabled


def test_comparison_can_be_selected_and_previewed_without_backend_call(workspace, monkeypatch):
    def unexpected_request(*args, **kwargs):
        pytest.fail("Selecting a Comparison must not run the analysis before clicking Run")
    monkeypatch.setattr(requests, "post", unexpected_request)
    test = page(workspace)
    test.selectbox[0].select("ORA").run()
    assert "Comparison · comparison" in test.selectbox[1].options
    test.selectbox[1].select("comparison").run()
    assert not test.exception
    assert test.selectbox[2].label == "Comparison 영역"
    assert test.selectbox[2].value == "ALL_A_AND_B_AND_C"
    assert list(test.dataframe[0].value.SYMBOL) == ["A", "B"]
    assert not test.button[0].disabled
    assert any("배경 파일은 백엔드" in message.value for message in test.info)
    assert "merged_results_comparison.csv" in test.code[0].value


@pytest.mark.parametrize("method,deg_filter", [
    ("dataset_A", "FC2_p0.05"),
    ("comparison", "ALL_A_AND_B_AND_C"),
])
def test_ora_sends_selected_method_and_persists_results(workspace, monkeypatch, method, deg_filter):
    content = io.BytesIO()
    metadata = dict(tf_method="ORA", organism="human", deg_genes=2, background_genes=6,
                    deg_filter=deg_filter)
    with zipfile.ZipFile(content, "w") as archive:
        archive.writestr("metadata.json", json.dumps(metadata))
        archive.writestr("tf_ora.csv", "TF,fold_enrichment,padj\nTF1,2,0.01\n")
        archive.writestr("collectri_commercial.csv", "source,target,weight\nTF1,A,1\n")
    calls = []
    def post(url, data, timeout):
        calls.append(data)
        return SimpleNamespace(ok=True, content=content.getvalue())
    monkeypatch.setattr(requests, "post", post)
    test = page(workspace)
    test.selectbox[0].select("ORA").run()
    test.selectbox[1].select(method).run()
    test.button[0].click().run()
    assert not test.exception
    assert calls == [dict(workspaceid="example", method=method, organism="human",
                          min_targets=5, tf_method="ORA", deg_filter=deg_filter)]
    saved = workspace / "mrna/csv-files/output" / method / "transcription_factor/ora" / deg_filter / "transcription_factor_results.zip"
    assert saved.read_bytes() == content.getvalue()
    assert len(test.get("download_button")) == 1


def test_deg_choices_only_include_registered_filters(workspace):
    extra = workspace / "mrna/csv-files/output/dataset_A/deg/unregistered/filtered_gene_list.csv"
    extra.parent.mkdir()
    extra.write_text("SYMBOL\nC\n")
    test = page(workspace)
    test.selectbox[0].select("ORA").run()
    test.selectbox[1].select("dataset_A").run()
    assert not test.exception
    assert test.selectbox[2].options == ["FC2_p0.05"]


def test_missing_registry_does_not_fall_back_to_directory_scan(workspace):
    (workspace / "mrna/csv-files/output/analysis_info.csv").unlink()
    test = page(workspace)
    assert not test.exception
    assert not test.button
    assert any("등록된 분석 결과가 없습니다" in message.value for message in test.info)


@pytest.mark.parametrize("missing", ["registration", "file"])
def test_registered_comparison_stays_visible_without_region_results(workspace, missing):
    output = workspace / "mrna/csv-files/output"
    if missing == "registration":
        registry_path = output / "analysis_info.csv"
        registry = pd.read_csv(registry_path, dtype=str, keep_default_na=False)
        registry = registry[registry.deg_method.ne("comparison")]
        registry.to_csv(registry_path, index=False)
    else:
        (output / "comparison/deg/ALL_A_AND_B_AND_C/filtered_gene_list.csv").unlink()
    test = page(workspace)
    test.selectbox[0].select("ORA").run()
    assert "Comparison · comparison" in test.selectbox[1].options
    test.selectbox[1].select("comparison").run()
    assert not test.exception
    assert not test.button
    assert any("Venn 영역 결과 파일이 없습니다" in message.value for message in test.warning)
