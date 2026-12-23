import io
import json
import importlib.util
import sys
import tempfile
import zipfile
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
PAGE = Path(__file__).resolve().parents[1] / "content/rcode/7_4_multi_pathway_heatmap.py"
spec = importlib.util.spec_from_file_location("multi_page", PAGE)
multi = importlib.util.module_from_spec(spec)
spec.loader.exec_module(multi)

# The page now only defines render_multi_pathway_heatmap() (the "Pathway
# enrichment" container page calls it from a tab); AppTest needs a runnable
# script, so this stand-in loads the page the same way and calls it.
RUNNER_PAGE = Path(tempfile.mkdtemp()) / "run_multi_pathway_heatmap.py"
RUNNER_PAGE.write_text(
    "import importlib.util\n"
    f"spec = importlib.util.spec_from_file_location('multi_page_runtime', {str(PAGE)!r})\n"
    "mod = importlib.util.module_from_spec(spec)\n"
    "spec.loader.exec_module(mod)\n"
    "mod.render_multi_pathway_heatmap()\n",
    encoding="utf-8",
)


def fixture_workspace(tmp_path, database="GO"):
    method = tmp_path / "csv-files/output/wald_A_B"
    method.mkdir(parents=True)
    pd.DataFrame({"analysis_type": ["wald_A_B"]}).to_csv(method.parent / "analysis_info.csv", index=False)
    combo = method / "deg/FC2"
    combo.mkdir(parents=True)
    pd.DataFrame({"combo": ["FC2"]}).to_csv(combo.parent / "combo_names.csv", index=False)
    ontology = "BP" if database == "GO" else "Reactome"
    analysis = combo / ontology
    analysis.mkdir()
    ids = ["GO:1", "GO:2"] if database == "GO" else ["R-HSA-1", "R-HSA-2"]
    suffix = "GO_BP" if database == "GO" else "Reactome"
    pd.DataFrame({"ID": ids, "Description": ["First", "Second"], "geneID": ["1/2", "2/3"]}).to_csv(
        analysis / f"wald_A_B_FC2_{suffix}_result.csv", index=False
    )
    return dict(workspace=str(tmp_path), method="wald_A_B", combo_name="FC2",
                database=database, ontology=ontology, pathway_ids=ids,
                pathway_geneid_type="ENTREZID")


def app(payload, select=True):
    test = AppTest.from_file(str(RUNNER_PAGE), default_timeout=20)
    test.session_state["workspace_analysis"] = payload["workspace"]
    test.session_state["multi_database"] = payload["database"]
    test.run()
    if select:
        run_with_selection(test)
    return test


def run_with_selection(test):
    # AppTest 1.43 has no data-editor API; send the checkbox edits as browser widget state.
    states = test._tree.get_widget_states()
    widget = states.widgets.add()
    widget.id = test.dataframe[0].proto.id
    widget.string_value = json.dumps({
        "edited_rows": {"0": {"Select": True}, "1": {"Select": True}},
        "added_rows": [], "deleted_rows": [],
    })
    return test._run(states)


@pytest.mark.parametrize("database", ["GO", "Reactome"])
def test_csv_selection_generate_download(tmp_path, monkeypatch, database):
    payload = fixture_workspace(tmp_path, database)
    content = io.BytesIO()
    with zipfile.ZipFile(content, "w") as archive:
        for name in multi.OUTPUT_FILES:
            archive.writestr(name, '<svg xmlns="http://www.w3.org/2000/svg" width="10" height="10"></svg>'
                             if name.endswith(".svg") else "gene_id,plotted\n2,True\n")
    calls = []

    def fake_post(url, json, timeout):
        calls.append(json)
        return SimpleNamespace(status_code=200, content=content.getvalue())

    monkeypatch.setattr(multi.requests, "post", fake_post)
    test = app(payload)
    assert not test.exception
    assert not test.button[1].disabled
    test.button[1].click()
    run_with_selection(test)
    assert not test.exception
    assert calls == [payload]
    assert len(test.success) == 1
    assert len(test.get("download_button")) == 1
    assert len(list(tmp_path.rglob("multi_pathway_heatmap.zip"))) == 1


def test_no_selection_disabled(tmp_path):
    test = app(fixture_workspace(tmp_path), select=False)
    assert not test.exception
    assert test.button[1].disabled


def test_standalone_multi_page(tmp_path):
    test = app(fixture_workspace(tmp_path), select=False)
    assert not test.exception
    assert test.title[0].value == "Multi Pathway Heatmap"
    assert not test.radio
    assert test.button[1].disabled
    assert list(test.dataframe[0].value["ID"]) == ["GO:1", "GO:2"]


def test_bad_archive_preserves_previous_results(tmp_path):
    output = tmp_path / "output"
    output.mkdir()
    (output / "multi_pathway_heatmap.svg").write_text("previous")
    archive = io.BytesIO()
    with zipfile.ZipFile(archive, "w") as zipf:
        zipf.writestr("multi_pathway_heatmap.svg", "new")
    with pytest.raises(KeyError):
        multi.save_results(archive.getvalue(), output)
    assert (output / "multi_pathway_heatmap.svg").read_text() == "previous"
