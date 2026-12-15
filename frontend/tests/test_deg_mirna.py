"""Verify miRNA DEG controls send the selected p-value criterion."""
import io
from pathlib import Path
import sys
from types import SimpleNamespace
import zipfile

import pytest
import requests
from streamlit.testing.v1 import AppTest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


@pytest.mark.parametrize('column', ['padj', 'pvalue'])
def test_selected_pvalue_column_is_sent(tmp_path, monkeypatch, column):
    monkeypatch.setitem(sys.modules, 'src.common.common', SimpleNamespace(page_setup=lambda: None))
    workspace = tmp_path / 'microrna'
    method = 'wald_case_control'
    output = workspace / 'csv-files/output'
    folder = output / method
    folder.mkdir(parents=True)
    (output / 'analysis_info.csv').write_text(f'analysis_type\n{method}\n')
    (folder / f'merged_results_{method}.csv').write_text('miRNA,log2FoldChange,padj,pvalue\nmi1,2,0.1,0.01\n')
    calls = []
    archive = io.BytesIO()
    with zipfile.ZipFile(archive, 'w'):
        pass

    def post(url, json, stream):
        calls.append(json)
        return SimpleNamespace(status_code=200, content=archive.getvalue())

    monkeypatch.setattr(requests, 'post', post)
    app = AppTest.from_file(str(ROOT / 'content/rcode/microRNA/13_deg_miRNA.py'), default_timeout=20)
    app.session_state['workspace'] = tmp_path
    app.session_state['workspace_analysis'] = workspace
    app.run()
    criterion = next(select for select in app.selectbox if select.label == 'P-value 기준')
    assert criterion.value == 'padj'
    criterion.select(column).run()
    assert any(field.label == f'{column} thresholds (comma-separated)' for field in app.text_input)
    next(button for button in app.button if 'Run DEG Filtering' in button.label).click().run()
    assert not app.exception
    assert not app.error
    assert len(calls) == 1
    assert calls[0]['pvalue_column'] == column
    assert calls[0]['workspace'] == str(workspace)
