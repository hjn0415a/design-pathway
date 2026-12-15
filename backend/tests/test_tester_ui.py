"""Streamlit component tests against a fake account API (no live accounts)."""
import sys
from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

FRONT = Path(__file__).resolve().parents[2] / "frontend"
pytestmark = pytest.mark.skipif(not FRONT.exists(), reason="Sibling frontend checkout required")


def test_customer_selects_only_matching_datasets(tmp_path):
    script = f"""
import sys
from pathlib import Path
sys.path.insert(0, {str(FRONT)!r})
import streamlit as st
import src.common.tester_datasets as ui
st.session_state.account = {{"user_id": 2, "role": "tester"}}
st.session_state.workspace_info = {{"id": "owned-workspace"}}
st.session_state.workspace_analysis = Path({str(tmp_path)!r})
def fake(method, path, **kwargs):
    if method == "GET":
        return {{"datasets": [{{"id": "abc", "display_name": "My counts", "analysis_mode": "mrna", "original_name": "counts.csv", "row_count": 2, "data_format": "counts"}}, {{"id": "def", "display_name": "Other mode", "analysis_mode": "mirna", "original_name": "mirna.csv", "row_count": 2, "data_format": "counts"}}]}}
    assert path == '/users/2/workspaces/owned-workspace/datasets/abc/activate'
    assert kwargs['json'] == {{'acting_user_id': 2}}
    from types import SimpleNamespace
    return SimpleNamespace(content=b'SYMBOL,padj,log2FoldChange\\nG,0.1,2\\n')
ui._request = fake
ui.render_assigned_datasets('mrna')
st.error('Tester reached manual upload')
"""
    app = AppTest.from_string(script).run()
    assert not app.exception
    assert [b.label for b in app.button] == ["My counts"]
    app.button[0].click().run()
    assert not app.exception and not app.error
    assert app.success
    assert (tmp_path / "csv-files" / "dataset_abc.csv").exists()
    assert app.session_state['mrna_upload_completed'] is True


def test_admin_has_role_and_workspace_assignment_controls():
    script = f"""
import sys
sys.path.insert(0, {str(FRONT)!r})
import streamlit as st
import src.common.tester_datasets as ui
st.session_state.account = {{'user_id': 1, 'is_admin': True}}
def fake(method, path, **kwargs):
    return {{'workspaces': []}}
ui._request = fake
ui.render_admin_datasets([{{'user_id': 2, 'email': 'customer@example.com', 'role': 'tester', 'is_admin': False}}])
"""
    app = AppTest.from_string(script).run()
    assert not app.exception
    assert app.radio[0].value == 'tester'
    assert len(app.button) == 2
    assert len(app.text_input) == 1
