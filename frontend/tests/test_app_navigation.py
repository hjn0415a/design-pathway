"""Exercise app navigation without login services or running analysis pages."""
import logging
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest
import streamlit as st
from streamlit.testing.v1 import AppTest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


@pytest.mark.parametrize(
    "mode,sections",
    [
        ("mrna", {"공통 전처리", "Basic analysis", "DEG", "Pathway enrichment", "GSEA GO", "Advanced"}),
        ("mirna", {"공통 전처리", "Basic analysis", "miRNA"}),
        ("microbiome", {"공통 전처리"}),
        ("integrated", {"mRNA–miRNA 통합분석 (베타)"}),
    ],
)
def test_workflow_navigation(tmp_path, monkeypatch, mode, sections):
    monkeypatch.chdir(ROOT)
    monkeypatch.setitem(sys.modules, "src.common.common", SimpleNamespace(page_setup=lambda **kwargs: None))
    account = {"can_analyze": True, "is_admin": False}
    monkeypatch.setitem(sys.modules, "src.common.account", SimpleNamespace(
        ensure_login=lambda: account,
        process_pending_actions=lambda: None,
        render_account_sidebar=lambda: None,
    ))
    monkeypatch.setattr("logging.handlers.RotatingFileHandler", lambda *args, **kwargs: logging.NullHandler())
    menus = []

    def navigation(pages, **kwargs):
        menus.append(pages)
        return SimpleNamespace(run=lambda: None)

    monkeypatch.setattr(st, "navigation", navigation)
    app = AppTest.from_file(str(ROOT / "app.py"), default_timeout=20)
    app.session_state["config"] = {"IS_DEMO_MODE": False}
    app.session_state["account"] = account
    app.session_state["workspace"] = tmp_path
    app.session_state["analysis_mode"] = mode
    app.run()

    assert not app.exception
    folder = {"mrna": "mrna", "mirna": "microrna", "microbiome": "microbiome"}.get(mode)
    expected_workspace = tmp_path / folder if folder else tmp_path
    assert app.session_state["workspace_analysis"] == expected_workspace
    assert expected_workspace.is_dir()
    assert len(menus) == 1
    assert sections <= set(menus[0])
    assert "워크스페이스" in menus[0]
    headers = set(menus[0]) - sections - {"워크스페이스"}
    assert len(headers) == 1
    assert menus[0][headers.pop()][0].title == "분석 유형 선택 / 변경"
    assert "관리자" not in menus[0]
    if mode == "mrna":
        assert menus[0]["Advanced"][0].title == "Transcription Factor"
