import importlib.util
from pathlib import Path

import streamlit as st

from src.common.analysis_parameters import format_method_label, list_analysis_methods
from src.common.common import page_setup

# 기본 설정
page_setup()
st.title("Basic analysis")

RCODE_DIR = Path(__file__).resolve().parent


def _load_render(filename: str, func_name: str, module_name: str):
    spec = importlib.util.spec_from_file_location(module_name, RCODE_DIR / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return getattr(module, func_name)


ANALYSES = {
    "🌡️ Heatmap": lambda: _load_render("3_heatmap.py", "render_heatmap", "basic_analysis_heatmap")(),
    "🌋 Volcano": lambda: _load_render("4_volcano.py", "render_volcano", "basic_analysis_volcano")(),
    "📉 PCA": lambda: _load_render("5_pca.py", "render_pca", "basic_analysis_pca")(),
}

nav_col, method_col = st.columns([3, 2])
with nav_col:
    selected = st.segmented_control(
        "분석 선택",
        options=list(ANALYSES.keys()),
        default=list(ANALYSES.keys())[0],
        label_visibility="collapsed",
        key="basic_analysis_selected",
    )
with method_col:
    # Shared across Heatmap/Volcano/PCA (and their Sample Correlation /
    # Interactive Volcano sub-tabs) so picking it once applies everywhere.
    method_options = list_analysis_methods(st.session_state.workspace_analysis)
    if method_options:
        st.selectbox(
            "분석 방법 선택",
            method_options,
            format_func=format_method_label,
            label_visibility="collapsed",
            key="basic_analysis_method",
        )
    else:
        st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요.")

ANALYSES[selected or list(ANALYSES.keys())[0]]()
