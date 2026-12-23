import importlib.util
from pathlib import Path

import streamlit as st

from src.common.analysis_parameters import format_method_label, list_analysis_methods
from src.common.common import page_setup

# 기본 설정
params = page_setup()
st.title("GSEA GO")

RCODE_DIR = Path(__file__).resolve().parent


def _load_render(filename: str, func_name: str, module_name: str):
    spec = importlib.util.spec_from_file_location(module_name, RCODE_DIR / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return getattr(module, func_name)


ANALYSES = {
    "📊 Gene Set Enrichment Analysis (GSEA)": lambda: _load_render("10_gsego.py", "render_gsego", "gsea_go_gsego")(params),
    "📈 GSEA plot": lambda: _load_render("11_gseaplot.py", "render_gseaplot", "gsea_go_gseaplot")(params),
    "🕸️ Ridgeplot": lambda: _load_render("12_ridgeplot.py", "render_ridgeplot", "gsea_go_ridgeplot")(params),
}

nav_col, method_col = st.columns([3, 2])
with nav_col:
    selected = st.segmented_control(
        "분석 선택",
        options=list(ANALYSES.keys()),
        default=list(ANALYSES.keys())[0],
        label_visibility="collapsed",
        key="gsea_go_selected",
    )
with method_col:
    # GSEA는 two-group(wald) 비교에만 적용되므로 LRT는 제외합니다.
    method_options = [
        m for m in list_analysis_methods(st.session_state.workspace_analysis) if m != "LRT"
    ]
    if method_options:
        st.selectbox(
            "분석 방법 선택",
            method_options,
            format_func=format_method_label,
            label_visibility="collapsed",
            key="gsea_go_method",
        )
    else:
        st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요.")

ANALYSES[selected or list(ANALYSES.keys())[0]]()
