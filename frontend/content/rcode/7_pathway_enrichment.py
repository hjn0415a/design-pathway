import importlib.util
from pathlib import Path

import streamlit as st

from src.common.analysis_parameters import format_method_label, list_analysis_methods
from src.common.common import page_setup

# 기본 설정
params = page_setup()
st.title("ORA (Overrepresentation Analysis)")

RCODE_DIR = Path(__file__).resolve().parent


def _load_render(filename: str, func_name: str, module_name: str):
    spec = importlib.util.spec_from_file_location(module_name, RCODE_DIR / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return getattr(module, func_name)


ANALYSES = {
    "📃 Differentially Expressed Genes": lambda: _load_render("6_deg.py", "render_deg", "pathway_deg")(params),
    "🔵 DEG Venn Diagram": lambda: _load_render("6_1_venn.py", "render_deg_venn", "pathway_deg_venn")(params),
    "🧬 Enrichment Analysis": lambda: _load_render("7_enrichplot.py", "render_enrichplot", "pathway_enrichplot")(params),
    "📊 Enrichment Dotplot": lambda: _load_render("7_2_go_dotplot.py", "render_go_dotplot", "pathway_go_dotplot")(params),
    "🌡️ Pathway Heatmap": lambda: _load_render("7_1_pathway_heatmap.py", "render_pathway_heatmap", "pathway_heatmap")(params),
    "🌡️ Multi Pathway Heatmap(beta)": lambda: _load_render("7_4_multi_pathway_heatmap.py", "render_multi_pathway_heatmap", "pathway_multi_heatmap")(),
    "🕸️ Gene–Pathway Network": lambda: _load_render("8_cnetplot.py", "render_cnetplot", "pathway_cnetplot")(params),
    "📊 Pathway Similarity Map": lambda: _load_render("9_emapplot.py", "render_emapplot", "pathway_emapplot")(params),
}

# DEG Venn Diagram은 여러 분석 방법의 결과를 동시에 다루는 화면이라
# 공통 "분석 방법 선택"을 쓰지 않습니다 — 선택해도 효과가 없으므로 이 탭에서는 숨깁니다.
NO_SHARED_METHOD = {"🔵 DEG Venn Diagram"}

nav_col, method_col = st.columns([3, 2])
with nav_col:
    selected = st.segmented_control(
        "분석 선택",
        options=list(ANALYSES.keys()),
        default=list(ANALYSES.keys())[0],
        label_visibility="collapsed",
        key="pathway_enrichment_selected",
    )
active = selected or list(ANALYSES.keys())[0]
with method_col:
    if active not in NO_SHARED_METHOD:
        method_options = list_analysis_methods(st.session_state.workspace_analysis)
        if method_options:
            st.selectbox(
                "분석 방법 선택",
                method_options,
                format_func=format_method_label,
                label_visibility="collapsed",
                key="pathway_enrichment_method",
            )
        else:
            st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요.")

ANALYSES[active]()
