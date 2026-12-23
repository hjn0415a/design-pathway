import importlib.util
from pathlib import Path

import streamlit as st

from src.common.common import page_setup

# 기본 설정
params = page_setup()
st.title("공통 전처리")

RCODE_DIR = Path(__file__).resolve().parent


def _load_render(filename: str, func_name: str, module_name: str):
    spec = importlib.util.spec_from_file_location(module_name, RCODE_DIR / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return getattr(module, func_name)


IS_DEMO = st.session_state.get("config", {}).get("IS_DEMO_MODE", False)
upload_filename = "1_file_upload_demo.py" if IS_DEMO else "1_file_upload.py"
upload_func_name = "render_file_upload_demo" if IS_DEMO else "render_file_upload"

ANALYSES = {
    "📁 File Upload": lambda: _load_render(upload_filename, upload_func_name, "preprocessing_file_upload")(params),
    "🔄 ID Conversion": lambda: _load_render("2_1_IDConversion.py", "render_id_conversion", "preprocessing_id_conversion")(params),
    "🧹 Expression Filtering": lambda: _load_render("2_Filtering.py", "render_filtering", "preprocessing_filtering")(params),
    "📉 Statistical Analysis": lambda: _load_render("2_Statistical_analysis.py", "render_statistical_analysis", "preprocessing_statistical_analysis")(params),
}

selected = st.segmented_control(
    "분석 선택",
    options=list(ANALYSES.keys()),
    default=list(ANALYSES.keys())[0],
    label_visibility="collapsed",
    key="preprocessing_selected",
)

ANALYSES[selected or list(ANALYSES.keys())[0]]()
