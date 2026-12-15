import base64
import os
from pathlib import Path

import pandas as pd
import requests
import streamlit as st

from src.common.common import page_setup

params = page_setup()

st.markdown("## Microbiome Normalization")

FASTAPI_MICROBIOME_NORMALIZATION = os.getenv(
    "FASTAPI_MICROBIOME_NORMALIZATION",
    "http://design-pathway-backend:8000/api/microbiome-normalization/",
)

normalization_dir = Path(st.session_state.workspace_analysis, "asv", "normalization")

tab1, tab2, tab3 = st.tabs(["Configure", "Run", "Result"])

with tab1:
    st.markdown("### Configure Normalization")
    clr_method = st.selectbox("CLR input", ["relative", "asv_count"])
    st.session_state["microbiome_normalization_config"] = {
        "clr_method": clr_method,
    }

with tab2:
    st.markdown("### Run Normalization")
    config = st.session_state.get("microbiome_normalization_config", {"clr_method": "relative"})
    st.write(f"CLR input: `{config['clr_method']}`")

    if st.button("🚀 Start Normalization", key="run_microbiome_normalization"):
        with st.spinner("Normalization 실행 중..."):
            try:
                response = requests.post(
                    FASTAPI_MICROBIOME_NORMALIZATION,
                    json={
                        "workspace": str(st.session_state.workspace_analysis),
                        "clr_method": config["clr_method"],
                    },
                )

                if response.status_code == 200:
                    result = response.json()
                    normalization_dir.mkdir(parents=True, exist_ok=True)

                    for file_key, filename in result["files"].items():
                        content = base64.b64decode(result["file_contents"][file_key])
                        (normalization_dir / filename).write_bytes(content)

                    st.session_state["microbiome_normalization_completed"] = True
                    st.session_state["microbiome_normalization_files"] = result["files"]
                    st.success(f"서버 응답: {result['message']}")
                else:
                    st.error(f"❌ 서버 응답 에러: {response.status_code} - {response.text}")

            except Exception as e:
                st.error(f"❌ 에러 발생: {e}")

with tab3:
    if not st.session_state.get("microbiome_normalization_completed"):
        st.info("먼저 Run 탭에서 normalization을 완료해주세요.")
    else:
        files = st.session_state.get("microbiome_normalization_files", {})
        for file_type, filename in files.items():
            file_path = normalization_dir / filename
            st.markdown(f"### {file_type}: {filename}")
            if file_path.exists():
                st.dataframe(pd.read_csv(file_path))
            else:
                st.warning(f"'{filename}' 파일을 찾을 수 없습니다.")
