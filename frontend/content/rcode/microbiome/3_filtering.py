import base64
import os
from pathlib import Path

import pandas as pd
import requests
import streamlit as st

from src.common.common import page_setup

params = page_setup()

st.markdown("## Microbiome Filtering")

FASTAPI_MICROBIOME_FILTERING = os.getenv(
    "FASTAPI_MICROBIOME_FILTERING",
    "http://design-pathway-backend:8000/api/microbiome-filtering/",
)

asv_dir = Path(st.session_state.workspace_analysis, "asv")
asv_files = sorted(path for path in asv_dir.glob("*.csv") if not path.name.startswith("filtered_"))

if not asv_files:
    st.info("ASV count 파일이 없습니다. 먼저 microbiome file upload를 완료해주세요.")
    st.stop()

tab1, tab2, tab3 = st.tabs(["Configure", "Run", "Result"])

with tab1:
    st.markdown("### Configure Filtering")
    selected_asv = st.selectbox("ASV count file", [path.name for path in asv_files])
    min_total_count = st.number_input("min_total_count", min_value=0, value=10, step=1)
    min_prevalence = st.number_input("min_prevalence", min_value=0.0, max_value=1.0, value=0.05, step=0.01)

    st.session_state["microbiome_filtering_config"] = {
        "selected_asv": selected_asv,
        "min_total_count": min_total_count,
        "min_prevalence": min_prevalence,
    }

with tab2:
    st.markdown("### Run Filtering")
    config = st.session_state.get("microbiome_filtering_config")

    if not config:
        st.info("Configure 탭에서 filtering parameter를 먼저 설정해주세요.")
    else:
        st.write(f"ASV file: `{config['selected_asv']}`")
        st.write(f"min_total_count: `{config['min_total_count']}`")
        st.write(f"min_prevalence: `{config['min_prevalence']}`")

        if st.button("🚀 Start Filtering", key="run_microbiome_filtering"):
            with st.spinner("Filtering 실행 중..."):
                try:
                    response = requests.post(
                        FASTAPI_MICROBIOME_FILTERING,
                        json={
                            "workspace": str(st.session_state.workspace_analysis),
                            "min_total_count": config["min_total_count"],
                            "min_prevalence": config["min_prevalence"],
                            "asv_filename": config["selected_asv"],
                        },
                    )

                    if response.status_code == 200:
                        result = response.json()
                        content = base64.b64decode(result["file_content"])
                        output_path = asv_dir / result["filename"]
                        output_path.write_bytes(content)

                        st.session_state["microbiome_filtering_completed"] = True
                        st.session_state["microbiome_filtered_filename"] = result["filename"]
                        st.success(f"서버 응답: {result['message']}")
                    else:
                        st.error(f"❌ 서버 응답 에러: {response.status_code} - {response.text}")

                except Exception as e:
                    st.error(f"❌ 에러 발생: {e}")

with tab3:
    if not st.session_state.get("microbiome_filtering_completed"):
        st.info("먼저 Run 탭에서 filtering을 완료해주세요.")
    else:
        filename = st.session_state["microbiome_filtered_filename"]
        filtered_path = asv_dir / filename
        st.markdown(f"### {filename}")
        if filtered_path.exists():
            st.dataframe(pd.read_csv(filtered_path))
        else:
            st.warning(f"'{filename}' 파일을 찾을 수 없습니다.")
