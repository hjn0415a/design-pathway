import base64
import os
from pathlib import Path

import pandas as pd
import requests
import streamlit as st

from src.common.common import page_setup

params = page_setup()

st.markdown("## Microbiome QC")

FASTAPI_MICROBIOME_QC = os.getenv(
    "FASTAPI_MICROBIOME_QC",
    "http://design-pathway-backend:8000/api/microbiome-qc/",
)

metadata_dir = Path(st.session_state.workspace_analysis, "metadata")
asv_qc_dir = Path(st.session_state.workspace_analysis, "asv", "QC")

metadata_files = sorted(metadata_dir.glob("*.csv"))

if not metadata_files:
    st.info("metadata 파일이 없습니다. 먼저 microbiome file upload를 완료해주세요.")
    st.stop()

metadata_path = metadata_files[0]
metadata = pd.read_csv(metadata_path)
if "SampleID" not in metadata.columns:
    metadata = metadata.rename(columns={metadata.columns[0]: "SampleID"})

group_candidates = [col for col in metadata.columns if col != "SampleID"]

if not group_candidates:
    st.warning("group으로 사용할 metadata 열이 없습니다.")
    st.stop()

tab1, tab2, tab3 = st.tabs(["Configure", "Run", "Result"])

with tab1:
    st.markdown("### Configure QC")
    group_col = st.selectbox("Group metadata column", group_candidates)
    st.session_state["microbiome_qc_group_col"] = group_col
    st.write(f"선택된 metadata 파일: `{metadata_path.name}`")

with tab2:
    st.markdown("### Run QC")
    group_col = st.session_state.get("microbiome_qc_group_col", group_candidates[0])
    st.write(f"Group column: `{group_col}`")

    if st.button("🚀 Start QC", key="run_microbiome_qc"):
        with st.spinner("QC 결과 생성 중..."):
            try:
                response = requests.post(
                    FASTAPI_MICROBIOME_QC,
                    json={
                        "workspace": str(st.session_state.workspace_analysis),
                        "group_col": group_col,
                    },
                )

                if response.status_code == 200:
                    result = response.json()
                    asv_qc_dir.mkdir(parents=True, exist_ok=True)

                    for file_key, filename in result["files"].items():
                        content = base64.b64decode(result["file_contents"][file_key])
                        (asv_qc_dir / filename).write_bytes(content)

                    st.session_state["microbiome_qc_completed"] = True
                    st.session_state["microbiome_qc_files"] = result["files"]
                    st.success(f"서버 응답: {result['message']}")
                else:
                    st.error(f"❌ 서버 응답 에러: {response.status_code} - {response.text}")

            except Exception as e:
                st.error(f"❌ 에러 발생: {e}")

with tab3:
    if not st.session_state.get("microbiome_qc_completed"):
        st.info("먼저 Run 탭에서 QC를 완료해주세요.")
    else:
        files = st.session_state.get("microbiome_qc_files", {})
        for title, file_key in (
            ("Sample read count", "sample_read_count"),
            ("Group read count boxplot", "group_read_count_boxplot"),
        ):
            filename = files.get(file_key)
            if not filename:
                continue

            image_path = asv_qc_dir / filename
            st.markdown(f"### {title}")
            if image_path.exists():
                st.image(str(image_path))
            else:
                st.warning(f"'{filename}' 파일을 찾을 수 없습니다.")
