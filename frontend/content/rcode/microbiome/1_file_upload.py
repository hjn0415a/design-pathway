import streamlit as st
from pathlib import Path
import requests
import pandas as pd
import os
from src.common.common import page_setup

params = page_setup()

st.markdown("## Upload Microbiome Files")

FASTAPI_MICROBIOME_FILE_UPLOAD = os.getenv(
    "FASTAPI_MICROBIOME_FILE_UPLOAD",
    "http://design-pathway-backend:8000/api/microbiome-file-upload/",
)

asv_dir = Path(st.session_state.workspace_analysis, "asv")
taxonomy_dir = Path(st.session_state.workspace_analysis, "taxonomy")
metadata_dir = Path(st.session_state.workspace_analysis, "metadata")

MICROBIOME_FILE_TYPES = {
    "taxonomy": taxonomy_dir,
    "asv_count": asv_dir,
    "metadata": metadata_dir,
}

tab1, tab2, tab3 = st.tabs(["Configure", "Run", "Result"])

with tab1:
    st.markdown("### Configure Microbiome File Upload")
    with st.form("microbiome-upload", clear_on_submit=True):
        taxonomy_file = st.file_uploader("Upload taxonomy CSV", type=["csv"], key="taxonomy_file")
        asv_count_file = st.file_uploader("Upload ASV count CSV", type=["csv"], key="asv_count_file")
        metadata_file = st.file_uploader("Upload metadata CSV", type=["csv"], key="metadata_file")
        overwrite = st.checkbox("같은 이름의 CSV 덮어쓰기", value=False)
        submitted = st.form_submit_button("Upload CSV")

    if submitted:
        uploaded_files = {
            "taxonomy": taxonomy_file,
            "asv_count": asv_count_file,
            "metadata": metadata_file,
        }

        if all(uploaded_files.values()):
            st.session_state["microbiome_configured_files"] = {
                file_type: {
                    "filename": Path(uploaded_file.name).name,
                    "content": uploaded_file.getvalue(),
                }
                for file_type, uploaded_file in uploaded_files.items()
            }
            st.session_state["microbiome_overwrite"] = overwrite
            st.session_state["microbiome_upload_completed"] = False
            st.success("✅ microbiome 파일 3개가 준비되었습니다. Run 탭에서 저장 및 처리를 시작하세요.")
        else:
            st.warning("taxonomy, ASV count, metadata 파일을 모두 선택해주세요.")

with tab2:
    st.markdown("### Run Upload and Processing")

    configured_files = st.session_state.get("microbiome_configured_files", {})
    target_paths = {
        file_type: MICROBIOME_FILE_TYPES[file_type] / file_info["filename"]
        for file_type, file_info in configured_files.items()
    }

    if len(target_paths) != len(MICROBIOME_FILE_TYPES):
        st.info("파일이 없습니다. Configure 탭에서 먼저 taxonomy, ASV count, metadata를 선택해주세요.")
    else:
        st.write("준비된 파일")
        for file_type, path in target_paths.items():
            st.write(f"- {file_type}: `{path.name}`")

        if st.button("🚀 Start Processing", key="run_microbiome_processing"):
            with st.spinner("백엔드로 전송 및 처리 중..."):
                try:
                    overwrite = st.session_state.get("microbiome_overwrite", False)
                    existing_files = [
                        path.name for path in target_paths.values()
                        if path.exists() and not overwrite
                    ]
                    if existing_files:
                        st.warning(f"{', '.join(existing_files)} 파일이 이미 존재합니다. Configure 탭에서 덮어쓰기를 체크해주세요.")
                        st.stop()

                    saved_files = {}
                    for file_type, file_info in configured_files.items():
                        target_dir = MICROBIOME_FILE_TYPES[file_type]
                        target_dir.mkdir(parents=True, exist_ok=True)
                        save_path = target_dir / file_info["filename"]
                        save_path.write_bytes(file_info["content"])
                        saved_files[file_type] = save_path.name

                    files = {
                        file_type: (filename, configured_files[file_type]["content"])
                        for file_type, filename in saved_files.items()
                    }
                    payload = {"workspace": str(st.session_state.workspace_analysis)}

                    response = requests.post(
                        FASTAPI_MICROBIOME_FILE_UPLOAD,
                        files=files,
                        data=payload,
                    )

                    if response.status_code == 200:
                        result = response.json()
                        st.success(f"서버 응답: {result['message']}")
                        st.session_state["microbiome_upload_completed"] = True
                        st.session_state["microbiome_processed_files"] = result["files"]
                    else:
                        st.error(f"❌ 서버 응답 에러: {response.status_code} - {response.text}")

                except Exception as e:
                    st.error(f"❌ 에러 발생: {e}")

with tab3:
    if st.session_state.get("microbiome_upload_completed"):
        processed_files = st.session_state.get("microbiome_processed_files", {})
        for file_type, target_dir in MICROBIOME_FILE_TYPES.items():
            filename = processed_files.get(file_type)
            if not filename:
                continue

            file_path = target_dir / filename
            st.markdown(f"### {file_type}")
            if file_path.exists():
                df = pd.read_csv(file_path)
                st.dataframe(df)
            else:
                st.warning(f"'{file_path.name}' 파일을 찾을 수 없습니다.")
    else:
        st.info("먼저 Run 탭에서 프로세스를 완료해주세요.")
