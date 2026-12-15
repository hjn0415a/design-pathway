import streamlit as st
from pathlib import Path
import requests
import pandas as pd
from src.common.upload import csv_upload
from src.common.common import page_setup

# ... 상단 설정 생략 (page_setup 등) ...
params = page_setup()

from src.common.tester_datasets import render_assigned_datasets
render_assigned_datasets("mirna")

st.markdown("## Upload CSV Files (DESeq2 / 통계 결과 포함 CSV)")

# Streamlit 저장 경로

csv_dir = Path(st.session_state.workspace_analysis, "csv-files")
csv_dir.mkdir(parents=True, exist_ok=True)

FASTAPI_FILE_UPLOAD = "http://design-pathway-backend:8000/api/file-upload/"
LAST_UPLOADED_KEY = "mirna_last_uploaded_filename"
UPLOAD_COMPLETED_KEY = "mirna_upload_completed"
PROCESSED_FILENAME_KEY = "mirna_processed_filename"

# Create tabs for Configure, Run, Result, Download

tab1, tab2, tab3, tab4 = st.tabs(["Configure", "Run", "Result", "Download"])

# 1. 파일 저장 로직 (Tab 1에서 실행)
with tab1:
    st.markdown("### Configure File Upload")
    with st.form("mirna-csv-upload", clear_on_submit=True):
        uploaded_files = st.file_uploader("Upload CSV files", type=["csv"], accept_multiple_files=True)
        overwrite = st.checkbox("같은 이름의 CSV 덮어쓰기", value=False)
        submitted = st.form_submit_button("Upload CSV")

    if submitted:
        if uploaded_files:
            for uploaded_file in uploaded_files:
                save_path = csv_dir / Path(uploaded_file.name).name
                if save_path.exists() and not overwrite:
                    st.warning(f"'{save_path.name}'은 이미 존재합니다. 덮어쓰려면 체크해주세요.")
                    continue
                save_path.write_bytes(uploaded_file.getbuffer())
                st.session_state[LAST_UPLOADED_KEY] = save_path.name
                st.session_state[UPLOAD_COMPLETED_KEY] = False
                st.success(f"✅ '{save_path.name}'가 준비되었습니다. Run 탭에서 처리를 시작하세요.")
        else:
            st.warning("파일을 선택해주세요.")

# 2. 백엔드 전송 및 처리 로직 (Tab 2에서 실행)
with tab2:
    st.markdown("### Run Upload and Processing")
    
    # 로컬 디렉토리에 파일이 있는지 확인
    existing_files = list(csv_dir.glob("*.csv"))
    
    if not existing_files:
        st.info("파일이 없습니다. Configure 탭에서 먼저 업로드해주세요.")
    else:
        names = [file.name for file in existing_files]
        latest = st.session_state.get(LAST_UPLOADED_KEY)
        target_file_path = csv_dir / st.selectbox("처리할 CSV", names, index=names.index(latest) if latest in names else 0)
        st.write(f"준비된 파일: `{target_file_path.name}`")
        
        if st.button("🚀 Start Processing", key="mirna_run_processing"):
            with st.spinner("백엔드로 전송 및 분석 중..."):
                try:
                    # [핵심] 로컬에 저장된 파일을 읽어서 백엔드로 전송
                    with open(target_file_path, "rb") as f:
                        files = {"file": (target_file_path.name, f)}
                        payload = {"target_dir": str(csv_dir)} # 필요한 페이로드
                        
                        response = requests.post(
                            FASTAPI_FILE_UPLOAD,
                            files=files,
                            data=payload
                        )
                    
                    if response.status_code == 200:
                        result = response.json() # 백엔드에서 보낸 JSON 파싱
                        st.success(f"서버 응답: {result['message']}")
                        st.session_state[UPLOAD_COMPLETED_KEY] = True
                        st.session_state[PROCESSED_FILENAME_KEY] = target_file_path.name
                    else:
                        st.error(f"❌ 서버 응답 에러: {response.status_code}")
                        
                except Exception as e:
                    st.error(f"❌ 에러 발생: {e}")

# 3. 결과 확인 (Tab 3)
with tab3:
    if st.session_state.get(UPLOAD_COMPLETED_KEY):
        latest_file = csv_dir / st.session_state[PROCESSED_FILENAME_KEY]
        if latest_file.exists():
            df = pd.read_csv(latest_file)
            st.dataframe(df)
        else:
            st.warning("처리된 CSV 파일을 찾을 수 없습니다. Configure 탭에서 파일을 다시 업로드해주세요.")
            st.session_state[UPLOAD_COMPLETED_KEY] = False
    else:
        st.info("먼저 Run 탭에서 프로세스를 완료해주세요.")


with tab4:
    st.markdown("### Download Results")
    
    if not st.session_state.get(UPLOAD_COMPLETED_KEY):
        st.info("Run the processing in the 'Run' tab to download results.")
    else:
        st.subheader("📥 Available Downloads")
        
        # Download uploaded/processed file
        uploaded_files = list(csv_dir.glob("*.csv"))
        if uploaded_files:
            latest_file = csv_dir / st.session_state[PROCESSED_FILENAME_KEY]
            if latest_file.exists():
                with open(latest_file, "rb") as f:
                    st.download_button(
                        label=f"📥 Download {latest_file.name}",
                        data=f.read(),
                        file_name=latest_file.name,
                        mime="text/csv"
                    )
            else:
                st.warning("다운로드할 처리 파일을 찾을 수 없습니다.")
        
        # Download ID Conversion result if available
