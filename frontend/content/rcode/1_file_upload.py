import streamlit as st
from pathlib import Path
import requests
import pandas as pd
from src.common.upload import csv_upload

# ... 상단 설정 생략 (page_setup 등) ...

def render_file_upload(params):

    from src.common.tester_datasets import render_assigned_datasets
    render_assigned_datasets("mrna")

    st.markdown("## Upload CSV Files (DESeq2 / 통계 결과 포함 CSV)")

    # Streamlit 저장 경로

    csv_dir = Path(st.session_state.workspace_analysis, "csv-files")
    csv_dir.mkdir(parents=True, exist_ok=True)

    FASTAPI_FILE_UPLOAD = "http://design-pathway-backend:8000/api/file-upload/"
    LAST_UPLOADED_KEY = "mrna_last_uploaded_filename"
    UPLOAD_COMPLETED_KEY = "mrna_upload_completed"
    PROCESSED_FILENAME_KEY = "mrna_processed_filename"

    # Create tabs for Configure, Run, Result, Download

    tab1, tab2, tab3, tab4 = st.tabs(["Configure", "Run", "Result", "Download"])

    # 1. 파일 저장 로직 (Tab 1에서 실행)
    with tab1:
        st.markdown("### Configure File Upload")
        with st.form("csv-upload", clear_on_submit=True):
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
        
            if st.button("🚀 Start Processing", key="run_processing"):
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
        result_files = sorted(csv_dir.glob("*.csv"), key=lambda path: path.stat().st_mtime_ns, reverse=True)
        if result_files:
            processed_filename = st.session_state.get(PROCESSED_FILENAME_KEY)
            default_index = next(
                (index for index, path in enumerate(result_files) if path.name == processed_filename),
                0,
            )
            latest_file = st.selectbox(
                "확인할 CSV 파일",
                result_files,
                index=default_index,
                format_func=lambda path: path.name,
                key=f"mrna_upload_result_file_{st.session_state.workspace_analysis}",
            )
            try:
                df = pd.read_csv(latest_file)
                st.markdown(f"#### {latest_file.name}")
                st.dataframe(df, use_container_width=True)
            except Exception as exc:
                st.error(f"CSV 파일을 읽는 중 오류가 발생했습니다: {exc}")
        else:
            st.info("워크스페이스에 저장된 CSV 파일이 없습니다.")


    with tab4:
        st.markdown("### Download Results")
    
        uploaded_files = sorted(csv_dir.glob("*.csv"), key=lambda path: path.stat().st_mtime_ns, reverse=True)
        if not uploaded_files:
            st.info("다운로드할 CSV 파일이 없습니다.")
        else:
            st.subheader("📥 Available Downloads")
            processed_filename = st.session_state.get(PROCESSED_FILENAME_KEY)
            default_index = next(
                (index for index, path in enumerate(uploaded_files) if path.name == processed_filename),
                0,
            )
            download_file = st.selectbox(
                "다운로드할 CSV 파일",
                uploaded_files,
                index=default_index,
                format_func=lambda path: path.name,
                key=f"mrna_upload_download_file_{st.session_state.workspace_analysis}",
            )
            st.download_button(
                label=f"📥 Download {download_file.name}",
                data=download_file.read_bytes(),
                file_name=download_file.name,
                mime="text/csv",
            )
        
            # Download ID Conversion result if available
