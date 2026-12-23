import streamlit as st
from pathlib import Path
import requests
import pandas as pd
import shutil
def render_file_upload_demo(params):
    st.markdown("## Upload Demo Data")

    # Streamlit 저장 경로
    csv_dir = Path(st.session_state.workspace_analysis, "csv-files")
    csv_dir.mkdir(parents=True, exist_ok=True)

    FASTAPI_FILE_UPLOAD = "http://design-pathway-backend:8000/api/file-upload"
    DATA_DIR = Path(__file__).parent.parent.parent / "data"

    def upload_demo_file(demo_file_path: Path, demo_file_name: str):
        try:
            with open(demo_file_path, "rb") as f:
                demo_file_bytes = f.read()

            with st.spinner(f"Uploading {demo_file_name} to the server..."):
                # 기존 폴더 삭제 후 새로 생성 (이전 데모 파일 교체)
                if csv_dir.exists():
                    shutil.rmtree(csv_dir)
                csv_dir.mkdir(parents=True, exist_ok=True)

                # 로컬 워크스페이스에 데모 파일 저장
                save_path = csv_dir / demo_file_name
                with open(save_path, "wb") as f:
                    f.write(demo_file_bytes)

                try:
                    # 백엔드로 전송할 데이터 (payload)
                    # perform_analysis는 'Yes'로 하드코딩
                    payload = {
                        "perform_analysis": "No",
                        "target_dir": str(csv_dir)
                    }

                    # 백엔드 API 호출
                    response = requests.post(
                        FASTAPI_FILE_UPLOAD,
                        files={"file": (demo_file_name, demo_file_bytes)},
                        data=payload,
                        stream=True
                    )

                    if response.status_code == 200:
                        st.success(f"✅ {demo_file_name} 데이터가 성공적으로 업로드 되었습니다. Statistical Analysis에서 통계분석을 진행해주세요.")

                    else:
                        st.error(f"❌ Server error: {response.status_code} - {response.text}")

                except requests.exceptions.RequestException as e:
                    st.error(f"❌ Connection error: {e}")
                except Exception as e:
                    st.error(f"An unexpected error occurred: {e}")

        except FileNotFoundError:
            st.error(f"❌ Demo file not found at {demo_file_path}")
        except Exception as e:
            st.error(f"An error occurred: {e}")

    # 버튼을 눌러 데모 데이터를 백엔드로 전송
    col1, col2 = st.columns(2)
    with col1:
        if st.button("📂 예시 데이터 파일 업로드", type="primary", use_container_width=True):
            upload_demo_file(DATA_DIR / "stat_no count_twogroups.csv", "demo_data.csv")

    with col2:
        if st.button("📂 miRNA 예시 데이터 파일 업로드", type="primary", use_container_width=True):
            upload_demo_file(DATA_DIR / "miRNA_data_deduplicated.csv", "miRNA_data_deduplicated.csv")
