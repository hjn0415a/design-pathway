import os
import streamlit as st
import pandas as pd
import requests
import tempfile
import shutil
from pathlib import Path
from src.common.common import page_setup
from src.common.analysis_parameters import load_parameters

# ----------------- PAGE SETUP -----------------
params = page_setup()
st.title("GSEA Ridgeplot")

# ----------------- FastAPI URL -----------------
FASTAPI_RIDGEPLOT = os.getenv("FASTAPI_RIDGEPLOT", "http://design-pathway-backend:8000/api/ridgeplot")


def extract_result_archive(response: requests.Response, output_dir: Path) -> None:
    """Extract a backend result ZIP and verify its Ridgeplot artifacts."""
    output_dir.mkdir(parents=True, exist_ok=True)
    archive_path = output_dir / "result.zip"
    archive_path.write_bytes(response.content)
    try:
        shutil.unpack_archive(str(archive_path), extract_dir=str(output_dir))
    finally:
        archive_path.unlink(missing_ok=True)
    if not any(output_dir.glob("*.svg")) or not (output_dir / "parameters.json").is_file():
        raise ValueError("Result archive did not include the Ridgeplot SVG and parameters.json.")

# ----------------- Workspace 체크 -----------------
if "workspace" not in st.session_state:
    st.error("❌ Workspace not found. Please configure workspace before running Ridgeplot.")
    st.stop()
# ----------------- Main Tabs -----------------
main_tabs = st.tabs(["📊 Ridgeplot (GSEA)"])
ridge_tab = main_tabs[0]

with ridge_tab:
    sub_tabs = st.tabs(["⚙️ Configure", "🚀 Run", "📊 Result", "⬇️ Download"])
    configure_tab, run_tab, result_tab, download_tab = sub_tabs

    # ----------------- CONFIGURE -----------------
    with configure_tab:
        analysis_info_path = Path(st.session_state.workspace_analysis) / "csv-files" / "output" / "analysis_info.csv"
        method_options = []
        selected_method = None

        if analysis_info_path.exists():
            try:
                info_df = pd.read_csv(analysis_info_path)
                # 'analysis_type' 컬럼에서 wald, LRT 추출
                if "analysis_type" in info_df.columns:
                    method_options = [
                        m for m in info_df["analysis_type"].dropna().unique().tolist() 
                        if m != "LRT"]
                else:
                    st.warning("analysis_info.csv에 'analysis_type' 컬럼이 없습니다.")
            except Exception as e:
                st.warning(f"analysis_info.csv를 읽는 중 오류: {e}")
        else:
            # 💡 파일이 없으면 경고 후 실행을 완전히 중단합니다.
            st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요. (analysis_info.csv 파일이 존재하지 않습니다.)")
            st.stop()

        st.info("GSEA GO 분석은 Statistical analysis 분석이 완료된 후에 실행할 수 있습니다. Statistical analysis를 먼저 완료해주세요.")

        if method_options:
            def format_func(option):
                if option.startswith("wald_"):
                    return f"Two groups: {option.replace('wald_', '').replace('_', ' ')}"
                return option

            selected_method = st.selectbox(
                "분석 방법 선택",
                method_options,
                format_func=format_func,
                help="분석에 사용할 통계적 방법(two groups or more groups)을 선택합니다. 또는 업로드한 csv 파일명을 기준으로 선택합니다.",
            )
        else:
            # 💡 옵션 배열이 비어있어도 이후 코드가 진행되면 안 되므로 여기서도 중단합니다.
            st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요.")
            st.stop()
            
        workspace = Path(st.session_state.workspace_analysis)
        gseaplot_dir = workspace / "csv-files" / "output" / selected_method / "gsego"
        ridge_dir = gseaplot_dir / "ridgeplot"
        saved_parameters = load_parameters(ridge_dir / "parameters.json")
        if saved_parameters:
            saved_parameters["workspace"] = str(workspace)
            st.session_state["ridgeplot_params"] = saved_parameters

        width = st.number_input("Plot width", value=float(saved_parameters.get("width", 10.0)), step=0.5, key=f"ridge_width_{selected_method}", help="생성될 그래프의 너비를 설정합니다.")
        height = st.number_input("Plot height", value=float(saved_parameters.get("height", 8.0)), step=0.5, key=f"ridge_height_{selected_method}", help="생성될 그래프의 높이를 설정합니다.")

        ridgeplot_payload = {
            "workspace": str(workspace),
            "method": selected_method,
            "width": width,
            "height": height,
            "label_form": 40,
            "color_low": "#132B43",
            "color_high": "#56B1F7",
            "fill_by": "p.adjust"
        }

        # ----------------- 신규 옵션 및 토글 제어 -----------------
        st.markdown("##### 🎨 Advanced Design Options (Custom)")
        
        use_custom_style = st.toggle(
            "Enable Advanced Ridgeplot Customization", 
            value=bool(saved_parameters),
            key=f"ridge_use_custom_style_{selected_method}",
            help="이 스위치를 활성화하면 레이블 텍스트 제한 글자 수, 그라데이션 커스텀 컬러 색상, 색상 기준 지표 인자가 API 파라미터에 커스텀하게 추가됩니다."
        )

        if use_custom_style:
            with st.container(border=True):
                # 1. 텍스트 포맷 레이블 길이 제한 설정
                st.markdown("**Label Layout Customization**")
                label_form = st.number_input("Label Wrap Width (label_form)", value=int(saved_parameters.get("label_form", 40)), step=5, min_value=10, key=f"ridge_label_form_{selected_method}", help="길게 늘어지는 GO Term 레이블명을 해당 글자 수 기준으로 줄바꿈(wrapping) 처리합니다.")

                # 2. 색상 그라데이션 양 끝단 제어 (Streamlit 내장 Color Picker 사용)
                st.markdown("**Color Gradient Customization**")
                c_low, c_high = st.columns(2)
                with c_low:
                    color_low = st.color_picker("Gradient Low Color", value=saved_parameters.get("color_low", "#2C7FB8"), key=f"ridge_color_low_{selected_method}", help="통계적 유의성이 상대적으로 낮은 영역의 플롯 색상을 지정합니다.")
                with c_high:
                    color_high = st.color_picker("Gradient High Color", value=saved_parameters.get("color_high", "#CC00A3"), key=f"ridge_color_high_{selected_method}", help="통계적 유의성이 매우 높은 핵심 영역의 플롯 색상을 지정합니다.")

                # 3. 채우기 기준 통계량 선택
                st.markdown("**Statistical Metric Configuration**")
                fill_options = ["p.adjust", "pvalue", "qvalue"]
                fill_by = st.selectbox(
                    "Fill Mapping Value (fill_by)", 
                    fill_options, 
                    index=fill_options.index(saved_parameters["fill_by"]) if saved_parameters.get("fill_by") in fill_options else 0,
                    key=f"ridge_fill_by_{selected_method}",
                    help="Ridgeplot 내부 리지 곡선 영역의 색상 그라데이션 밀도를 채울 기준 통계량 지표를 선택합니다. (기본값: p.adjust)"
                )

            # 사용자가 활성화하여 커스텀한 입력값으로 데이터 조립 패킷 동적 갱신
            ridgeplot_payload.update({
                "label_form": label_form,
                "color_low": color_low,
                "color_high": color_high,
                "fill_by": fill_by
            })

        # 단 하나의 묶음 인자로 세션 상태 저장 데이터 갱신
        if st.button("💾 Save Configuration", key="save_ridgeplot_configuration", use_container_width=True):
            st.session_state["ridgeplot_params"] = ridgeplot_payload
            st.success("Configuration saved.")

    # ----------------- RUN -----------------
    with run_tab:
        if st.button("Run Ridgeplot GSEA"):
            params = st.session_state.get("ridgeplot_params", {})
            with st.spinner("Running R script via FastAPI..."):
                try:
                    response = requests.post(FASTAPI_RIDGEPLOT, json=params, timeout=600)
                    if response.status_code == 200:
                        if ridge_dir.exists():
                            shutil.rmtree(ridge_dir)
                        extract_result_archive(response, ridge_dir)

                        st.success("📦 Ridgeplot results unzipped successfully!")
                    else:
                        st.error(f"Failed: {response.status_code}")
                        st.text(response.text)
                except Exception as e:
                    st.error(f"Request failed: {e}")

    # ----------------- RESULT -----------------
    with result_tab:
        if ridge_dir.exists():
            ontology_tabs = st.tabs(["BP", "CC", "MF"])
            for ont_tab, ont in zip(ontology_tabs, ["BP", "CC", "MF"]):
                with ont_tab:
                    st.subheader(f"Ontology: {ont}")
                    ont_svgs = sorted([f for f in os.listdir(ridge_dir) if f.endswith(".svg") and ont in f])
                    if ont_svgs:
                        for i in range(0, len(ont_svgs), 2):
                            svg_pair = ont_svgs[i:i+2]
                            cols = st.columns(len(svg_pair))
                            for col, svg_file in zip(cols, svg_pair):
                                with col:
                                    st.markdown(f"**{svg_file}**")
                                    st.image(ridge_dir / svg_file, width=800)
                    else:
                        st.info(f"No {ont} ridgeplots found.")
        else:
            st.warning("Output directory does not exist.")

    # ----------------- DOWNLOAD -----------------
    with download_tab:
        if ridge_dir.exists() and os.listdir(ridge_dir):
            with tempfile.TemporaryDirectory() as tmpdir:
                zip_path = shutil.make_archive(Path(tmpdir, "ridgeplot_results"), "zip", ridge_dir)
                with open(zip_path, "rb") as f:
                    st.download_button(
                        label="Download Ridgeplot Results (ZIP)",
                        data=f,
                        file_name="ridgeplot_results.zip",
                        mime="application/zip"
                    )
        else:
            st.info("No files to download.")
