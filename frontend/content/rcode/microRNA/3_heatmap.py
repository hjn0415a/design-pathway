import os
import requests
import streamlit as st
from pathlib import Path
import pandas as pd

from src.common.common import page_setup

# 기본 설정
params = page_setup()
st.title("Heatmap")

FASTAPI_HEATMAP = os.getenv("FASTAPI_HEATMAP", "http://design-pathway-backend:8000/api/heatmap/")
FASTAPI_SAMPLE_CORRELATION = os.getenv(
    "FASTAPI_SAMPLE_CORRELATION",
    FASTAPI_HEATMAP.rstrip("/") + "/sample-correlation",
)

# ----------------- 메인 탭 -----------------
main_tabs = st.tabs(["🌡️ Heatmap", "🔗 Sample Correlation Heatmap"])
heatmap_tab = main_tabs[0]
sample_correlation_tab = main_tabs[1]

with heatmap_tab:
    sub_tabs = st.tabs(["⚙️ Configure", "🚀 Run", "📊 Result", "⬇️ Download"])
    configure_tab, run_tab, result_tab, download_tab = sub_tabs

    # Configure    
    with configure_tab:
        # analysis_info.csv 경로
        analysis_info_path = Path(st.session_state.workspace_analysis) / "csv-files" / "output" / "analysis_info.csv"
        method_options = []
        mirna_heatmap_selected_method = None

        if analysis_info_path.exists():
            try:
                info_df = pd.read_csv(analysis_info_path)
                # 'analysis_type' 컬럼에서 wald, LRT 추출
                if "analysis_type" in info_df.columns:
                    method_options = info_df["analysis_type"].dropna().unique().tolist()
                else:
                    st.warning("analysis_info.csv에 'analysis_type' 컬럼이 없습니다.")
            except Exception as e:
                st.warning(f"analysis_info.csv를 읽는 중 오류: {e}")
        else:
            st.warning("analysis_info.csv 파일이 존재하지 않습니다.")

        if method_options:
            def format_func(option):
                if option == "LRT":
                    return "All groups"
                if option.startswith("wald_"):
                    return f"Two groups: {option.replace('wald_', '').replace('_', ' ')}"
                return option

            mirna_heatmap_selected_method = st.selectbox("분석 방법 선택", method_options, format_func=format_func, help="분석에 사용할 비교그룹을 선택을(two groups, three groups) 선택합니다.")
            st.session_state.mirna_heatmap_selected_method = mirna_heatmap_selected_method
        else:
            st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요.")

        mirna_width_heatmap = st.number_input("Plot Width", value=10.0, step=0.5, min_value=1.0, help="히트맵의 너비를 설정합니다.")
        mirna_height_heatmap = st.number_input("Plot Height", value=14.0, step=0.5, min_value=1.0, help="히트맵의 높이를 설정합니다.")
        mirna_top_n_genes = st.number_input("Top N genes (by padj)", value=100, step=10, min_value=1, help="P-value(padj) 기준으로 상위 N개의 유전자를 시각화합니다.")
        mirna_clustering_method_options = ["complete","average","single","mcquitty","median","centroid","ward.D","ward.D2"]

        mirna_clustering_method = st.selectbox("Clustering Method",mirna_clustering_method_options,index=0,
        help="Heatmap의 hierarchical clustering method를 선택합니다. 3개 이상 그룹 비교에서는 ward.D2를 추천합니다.")
        
        heatmap_payload = {
            "workspace": str(st.session_state.workspace_analysis),
            "method": mirna_heatmap_selected_method,
            "width": mirna_width_heatmap,
            "height": mirna_height_heatmap,
            "top_n_genes": int(mirna_top_n_genes),
            "color_low": "#6699E0",
            "color_high": "#E06666",
            "fontsize_row": 6,
            "fontsize_col": 10,
            "clustering_method": mirna_clustering_method,
        }

        # ----------------- 🎨 고급 디자인 옵션 추가 -----------------
        st.markdown("##### 🎨 Advanced Design Options (Custom)")
        use_custom_style = st.toggle(
            "Enable Advanced Heatmap Customization", 
            value=False, 
            help="이 스위치를 활성화하면 히트맵 색상 팔레트와 폰트 크기 옵션을 커스텀하게 정의할 수 있습니다."
        )

        if use_custom_style:
            with st.container(border=True):
                # 1. 색상 지정을 위한 컬러피커 배열
                st.markdown("**Expression Color Palette**")
                c1, c2 = st.columns(2)
                with c1:
                    color_low = st.color_picker("Low Expression Color (color_low)", value="#6699E0", help="발현량이 낮을 때 표현할 색상입니다.")
                with c2:
                    color_high = st.color_picker("High Expression Color (color_high)", value="#E06666", help="발현량이 높을 때 표현할 색상입니다.")

                # 2. 텍스트 라벨 폰트 크기 설정
                st.markdown("**Label Font Size Customization**")
                col_row, col_col = st.columns(2)
                with col_row:
                    fontsize_row = st.number_input("Row Font Size (Genes)", value=6, step=1, min_value=1, help="행(유전자) 이름의 글자 크기를 결정합니다.")
                with col_col:
                    fontsize_col = st.number_input("Column Font Size (Samples)", value=6, step=1, min_value=1, help="열(샘플) 이름의 글자 크기를 결정합니다.")

            # 토글 활성화 시 사용자가 수정한 입력 값으로 갱신
            heatmap_payload.update({
                "color_low": color_low,
                "color_high": color_high,
                "fontsize_row": fontsize_row,
                "fontsize_col": fontsize_col
            })
        
        st.session_state.mirna_width_heatmap = mirna_width_heatmap
        st.session_state.mirna_height_heatmap = mirna_height_heatmap
        st.session_state.mirna_top_n_genes = mirna_top_n_genes
        st.session_state.mirna_clustering_method = mirna_clustering_method
        st.session_state["mirna_heatmap_params"] = heatmap_payload

    # Run
    with run_tab:
        if "mirna_heatmap_selected_method" in st.session_state and st.session_state.mirna_heatmap_selected_method:
            mirna_heatmap_selected_method = st.session_state.mirna_heatmap_selected_method
            display_text = "All groups" if mirna_heatmap_selected_method == "LRT" else (f"Two groups: {mirna_heatmap_selected_method.replace('wald_', '').replace('_', ' ')}" if mirna_heatmap_selected_method.startswith("wald_") else mirna_heatmap_selected_method)
            st.info(f"선택된 분석 방법: **{display_text}**")

            # FastAPI에서 저장하는 위치와 동일한 경로 설정
            output_dir = Path(st.session_state.workspace_analysis) / "csv-files" / "output" / mirna_heatmap_selected_method / "heatmap"
            output_filename = f"heatmap_{mirna_heatmap_selected_method}_top{int(st.session_state.mirna_top_n_genes)}.svg"
            mirna_output_svg_heatmap = output_dir / output_filename

            # session_state에 저장
            st.session_state.mirna_output_svg_heatmap = mirna_output_svg_heatmap

            if st.button("🚀 Run Heatmap"):
                with st.spinner("Running R Heatmap analysis..."):
                    try:
                        payload = st.session_state.get("mirna_heatmap_params", {}).copy()
                        payload["workspace"] = str(st.session_state.workspace_analysis)
                        payload["method"] = mirna_heatmap_selected_method
                        
                        response = requests.post(FASTAPI_HEATMAP, json=payload, timeout=300)

                        if response.status_code == 200:
                            # 디렉토리 생성
                            output_dir.mkdir(parents=True, exist_ok=True)
                            
                            # SVG 파일 저장 (FastAPI와 동일한 위치)
                            with open(mirna_output_svg_heatmap, "wb") as f_out:
                                f_out.write(response.content)
                            
                            st.success(f"✅ Heatmap generated successfully at: {mirna_output_svg_heatmap}")
                        else:
                            st.error(f"❌ Server error: {response.text}")

                    except requests.exceptions.Timeout:
                        st.error("⏱️ Request timeout (5 minutes)")
                    except requests.exceptions.RequestException as e:
                        st.error(f"❌ Connection failed: {e}")
        else:
            st.warning("⚠️ Configure 탭에서 분석 방법을 먼저 선택해주세요.")

    # Result
    with result_tab:
        if "mirna_output_svg_heatmap" in st.session_state:
            mirna_output_svg_heatmap = st.session_state.mirna_output_svg_heatmap
            
            if mirna_output_svg_heatmap.exists():
                st.markdown(f"### Heatmap Result: {mirna_output_svg_heatmap.name}")
                st.image(str(mirna_output_svg_heatmap), caption="Heatmap", width=800)
            else:
                st.info("Heatmap을 생성하려면 Run 탭에서 실행해주세요.")
        else:
            st.info("Configure와 Run 탭을 먼저 실행해주세요.")


with sample_correlation_tab:
    sample_configure, sample_run, sample_result, sample_download = st.tabs(
        ["⚙️ Configure", "🚀 Run", "📊 Result", "⬇️ Download"]
    )

    with sample_configure:
        analysis_info_path = (
            Path(st.session_state.workspace_analysis)
            / "csv-files"
            / "output"
            / "analysis_info.csv"
        )
        sample_methods = []
        if analysis_info_path.exists():
            try:
                sample_methods = (
                    pd.read_csv(analysis_info_path)["analysis_type"]
                    .dropna()
                    .astype(str)
                    .unique()
                    .tolist()
                )
            except (KeyError, pd.errors.EmptyDataError, pd.errors.ParserError):
                sample_methods = []

        if sample_methods:
            sample_method = st.selectbox(
                "Analysis method",
                sample_methods,
                key="mirna_sample_correlation_method_selection",
                format_func=lambda option: (
                    "All groups"
                    if option == "LRT"
                    else option.replace("wald_", "").replace("_", " ")
                ),
            )
        else:
            sample_method = None
            st.info("Run statistical analysis first.")

        correlation_method = st.selectbox(
            "Correlation method",
            ["pearson", "spearman"],
            format_func=str.title,
        )
        col_width, col_height = st.columns(2)
        with col_width:
            sample_width = st.number_input(
                "Plot Width", value=8.0, min_value=3.0, step=0.5,
                key="mirna_sample_correlation_width",
            )
        with col_height:
            sample_height = st.number_input(
                "Plot Height", value=7.0, min_value=3.0, step=0.5,
                key="mirna_sample_correlation_height",
            )

        st.markdown("##### 🎨 Design")
        color_col1, color_col2 = st.columns(2)
        with color_col1:
            sample_color_low = st.color_picker(
                "Low Correlation", "#2166AC", key="mirna_sample_correlation_low"
            )
        with color_col2:
            sample_color_high = st.color_picker(
                "High Correlation", "#B2182B", key="mirna_sample_correlation_high"
            )
        sample_fontsize = st.number_input(
            "Font Size", value=10, min_value=5, step=1,
            key="mirna_sample_correlation_fontsize",
        )

        st.session_state["mirna_sample_correlation_params"] = {
            "workspace": str(st.session_state.workspace_analysis),
            "method": sample_method,
            "width": sample_width,
            "height": sample_height,
            "correlation_method": correlation_method,
            "color_low": sample_color_low,
            "color_high": sample_color_high,
            "fontsize": int(sample_fontsize),
        }

    with sample_run:
        sample_params = st.session_state.get("mirna_sample_correlation_params", {})
        selected_sample_method = sample_params.get("method")
        if not selected_sample_method:
            st.info("Select an analysis method in Configure.")
        else:
            output_dir = (
                Path(st.session_state.workspace_analysis)
                / "csv-files"
                / "output"
                / selected_sample_method
                / "sample_correlation"
            )
            output_file = output_dir / (
                f"sample_correlation_{selected_sample_method}_"
                f"{sample_params['correlation_method']}.svg"
            )
            st.session_state["mirna_sample_correlation_output"] = output_file

            if st.button("🚀 Run Sample Correlation Heatmap"):
                with st.spinner("Calculating sample correlations..."):
                    try:
                        response = requests.post(
                            FASTAPI_SAMPLE_CORRELATION,
                            json=sample_params,
                            timeout=300,
                        )
                        if response.status_code == 200:
                            output_dir.mkdir(parents=True, exist_ok=True)
                            output_file.write_bytes(response.content)
                            st.success("Sample correlation heatmap generated.")
                        else:
                            st.error(f"Server error: {response.text}")
                    except requests.exceptions.Timeout:
                        st.error("Request timeout (5 minutes).")
                    except requests.exceptions.RequestException as error:
                        st.error(f"Connection failed: {error}")

    with sample_result:
        output_file = st.session_state.get("mirna_sample_correlation_output")
        if output_file and Path(output_file).exists():
            st.image(
                str(output_file),
                caption="Sample Correlation Heatmap",
                width=800,
            )
        else:
            st.info("Run the sample correlation heatmap first.")

    with sample_download:
        output_file = st.session_state.get("mirna_sample_correlation_output")
        if output_file and Path(output_file).exists():
            output_file = Path(output_file)
            st.download_button(
                "⬇️ Download Sample Correlation SVG",
                data=output_file.read_bytes(),
                file_name=output_file.name,
                mime="image/svg+xml",
            )
        else:
            st.info("No sample correlation result is available.")

    # Download
    with download_tab:
        if "mirna_output_svg_heatmap" in st.session_state:
            mirna_output_svg_heatmap = st.session_state.mirna_output_svg_heatmap
            
            if mirna_output_svg_heatmap.exists():
                with open(mirna_output_svg_heatmap, "rb") as f:
                    st.download_button(
                        label="⬇️ Download Heatmap SVG",
                        data=f,
                        file_name=mirna_output_svg_heatmap.name,
                        mime="image/svg+xml"
                    )
                st.success(f"📁 File location: {mirna_output_svg_heatmap}")
            else:
                st.warning("⚠️ Heatmap 파일이 존재하지 않습니다. Run 탭에서 먼저 실행해주세요.")
        else:
            st.info("Configure와 Run 탭을 먼저 실행해주세요.")
