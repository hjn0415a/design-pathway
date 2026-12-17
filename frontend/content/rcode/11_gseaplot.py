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
st.title("📊 Gseaplot")

# ----------------- FastAPI URLs -----------------
FASTAPI_TOTAL_URL = os.getenv(
    "FASTAPI_GSEAPLOT_TOTAL",
    "http://design-pathway-backend:8000/api/gseaplot/total",
)
FASTAPI_TERM_URL = os.getenv(
    "FASTAPI_GSEAPLOT_TERM",
    "http://design-pathway-backend:8000/api/gseaplot/term",
)


def extract_result_archive(
    response: requests.Response,
    output_dir: Path,
    result_pattern: str,
) -> None:
    """Extract a backend result ZIP and verify its plot and parameter artifacts."""
    output_dir.mkdir(parents=True, exist_ok=True)
    archive_path = output_dir / "result.zip"
    archive_path.write_bytes(response.content)
    try:
        shutil.unpack_archive(str(archive_path), extract_dir=str(output_dir))
    finally:
        archive_path.unlink(missing_ok=True)
    if not any(output_dir.glob(result_pattern)) or not (output_dir / "parameters.json").is_file():
        raise ValueError("Result archive did not include the plot result and parameters.json.")

# ----------------- Workspace 체크 -----------------
if "workspace" not in st.session_state:
    st.error("❌ Workspace not found. Please configure workspace before running GSEA Plot.")
    st.stop()

# ----------------- Main Tabs -----------------
main_tabs = st.tabs(["📊 GSEA Plot (Total)", "📊 GSEA Plot (Term)"])
total_tab, term_tab = main_tabs

# ================================================================
# 🧩 TOTAL GSEA PLOT TAB
# ================================================================
with total_tab:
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

            selected_method = st.selectbox("분석 방법 선택", method_options, format_func=format_func, help="분석에 사용할 통계적 방법(two groups or more groups)을 선택합니다. 또는 업로드한 csv 파일명을 기준으로 선택합니다.", key="total_selected_method")
        else:
            # 💡 옵션 배열이 비어있어도 이후 코드가 진행되면 안 되므로 여기서도 중단합니다.
            st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요.")
            st.stop()    

        workspace = Path(st.session_state.workspace_analysis)
        gseaplot_dir = workspace / "csv-files" / "output" / selected_method/"gsego"
        result_dir = gseaplot_dir / "gseaplot_total"
        result_dir.mkdir(parents=True, exist_ok=True)
        saved_total = load_parameters(result_dir / "parameters.json")

        topN = st.number_input("Top N terms to plot", value=int(saved_total.get("topN", 10)), step=1, min_value=1, key=f"total_top_n_{selected_method}", help="시각화할 상위 N개의 용어(Term)를 설정합니다.")
        width = st.number_input("Plot width", value=float(saved_total.get("width", 12.0)), step=0.5, help="생성될 그래프의 너비를 설정합니다.", key=f"total_plot_width_{selected_method}")
        height = st.number_input("Plot height", value=float(saved_total.get("height", 8.0)), step=0.5, help="생성될 그래프의 높이를 설정합니다.",key=f"total_plot_height_{selected_method}")

        # 💡 [ADDED] GSEA Total 기본 디자인 옵션 포함 페이로드 딕셔너리 구조 초기화
        total_payload = {
            "workspace": str(workspace),
            "method": selected_method,
            "topN": topN,
            "width": width,
            "height": height,
            "base_size": 12,       # 기본값 설정
            "ES_geom": "line"      # 기본값 설정
        }

        # 💡 고급 디자인 및 레이아웃 커스텀 설정 토글 스위치 추가 (Total)
        st.markdown("##### 🎨 Advanced Layout & Style Options (Custom)")
        use_custom_style_total = st.toggle(
            "Enable Advanced Layout & Style Customization", 
            value=bool(saved_total),
            key=f"total_use_custom_style_{selected_method}",
            help="이 스위치를 켜면 아래의 상세 디자인 인자가 API로 함께 전송됩니다. 꺼지면 시스템 기본값(Default) 설정을 따릅니다."
        )

        if use_custom_style_total:
            with st.container(border=True):
                c1, c2 = st.columns(2)
                with c1:
                    base_size_total = st.number_input("Base Font Size", value=int(saved_total.get("base_size", 12)), step=1, min_value=1, help="그래프 내 텍스트의 기본 폰트 크기를 지정합니다.", key=f"total_base_size_{selected_method}")
                with c2:
                    ES_geom_total = st.selectbox("Enrichment Score Geom", ["line", "dot"], index=["line", "dot"].index(saved_total["ES_geom"]) if saved_total.get("ES_geom") in ["line", "dot"] else 0, help="점수 변화 그래프의 형태(선 또는 점)를 선택합니다.", key=f"total_ES_geom_{selected_method}")
            
            # 토글이 켜졌을 때 딕셔너리 데이터 업데이트
            total_payload.update({
                "base_size": int(base_size_total),
                "ES_geom": ES_geom_total
            })

        # 최종 세션 상태에 데이터 바인딩
        if st.button("💾 Save Configuration", key="save_gsea_total_configuration", use_container_width=True):
            st.session_state["total_params"] = total_payload
            st.success("Configuration saved.")

    # ----------------- RUN -----------------
    with run_tab:
        if st.button("🚀 Run GSEA Total Plot"):
            # Use the values currently selected in the Configure tab.  Reading
            # total_params here can reuse a previous run's parameters.json.
            params = total_payload
            with st.spinner("Running GSEA total plot via FastAPI..."):
                try:
                    response = requests.post(FASTAPI_TOTAL_URL, json=params, stream=True)

                    if response.status_code == 200:
                        if result_dir.exists():
                            shutil.rmtree(result_dir)
                        extract_result_archive(response, result_dir, "*.png")

                        st.success("📦 Unzipped GSEA total results successfully!")
                    else:
                        st.error(f"❌ Server error: {response.text}")
                except (requests.exceptions.RequestException, ValueError, shutil.ReadError) as e:
                    st.error(f"Connection failed: {e}")

    # ----------------- RESULT -----------------
    with result_tab:
        if result_dir.exists():
            ontologies = ["BP", "CC", "MF"]
            ontology_tabs = st.tabs(ontologies)

            for ont_tab, ont in zip(ontology_tabs, ontologies):
                with ont_tab:
                    st.markdown(f"### {ont} Ontology Results")

                    # 해당 ontology 관련 SVG 파일 찾기
                    pngs = [f for f in os.listdir(result_dir) if f.endswith(".png") and f"_{ont}_" in f]
                
                    if pngs:
                        for png in pngs:
                            st.markdown(f"**{png}**")
                            st.image(os.path.join(result_dir, png), width=850)
                    else:
                        st.info(f"No PNG plots found for {ont}")
        else:
            st.warning("Output directory does not exist.")

    # ----------------- DOWNLOAD -----------------
    with download_tab:
        if result_dir.exists() and any(result_dir.iterdir()):
            with tempfile.TemporaryDirectory() as tmpdir:
                zip_path = shutil.make_archive(os.path.join(tmpdir, "gseaplot_total_results"), "zip", result_dir)
                with open(zip_path, "rb") as f:
                    st.download_button(
                        label="⬇️ Download GSEA Total Results (ZIP)",
                        data=f,
                        file_name="gseaplot_total_results.zip",
                        mime="application/zip",
                    )
        else:
            st.info("No files to download.")

# ================================================================
# 🧩 TERM GSEA PLOT TAB
# ================================================================
with term_tab:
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
            st.warning("analysis_info.csv 파일이 존재하지 않습니다.")
        st.info("GSEA GO 분석은 Statistical analysis 분석이 완료된 후에 실행할 수 있습니다. Statistical analysis를 먼저 완료해주세요.")
        if method_options:
            def format_func(option):
                if option.startswith("wald_"):
                    return f"Two groups: {option.replace('wald_', '').replace('_', ' ')}"
                return option

            selected_method = st.selectbox("분석 방법 선택", method_options, format_func=format_func, help="분석에 사용할 통계적 방법(two groups or more groups)을 선택합니다. 또는 업로드한 csv 파일명을 기준으로 선택합니다.", key="term_selected_method")
        else:
            st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요.")    


        # ensure gseaplot_dir is built from the selected method iSn this tab
        workspace = Path(st.session_state.workspace_analysis)
        gseaplot_dir = workspace / "csv-files" / "output" / selected_method / "gsego"
        result_dir = gseaplot_dir / "gseaplot_term"
        if not result_dir.exists():
            result_dir.mkdir(parents=True, exist_ok=True)
        saved_term = load_parameters(result_dir / "parameters.json")
        ontologies = ["BP", "CC", "MF"]
        ont = st.selectbox("Select ontology", ontologies, index=ontologies.index(saved_term["ont"]) if saved_term.get("ont") in ontologies else 0, key=f"term_select_ontology_{selected_method}")
        csv_files = {"BP": f"{selected_method}_gse_BP.csv", "CC": f"{selected_method}_gse_CC.csv", "MF": f"{selected_method}_gse_MF.csv"}
        csv_path = gseaplot_dir / csv_files[ont]
        width = st.number_input("Plot width", value=float(saved_term.get("width", 14.0)), step=0.5, help="생성될 그래프의 너비를 설정합니다.", key=f"term_plot_width_{selected_method}")
        height = st.number_input("Plot height", value=float(saved_term.get("height", 10.0)), step=0.5, help="생성될 그래프의 높이를 설정합니다.", key=f"term_plot_height_{selected_method}")
        term_payload = None
        if csv_path.exists():
            df = pd.read_csv(csv_path)
            if not df.empty:
                st.dataframe(df)
                pathway_id = st.text_input("Pathway ID (e.g., GO:0007601)", value=saved_term.get("pathway_id", ""), key=f"term_pathway_id_{selected_method}_{ont}", help="위의 ontology에서 선택한 pathway의 ID를 입력합니다. 예: GO:0007601")

                # 💡 GSEA Term 기본 페이로드 딕셔너리 구성
                term_payload = {
                    "workspace": str(workspace),
                    "method": selected_method,
                    "ont": ont,
                    "pathway_id": pathway_id,
                    "width": width,
                    "height": height,
                    "plot_color": "#00CD00",  # 기본값 설정
                    "base_size": 12,
                    "ES_geom": "line"
                }

                # 💡 고급 디자인 및 레이아웃 커스텀 설정 토글 스위치 추가
                st.markdown("##### 🎨 Advanced Layout & Style Options (Custom)")
                use_custom_style = st.toggle(
                    "Enable Advanced Layout & Style Customization", 
                    value=False, 
                    key=f"term_use_custom_style_{selected_method}_{ont}",
                    help="이 스위치를 켜면 아래의 상세 디자인 인자가 API로 전송됩니다. 꺼지면 시스템 기본값(Default)을 따릅니다."
                )

                if use_custom_style:
                    with st.container(border=True):
                        c1, c2, c3 = st.columns(3)
                        with c1:
                            plot_color = st.color_picker("Plot Color", value=saved_term.get("plot_color", "#00CD00"), key=f"term_plot_color_{selected_method}_{ont}", help="GSEA 플롯의 선/포인트 주 색상을 지정합니다.")
                        with c2:
                            base_size = st.number_input("Base Font Size", value=int(saved_term.get("base_size", 12)), step=1, min_value=1, key=f"term_base_size_{selected_method}_{ont}", help="그래프 내 텍스트의 기본 폰트 크기를 지정합니다.")
                        with c3:
                            ES_geom = st.selectbox("Enrichment Score Geom", ["line", "dot"], index=["line", "dot"].index(saved_term.get("ES_geom", "line")) if saved_term.get("ES_geom", "line") in ["line", "dot"] else 0, key=f"term_ES_geom_{selected_method}_{ont}", help="점수 변화 그래프의 형태(선 또는 점)를 선택합니다.")

                    # 토글 활성화 시 사용자 커스텀 설정으로 값 업데이트
                    term_payload.update({
                        "plot_color": plot_color,
                        "base_size": int(base_size),
                        "ES_geom": ES_geom
                    })

                # 최종 세션 상태에 데이터 바인딩
                if st.button("💾 Save Configuration", key="save_gsea_term_configuration", use_container_width=True):
                    st.session_state["term_params"] = term_payload
                    st.success("Configuration saved.")
            else:
                st.warning(f"{csv_files[ont]} is empty.")
        else:
            st.warning(f"{csv_files[ont]} not found in {gseaplot_dir}.")

    # ----------------- RUN -----------------
    with run_tab:
        if st.button("🚀 Run GSEA Term Plot"):
            if term_payload is None:
                st.warning("Select a GSEA result file and pathway ID before running the term plot.")
                st.stop()
            # Use the values currently selected in the Configure tab.  Reading
            # term_params here can reuse a previous run's parameters.json.
            params = term_payload
            with st.spinner("Running GSEA term plot via FastAPI..."):
                try:
                    response = requests.post(FASTAPI_TERM_URL, json=params, stream=True)

                    if response.status_code == 200:
                        extract_result_archive(response, result_dir, "*.svg")

                        st.success("📦 Unzipped GSEA term results successfully!")
                    else:
                        st.error(f"❌ Server error: {response.text}")
                except (requests.exceptions.RequestException, ValueError, shutil.ReadError) as e:
                    st.error(f"Connection failed: {e}")

    # ----------------- RESULT -----------------
    with result_tab:
        if result_dir.exists():
            svg_files = [f.name for f in result_dir.glob("*.svg")]
            if svg_files:
                selected_svg = st.selectbox("Select a heatmap to display", svg_files)
                if selected_svg:
                    st.image(str(result_dir / selected_svg))
            else:
                st.warning("No heatmap image found in the result directory.")
        else:
            st.info("No result directory found. Please run the analysis first.")


    # ----------------- DOWNLOAD -----------------
    with download_tab:
        if result_dir.exists() and any(result_dir.iterdir()):
            with tempfile.TemporaryDirectory() as tmpdir:
                zip_path = shutil.make_archive(os.path.join(tmpdir, "gseaplot_term_results"), "zip", result_dir)
                with open(zip_path, "rb") as f:
                    st.download_button(
                        label="⬇️ Download GSEA Term Results (ZIP)",
                        data=f,
                        file_name="gseaplot_term_results.zip",
                        mime="application/zip",
                    )
        else:
            st.info("No files to download.")
