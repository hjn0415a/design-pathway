import streamlit as st
import pandas as pd
from pathlib import Path
import requests
import os
import shutil
from src.common.common import page_setup
from src.common.analysis_parameters import load_parameters

params = page_setup()

st.title("Pathway Heatmap")

FASTAPI_PATHWAY_HEATMAP = os.getenv("FASTAPI_PATHWAY_HEATMAP", "http://design-pathway-backend:8000/api/pathway_heatmap")


def get_analysis_targets(database):
    if database == "Reactome":
        return [("Reactome", "Reactome", "Reactome")]
    return [
        ("Biological Process (BP)", "BP", "GO_BP"),
        ("Cellular Component (CC)", "CC", "GO_CC"),
        ("Molecular Function (MF)", "MF", "GO_MF"),
    ]


main_tabs = st.tabs(["⚙️ Configure", "🚀 Run", "📊 Result", "⬇️ Download"])
configure_tab, run_tab, result_tab, download_tab = main_tabs

with configure_tab:
    # 1. Method Selection
    analysis_info_path = Path(st.session_state.workspace_analysis) / "csv-files" / "output" / "analysis_info.csv"
    method_options = []
    selected_method = None

    if analysis_info_path.exists():
        try:
            info_df = pd.read_csv(analysis_info_path)
            if "analysis_type" in info_df.columns:
                method_options = info_df["analysis_type"].dropna().unique().tolist()
            else:
                st.warning("analysis_info.csv에 'analysis_type' 컬럼이 없습니다.")
        except Exception as e:
            st.warning(f"analysis_info.csv를 읽는 중 오류: {e}")
    else:
        # 💡 파일이 없으면 경고 후 실행을 완전히 중단합니다.
        st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요. (analysis_info.csv 파일이 존재하지 않습니다.)")
        st.stop()

    if method_options:
        def format_func(option):
            if option == "LRT":
                return "All groups"
            if option.startswith("wald_"):
                return f"Two groups: {option.replace('wald_', '').replace('_', ' ')}"
            return option
        selected_method = st.selectbox("Select Analysis Method", method_options, key="heatmap_method", format_func=format_func, help="분석에 사용할 통계적 방법(two groups or more groups)을 선택합니다. 또는 업로드한 csv 파일명을 기준으로 선택합니다.")
    else:
        st.warning("No analysis methods found. Please run Statistical Analysis first.")

    # 2. Combo Name Selection
    combo_options = []
    selected_combo = None
    if selected_method:
        combo_csv_path = Path(st.session_state.workspace_analysis) / "csv-files" / "output" / selected_method / "deg" / "combo_names.csv"
        if combo_csv_path.exists():
            try:
                combo_df = pd.read_csv(combo_csv_path)
                if "combo" in combo_df.columns:
                    combo_options = combo_df["combo"].dropna().unique().tolist()
            except Exception as e:
                st.warning(f"Error reading combo_names.csv: {e}")

    if combo_options:
        if st.session_state.get("heatmap_combo") not in combo_options:
            st.session_state["heatmap_combo"] = combo_options[0]
        selected_combo = st.selectbox("Select Combination", combo_options, key="heatmap_combo", help="Pathway heatmap을 그리고 싶은 조합을 선택합니다.")
    else:
        st.warning("No combinations found for the selected method. Please run DEG analysis first.")

    database = st.selectbox(
        "Database",
        ["GO", "Reactome"],
        key="heatmap_database",
    )

    # 3. Display Enrichment Tables
    if selected_method and selected_combo:
        st.markdown("### Enrichment Results")
        targets = get_analysis_targets(database)
        enrichment_tabs = st.tabs([target[0] for target in targets])

        for tab, (label, directory, prefix_suffix) in zip(
            enrichment_tabs,
            targets,
        ):
            with tab:
                result_file = Path(st.session_state.workspace_analysis) / "csv-files" / "output" / selected_method / "deg" / selected_combo / directory / f"{selected_method}_{selected_combo}_{prefix_suffix}_result.csv"
                if result_file.exists():
                    try:
                        df = pd.read_csv(result_file)
                        st.dataframe(df)
                    except Exception as e:
                        st.error(f"Error reading result file for {label}: {e}")
                else:
                    st.warning(f"No result file found for {label}.")

    # 4. Input fields
    st.markdown("### Pathway Heatmap Parameters")
    if database == "Reactome":
        ontology = "Reactome"
        st.caption("Reactome pathway results will be used.")
        pathway_id_label = "Pathway ID (e.g., R-HSA-68877)"
        pathway_id_help = "Reactome enrichment table의 pathway ID를 입력합니다."
    else:
        ontology = st.selectbox("Ontology", ["BP", "CC", "MF"], index=0, key="heatmap_ontology", help="heatmap을 그리고 싶은 pathway의 Ontology(BP,CC,MF)를 선택합니다.")
        pathway_id_label = "Pathway ID (e.g., GO:0007601)"
        pathway_id_help = "위의 ontology에서 선택한 pathway의 ID를 입력합니다. 예: GO:0007601"
    analysis_dir = "Reactome" if database == "Reactome" else ontology
    parameters_path = (
        Path(st.session_state.workspace_analysis) / "csv-files" / "output" /
        selected_method / "deg" / selected_combo / analysis_dir / "heatmap" /
        "parameters.json"
    ) if selected_method and selected_combo else Path()
    saved_parameters = load_parameters(parameters_path)
    parameter_scope = f"{selected_method}_{selected_combo}_{analysis_dir}"
    if st.session_state.get("pathway_heatmap_parameter_scope") != parameter_scope:
        for widget_key in (
            "heatmap_pathway_id",
            "heatmap_width",
            "heatmap_height",
            "heatmap_geneid_type",
            "heatmap_use_custom_style",
            "heatmap_color_low",
            "heatmap_color_high",
            "heatmap_fontsize_row",
            "heatmap_fontsize_col",
        ):
            st.session_state.pop(widget_key, None)
        st.session_state["pathway_heatmap_parameter_scope"] = parameter_scope
    pathway_id = st.text_input(pathway_id_label, value=saved_parameters.get("pathway_id", ""), key="heatmap_pathway_id", help=pathway_id_help)
    width = st.number_input("Width", value=float(saved_parameters.get("width", 8)), key="heatmap_width", help="시각화할 그래프의 너비를 설정합니다.")
    height = st.number_input("Height", value=float(saved_parameters.get("height", 10)), key="heatmap_height", help="시각화할 그래프의 높이를 설정합니다.")
    pathway_geneid_type = st.text_input("Pathway GeneID Type", value=saved_parameters.get("pathway_geneid_type", "ENTREZID"), key="heatmap_geneid_type", help="위의 결과 table에서 geneid 컬럼의 type을 입력합니다 (예: ENTREZID, SYMBOL, TAIR).")
    
    heatmap_payload = {
        "workspace": str(st.session_state.workspace_analysis),
        "method": selected_method,
        "combo_name": selected_combo,
        "database": database,
        "ontology": ontology,
        "pathway_id": pathway_id,
        "width": width,
        "height": height,
        "pathway_geneid_type": pathway_geneid_type,
        "color_low": saved_parameters.get("color_low", "#6699E0"),
        "color_high": saved_parameters.get("color_high", "#E06666"),
        "fontsize_row": int(saved_parameters.get("fontsize_row", 8)),
        "fontsize_col": int(saved_parameters.get("fontsize_col", 10))
    }

    # ----------------- 신규 옵션 및 토글 제어 -----------------
    st.markdown("##### 🎨 Advanced Color & Font Options (Custom)")
    
    # 고급 디자인 커스텀 여부를 제어하는 토글 버튼
    use_custom_style = st.toggle(
        "Enable Advanced Color & Font Customization", 
        value=False, 
        key="heatmap_use_custom_style",
        help="이 스위치를 켜면 하단의 상세 색상 및 폰트 인자가 API로 함께 전송됩니다. 끄면 백엔드의 기본값(Default) 설정을 따릅니다."
    )

    if use_custom_style:
        with st.container(border=True):
            # 1. 색상 팔레트 설정
            st.markdown("**Color Customization**")
            c1, c2 = st.columns(2)
            with c1:
                color_low = st.color_picker("Low Expression Color (color_low)", value=saved_parameters.get("color_low", "#6699E0"), key="heatmap_color_low", help="발현 지표 기준 두 번째 그라데이션 색상을 선택합니다.")
            with c2:
                color_high = st.color_picker("High Expression Color (color_high)", value=saved_parameters.get("color_high", "#E06666"), key="heatmap_color_high", help="발현 지표 기준 첫 번째 그라데이션 색상을 선택합니다.")

            # 2. 폰트 크기 설정
            st.markdown("**Font Size Customization**")
            f_row, f_col = st.columns(2)
            with f_row:
                fontsize_row = st.number_input("Row Font Size (Genes)", value=int(saved_parameters.get("fontsize_row", 8)), step=1, min_value=1, key="heatmap_fontsize_row", help="행 유전자 이름 레이블의 폰트 크기를 설정합니다.")
            with f_col:
                fontsize_col = st.number_input("Column Font Size (Samples)", value=int(saved_parameters.get("fontsize_col", 10)), step=1, min_value=1, key="heatmap_fontsize_col", help="열 샘플 이름 레이블의 폰트 크기를 설정합니다.")

        # 토글이 ON인 경우에만 페이로드에 확장 파라미터 병합 주입
        heatmap_payload.update({
            "color_low": color_low,
            "color_high": color_high,
            "fontsize_row": int(fontsize_row),
            "fontsize_col": int(fontsize_col)
        })

    # 세션 상태에 최종 딕셔너리 일괄 저장
    if st.button("💾 Save Configuration", key="save_pathway_heatmap_configuration", use_container_width=True):
        st.session_state["pathway_heatmap_params"] = heatmap_payload
        st.success("Configuration saved.")

with run_tab:
    current_analysis_dir = "Reactome" if database == "Reactome" else ontology
    current_heatmap_dir = (
        Path(st.session_state.workspace_analysis) / "csv-files" / "output"
        / selected_method / "deg" / selected_combo / current_analysis_dir / "heatmap"
        if selected_method and selected_combo and ontology else None
    )
    if current_heatmap_dir:
        st.session_state["pathway_heatmap_output_dir"] = current_heatmap_dir

    if "pathway_heatmap_params" in st.session_state:
        if st.button("🚀 Generate Heatmap"):
            payload = st.session_state["pathway_heatmap_params"]
            if not all(payload.values()):
                st.error("Please fill in all the parameters in the 'Configure' tab.")
            else:
                with st.spinner("Generating Pathway Heatmap via FastAPI..."):
                    try:
                        response = requests.post(FASTAPI_PATHWAY_HEATMAP, json=payload, stream=True)
                        if response.status_code == 200:
                            analysis_dir = (
                                "Reactome"
                                if payload["database"] == "Reactome"
                                else payload["ontology"]
                            )
                            # Assuming the backend returns a zip file with the heatmap
                            heatmap_dir = Path(st.session_state.workspace_analysis) / "csv-files" / "output" / payload["method"] / "deg" / payload["combo_name"] / analysis_dir / "heatmap"
                            if heatmap_dir.exists():
                                shutil.rmtree(heatmap_dir)
                            heatmap_dir.mkdir(parents=True, exist_ok=True)
                            
                            download_path = heatmap_dir / "heatmap.zip"
                            download_path.write_bytes(response.content)
                            shutil.unpack_archive(str(download_path), extract_dir=str(heatmap_dir))
                            if download_path.exists():
                                download_path.unlink()
                            
                            st.success("📦 Pathway Heatmap generated successfully!")
                        else:
                            st.error(f"❌ Server error: {response.text}")
                    except requests.exceptions.RequestException as e:
                        st.error(f"Connection failed: {e}")

with result_tab:
    heatmap_dir = st.session_state.get("pathway_heatmap_output_dir")
    if heatmap_dir:
        svg_files = sorted(heatmap_dir.glob("*.svg")) if heatmap_dir.exists() else []
        if svg_files:
            selected_svg = st.selectbox(
                "Select a heatmap to display",
                [file.name for file in svg_files],
            )
            st.image(str(heatmap_dir / selected_svg))
        else:
            st.info("No Pathway Heatmap result is available.")
    else:
        st.info("Select a method, combination, and pathway first.")

with download_tab:
    heatmap_dir = st.session_state.get("pathway_heatmap_output_dir")
    if heatmap_dir:
        svg_files = list(heatmap_dir.glob("*.svg")) if heatmap_dir.exists() else []
        if svg_files:
            zip_path = shutil.make_archive(str(heatmap_dir), "zip", str(heatmap_dir))
            with open(zip_path, "rb") as f:
                st.download_button(
                    label="⬇️ Download Heatmap (ZIP)",
                    data=f,
                    file_name="pathway_heatmap.zip",
                    mime="application/zip"
                )
            os.remove(zip_path)
        else:
            st.info("No Pathway Heatmap result is available for download.")
    else:
        st.info("Select a method, combination, and pathway first.")
