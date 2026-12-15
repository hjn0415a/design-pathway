import os
import streamlit as st
import pandas as pd
import requests
import shutil
import tempfile
from pathlib import Path

from src.common.common import page_setup
from src.common.analysis_parameters import load_parameters

# ----------------- 기본 설정 -----------------
params = page_setup()
st.title("🧬 Enrichment Cnet Plot Analysis")

FASTAPI_CNET = os.getenv(
    "FASTAPI_CNET", "http://design-pathway-backend:8000/api/cnetplot"
)


def get_analysis_targets(database):
    if database == "Reactome":
        return [("Reactome", "Reactome")]
    return [("BP", "GO_BP"), ("CC", "GO_CC"), ("MF", "GO_MF")]


def extract_result_archive(response: requests.Response, output_dir: Path) -> None:
    """Extract a backend result ZIP and verify its Cnetplot artifacts."""
    output_dir.mkdir(parents=True, exist_ok=True)
    archive_path = output_dir / "result.zip"
    archive_path.write_bytes(response.content)
    try:
        shutil.unpack_archive(str(archive_path), extract_dir=str(output_dir))
    finally:
        archive_path.unlink(missing_ok=True)
    if not any(output_dir.glob("*_cnetplot.svg")) or not (output_dir / "parameters.json").is_file():
        raise ValueError("Result archive did not include the Cnetplot SVG and parameters.json.")

# ----------------- 메인 탭 -----------------
main_tabs = st.tabs(["🧬 Enrichment Cnet Plot"])
cnet_tab = main_tabs[0]

with cnet_tab:
    sub_tabs = st.tabs(["⚙️ Configure", "🚀 Run", "📊 Result", "⬇️ Download"])
    configure_tab, run_tab, result_tab, download_tab = sub_tabs

    # ----------------- Configure -----------------
    with configure_tab:
        workspace = Path(st.session_state.workspace_analysis)
        analysis_info_path = Path(st.session_state.workspace_analysis) / "csv-files" / "output" / "analysis_info.csv"
        method_options = []
        selected_method = None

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
            st.info("PathwayAnalysis를 진행한 결과만 CnetPlot 분석이 가능합니다. Pathway analysis를 안하셨다면 먼저 분석을 진행해주세요.")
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

        if selected_method:
            deg_dir = workspace / "csv-files" / "output" / selected_method / "deg"
            combo_csv = deg_dir / "combo_names.csv"
            
            # Read registered DEG/comparison children without interpreting their names as FC/p values.
            combo_options = []
            if {"deg_method", "deg_filter", "deg_path"} <= set(info_df.columns):
                registered = info_df[info_df["deg_method"].fillna("").eq(selected_method)]
                for _, record in registered.iterrows():
                    if pd.notna(record["deg_filter"]) and pd.notna(record["deg_path"]):
                        gene_path = (workspace / "csv-files" / "output" / str(record["deg_path"])).resolve()
                        if gene_path.parent.parent == deg_dir.resolve() and gene_path.is_file():
                            combo_options.append(str(record["deg_filter"]))
            if not combo_options and combo_csv.is_file():
                combo_options = pd.read_csv(combo_csv)["combo"].dropna().astype(str).tolist()
            combo_options = list(dict.fromkeys(combo_options))
            if not combo_options:
                st.info("선택한 method의 DEG 또는 comparison 결과가 없습니다.")
                st.stop()
            combo = st.selectbox(
                "하위 DEG / comparison 결과",
                combo_options,
                key=f"cnet_source_{selected_method}",
            )
            saved_parameters = load_parameters(deg_dir / combo / "cnetplot" / "parameters.json")
            if saved_parameters:
                saved_parameters["workspace"] = str(workspace)
                st.session_state["cnet_params"] = saved_parameters

            database_options = ["GO", "Reactome"]
            database = st.selectbox(
                "Database",
                database_options,
                index=(database_options.index(saved_parameters["database"])
                       if saved_parameters.get("database") in database_options else 0),
                key=f"cnet_database_{selected_method}_{combo}",
            )
            showCategory = st.number_input("Number of categories to show", value=int(saved_parameters.get("showCategory", 5)), step=1, key=f"cnet_categories_{selected_method}_{combo}", help="시각화할 상위 카테고리(경로)의 개수를 설정합니다.")
            plot_width = st.number_input("Plot width", value=float(saved_parameters.get("plot_width", 8.0)), step=0.5, key=f"cnet_width_{selected_method}_{combo}", help="생성될 그래프의 너비를 설정합니다.")
            plot_height = st.number_input("Plot height", value=float(saved_parameters.get("plot_height", 6.0)), step=0.5, key=f"cnet_height_{selected_method}_{combo}", help="생성될 그래프의 높이를 설정합니다.")

            cnet_payload = {
                "workspace": str(workspace),
                "method": selected_method,
                "combo": combo,
                "showCategory": showCategory,
                "database": database,
                "plot_width": plot_width,
                "plot_height": plot_height,
                "layout_type": "nicely",
                # "circular_plot": False,
                "color_edge": "#BEBEBE",
                "size_edge": 0.5,
                "color_category": "#E5C494",
                "size_category": 1.2,
                "color_item": "#BEBEBE",
                "size_item": 1.0,
            }

            st.markdown("##### 🎨 Advanced Layout & Style Options (Custom)")

            use_custom_style = st.toggle("Enable Advanced Layout & Style Customization", value=bool(saved_parameters), key=f"cnet_use_custom_style_{selected_method}_{combo}", help="이 스위치를 켜면" \
            "하단의 상세 레이아웃 및 디자인 인자가 API로 함께 전송됩니다. 끄면 백엔드의 기본값(Default) 설정을 따릅니다.")

            if use_custom_style:
                with st.container(border=True):
                    # 1. 레이아웃 관련 설정
                    # c_lay1, c_lay2 = st.columns(2)
                    # with c_lay1:
                    #     circular_plot = st.checkbox("Circular Plot", value=False, help="체크하면 네트워크를 원형 구조로 배치합니다.")
                    # with c_lay2:
                    #     layout_type = st.selectbox(
                    #         "Layout Type", 
                    #         ["nicely", "kk", "fr", "circle"], 
                    #         index=0, 
                    #         disabled=circular_plot,
                    #         help="노드 배치 알고리즘을 선택합니다. (Circular Plot 체크 시 무시될 수 있습니다.)"
                    #     )
                    layout_type = st.selectbox(
                            "Layout Type", 
                            ["nicely", "kk", "fr", "circle"], 
                            index=["nicely", "kk", "fr", "circle"].index(saved_parameters.get("layout_type", "nicely")) if saved_parameters.get("layout_type", "nicely") in ["nicely", "kk", "fr", "circle"] else 0,
                            disabled=False,
                            key=f"cnet_layout_type_{selected_method}_{combo}",
                            help="노드 배치 알고리즘을 선택합니다. (Circular Plot 체크 시 무시될 수 있습니다.)"
                        )

                    # 2. 에지 설정 (색상 및 두께 추가)
                    st.markdown("**Edge Customization**")
                    c_edge1, c_edge2 = st.columns(2)
                    with c_edge1:
                        color_edge = st.color_picker("Edge Color", value=saved_parameters.get("color_edge", "#BEBEBE"), key=f"cnet_color_edge_{selected_method}_{combo}", help="선(Edge)의 색상을 지정합니다.")
                    with c_edge2:
                        size_edge = st.number_input("Edge Size (Thickness)", value=float(saved_parameters.get("size_edge", 0.5)), step=0.1, format="%.1f", key=f"cnet_size_edge_{selected_method}_{combo}", help="선(Edge)의 굵기를 설정합니다.")

                    # 3. 노드 스타일 설정 (Category & Item)
                    st.markdown("**Node Customization**")
                    c_cat, c_item = st.columns(2)
                    
                    with c_cat:
                        st.caption("📂 Pathway (Category) Node")
                        color_category = st.color_picker("Category Color", value=saved_parameters.get("color_category", "#E5C494"), key=f"cnet_color_category_{selected_method}_{combo}")
                        size_category = st.number_input("Category Size", value=float(saved_parameters.get("size_category", 1.2)), step=0.1, format="%.1f", key=f"cnet_size_category_{selected_method}_{combo}")
                    
                    with c_item:
                        st.caption("🧬 Gene (Item) Node")
                        color_item = st.color_picker("Item Color", value=saved_parameters.get("color_item", "#BEBEBE"), key=f"cnet_color_item_{selected_method}_{combo}")
                        size_item = st.number_input("Item Size", value=float(saved_parameters.get("size_item", 1.0)), step=0.1, format="%.1f", key=f"cnet_size_item_{selected_method}_{combo}")

                # 토글이 ON일 때만 딕셔너리에 인자 추가 업데이트
                cnet_payload.update({
                    "layout_type": layout_type,
                    # "circular_plot": circular_plot,
                    "color_edge": color_edge,
                    "size_edge": size_edge,
                    "color_category": color_category,
                    "size_category": size_category,
                    "color_item": color_item,
                    "size_item": size_item,
                })

            # 최종 세션 상태에 저장
            if st.button("💾 Save Configuration", key="save_cnet_configuration", use_container_width=True):
                st.session_state["cnet_params"] = cnet_payload
                st.success("Configuration saved.")

    # ----------------- Run -----------------
    with run_tab:
        if "cnet_params" in st.session_state:
            payload = st.session_state["cnet_params"]
            run_database = payload["database"]
            if st.button(f"🚀 Run {run_database} Cnet Plot"):

                with st.spinner("Running Cnet Plot via FastAPI..."):
                    try:
                        response = requests.post(FASTAPI_CNET, json=payload, timeout=300)

                        if response.status_code == 200:
                            output_dir = workspace / "csv-files" / "output" / selected_method / "deg" / combo / "cnetplot"
                            if output_dir.exists():
                                shutil.rmtree(output_dir)
                            extract_result_archive(response, output_dir)

                            st.success("📦 Cnet Plot results downloaded and unzipped successfully!")

                        else:
                            st.error(f"❌ Server error: {response.text}")
                    except (requests.exceptions.RequestException, ValueError, shutil.ReadError) as e:
                        st.error(f"Connection failed: {e}")
        else:
            st.info("Please complete DEG filtering first before running Cnet Plot.")

    # ----------------- Result -----------------
    with result_tab:
        
        result_config = st.session_state.get("cnet_params", {})
        result_database = result_config.get("database", "GO")
        output_dir = workspace / "csv-files" / "output" / selected_method / "deg"/ combo / "cnetplot"
        for label, prefix_suffix in get_analysis_targets(result_database):
            st.markdown(f"### {combo} - {label}")
            file_prefix = f"{selected_method}_{combo}_{prefix_suffix}"
            plot_file = output_dir/f"{file_prefix}_cnetplot.svg"
            if plot_file.exists():
                st.image(str(plot_file), width=750)
            else:
                st.warning(f"No Cnet plot found for {combo}")

    # ----------------- Download -----------------
    with download_tab:
        if combo:
            output_dir = (
                workspace
                / "csv-files"
                / "output"
                / selected_method
                / "deg"
                / combo
                / "cnetplot"
            )

            download_database = st.session_state.get(
                "cnet_params", {}
            ).get("database", "GO")
            database_marker = (
                "_Reactome_" if download_database == "Reactome" else "_GO_"
            )
            plot_files = (
                list(output_dir.glob(f"*{database_marker}*cnetplot.svg"))
                if output_dir.exists()
                else []
            )

            if plot_files:
                with tempfile.TemporaryDirectory() as tmpdir:
                    tmpdir = Path(tmpdir)

                    dst = tmpdir / f"{combo}_{download_database}_cnetplot"
                    dst.mkdir(parents=True, exist_ok=True)
                    for plot_file in plot_files:
                        shutil.copy2(plot_file, dst / plot_file.name)

                    zip_path = shutil.make_archive(
                        str(tmpdir / f"CnetPlot_{download_database}_{combo}"),
                        "zip",
                        tmpdir
                    )

                    with open(zip_path, "rb") as f:
                        st.download_button(
                            label=f"⬇️ Download {download_database} Cnet Plot Results (ZIP)",
                            data=f,
                            file_name=f"CnetPlot_{download_database}_{combo}.zip",
                            mime="application/zip",
                        )
            else:
                st.info("No Cnet plot results available for download.")
        else:
            st.info("Please select a DEG / comparison result first.")
