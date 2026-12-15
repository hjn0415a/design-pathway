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
st.title("🧬 Enrichment Emap Plot Analysis")

FASTAPI_EMAP = os.getenv(
    "FASTAPI_EMAP", "http://design-pathway-backend:8000/api/emapplot"
)


def get_analysis_targets(database):
    if database == "Reactome":
        return [("Reactome", "Reactome")]
    return [("BP", "GO_BP"), ("CC", "GO_CC"), ("MF", "GO_MF")]


def extract_result_archive(response: requests.Response, output_dir: Path) -> None:
    """Extract a backend result ZIP and verify its Emapplot artifacts."""
    output_dir.mkdir(parents=True, exist_ok=True)
    archive_path = output_dir / "result.zip"
    archive_path.write_bytes(response.content)
    try:
        shutil.unpack_archive(str(archive_path), extract_dir=str(output_dir))
    finally:
        archive_path.unlink(missing_ok=True)
    if not any(output_dir.glob("*_emapplot.svg")) or not (output_dir / "parameters.json").is_file():
        raise ValueError("Result archive did not include the Emapplot SVG and parameters.json.")

# ----------------- 메인 탭 -----------------
main_tabs = st.tabs(["🧬 Enrichment Emap Plot"])
emap_tab = main_tabs[0]

with emap_tab:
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
            st.info("PathwayAnalysis를 진행한 결과만 emapPlot 분석이 가능합니다. Pathway analysis를 안하셨다면 먼저 분석을 진행해주세요.")
            selected_method = st.selectbox("분석 방법 선택", method_options, format_func=format_func, help="분석에 사용할 통계적 방법(two groups or more groups)을 선택합니다. 또는 업로드한 csv 파일명을 기준으로 선택합니다.")
        else:
            # 💡 옵션 배열이 비어있어도 이후 코드가 진행되면 안 되므로 여기서도 중단합니다.
            st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요.")
            st.stop()

        if selected_method:
            deg_dir = workspace / "csv-files" / "output" / selected_method / "deg"
            combo_csv = deg_dir / "combo_names.csv"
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
                key=f"emap_source_{selected_method}",
            )

        saved_parameters = load_parameters(deg_dir / combo / "emapplot" / "parameters.json")
        if saved_parameters:
            saved_parameters["workspace"] = str(workspace)
            st.session_state["emap_params"] = saved_parameters

        database_options = ["GO", "Reactome"]
        database = st.selectbox("Database", database_options, index=database_options.index(saved_parameters.get("database", "GO")) if saved_parameters.get("database", "GO") in database_options else 0, key=f"emap_database_{selected_method}_{combo}")
        showCategory = st.number_input("Number of categories to show", value=int(saved_parameters.get("showCategory", 5)), step=1, key=f"emap_categories_{selected_method}_{combo}", help="시각화할 상위 카테고리(경로)의 개수를 설정합니다.")
        plot_width = st.number_input("Plot width", value=float(saved_parameters.get("plot_width", 8.0)), step=0.5, key=f"emap_width_{selected_method}_{combo}", help="생성될 그래프의 너비를 설정합니다.")
        plot_height = st.number_input("Plot height", value=float(saved_parameters.get("plot_height", 6.0)), step=0.5, key=f"emap_height_{selected_method}_{combo}", help="생성될 그래프의 높이를 설정합니다.")

        emap_payload = {
            "workspace": str(workspace),
            "method": selected_method,
            "combo": combo,
            "showCategory": showCategory,
            "database": database,
            "plot_width": plot_width,
            "plot_height": plot_height,
            "layout_type": "kk",
            "node_color_by": "p.adjust",
            "node_color_low": "#2C7FB8",
            "node_color_high": "#D95F5F",
            "size_category": 1.0,
            "color_edge": "#BEBEBE",
            "node_label_size": 4,
            "size_edge": 0.5,
            "label_format": 25
        }

        # ----------------- 신규 옵션 및 토글 제어 -----------------
        st.markdown("##### 🎨 Advanced Layout & Style Options (Custom)")
        
        # 고급 디자인 커스텀 여부를 제어하는 토글 버튼
        use_custom_style = st.toggle(
            "Enable Advanced Layout & Style Customization", 
            value=bool(saved_parameters),
            key=f"emap_use_custom_style_{selected_method}_{combo}",
            help="이 스위치를 켜면 하단의 상세 레이아웃 및 디자인 인자가 API로 함께 전송됩니다. 끄면 백엔드의 기본값(Default) 설정을 따릅니다."
        )

        if use_custom_style:
            with st.container(border=True):
                # 1. 레이아웃 및 기준 설정
                c_lay1, c_lay2 = st.columns(2)
                with c_lay1:
                    layout_options = ["nicely", "kk", "fr", "circle"]
                    layout_type = st.selectbox("Layout Type", layout_options, index=layout_options.index(saved_parameters.get("layout_type", "kk")) if saved_parameters.get("layout_type", "kk") in layout_options else 1, key=f"emap_layout_type_{selected_method}_{combo}", help="네트워크 그래프의 노드 배치 알고리즘을 선택합니다.")
                with c_lay2:
                    node_color_options = ["p.adjust", "pvalue", "qvalue"]
                    node_color_by = st.selectbox("Node Color By", node_color_options, index=node_color_options.index(saved_parameters.get("node_color_by", "p.adjust")) if saved_parameters.get("node_color_by", "p.adjust") in node_color_options else 0, key=f"emap_node_color_by_{selected_method}_{combo}", help="노드 색상 매핑의 기준이 될 통계 지표를 선택합니다.")

                # 2. 노드 그라데이션 색상 설정
                st.markdown("**Node Gradient Color Customization**")
                c_low, c_high = st.columns(2)
                with c_low:
                    node_color_low = st.color_picker("Color (Low Value / Significant)", value=saved_parameters.get("node_color_low", "#2C7FB8"), key=f"emap_node_color_low_{selected_method}_{combo}", help="지표 지수가 낮아 유의미한 상태의 노드 색상을 설정합니다.")
                with c_high:
                    node_color_high = st.color_picker("Color (High Value)", value=saved_parameters.get("node_color_high", "#D95F5F"), key=f"emap_node_color_high_{selected_method}_{combo}", help="지표 지수가 높은 상태의 노드 색상을 설정합니다.")

                # 3. 크기 가중치 및 포맷 설정
                st.markdown("**Size & Label Customization**")
                c_sz1, c_sz2 = st.columns(2)
                with c_sz1:
                    size_category = st.number_input("Category Node Size", value=float(saved_parameters.get("size_category", 1.0)), step=0.1, format="%.1f", key=f"emap_size_category_{selected_method}_{combo}", help="Pathway 카테고리 노드의 기본 크기 배율을 지정합니다.")
                    color_edge = st.color_picker("Edge Color", value=saved_parameters.get("color_edge", "#BEBEBE"), key=f"emap_color_edge_{selected_method}_{combo}", help="노드 간 연결선(Edge)의 네트워크 기본 색상을 설정합니다.")
                    node_label_size = st.number_input("Node Label Font Size", value=int(saved_parameters.get("node_label_size", 4)), step=1, key=f"emap_node_label_size_{selected_method}_{combo}", help="노드 텍스트 레이블의 폰트 크기를 지정합니다.")
                with c_sz2:
                    size_edge = st.number_input("Edge Thickness", value=float(saved_parameters.get("size_edge", 0.5)), step=0.1, format="%.1f", key=f"emap_size_edge_{selected_method}_{combo}", help="노드 간 연결선(Edge)의 두께 배율을 설정합니다.")
                    label_format = st.number_input("Label Wrap Width (format)", value=int(saved_parameters.get("label_format", 25)), step=1, key=f"emap_label_format_{selected_method}_{combo}", help="텍스트 레이블이 너무 길 때 줄바꿈(wrap)할 글자 수 기준입니다.")

            # 토글이 ON 상태일 때만 페이로드 딕셔너리에 확장 파라미터 주입
            emap_payload.update({
                "layout_type": layout_type,
                "node_color_by": node_color_by,
                "node_color_low": node_color_low,
                "node_color_high": node_color_high,
                "size_category": size_category,
                "color_edge": color_edge,
                "size_edge": size_edge,
                "node_label_size": node_label_size,
                "label_format": label_format,
            })

        # 세션 상태에 최종 데이터 저장
        if st.button("💾 Save Configuration", key="save_emap_configuration", use_container_width=True):
            st.session_state["emap_params"] = emap_payload
            st.success("Configuration saved.")

    # ----------------- Run -----------------
    with run_tab:
        if "emap_params" in st.session_state:
            payload = st.session_state["emap_params"]
            run_database = payload["database"]
            if st.button(f"🚀 Run {run_database} Emap Plot"):

                with st.spinner("Running Emap Plot via FastAPI..."):
                    try:
                        response = requests.post(FASTAPI_EMAP, json=payload, timeout=300)
                        
                        if response.status_code == 200:
                            output_dir = workspace / "csv-files" / "output" / selected_method / "deg" / combo / "emapplot"
                            if output_dir.exists():
                                shutil.rmtree(output_dir)
                            extract_result_archive(response, output_dir)

                            st.success("📦 Emap Plot results downloaded and unzipped successfully!")

                        else:
                            st.error(f"❌ Server error: {response.text}")
                    except (requests.exceptions.RequestException, ValueError, shutil.ReadError) as e:
                        st.error(f"Connection failed: {e}")
        else:
            st.info("Please complete DEG filtering first before running Emap Plot.")

    # ----------------- Result -----------------
    with result_tab:
        result_config = st.session_state.get("emap_params", {})
        result_database = result_config.get("database", "GO")
        output_dir = workspace / "csv-files" / "output" / selected_method / "deg" / combo / "emapplot"
        for label, prefix_suffix in get_analysis_targets(result_database):
            st.markdown(f"### {combo} - {label}")
            file_prefix = f"{selected_method}_{combo}_{prefix_suffix}"
            plot_file = output_dir / f"{file_prefix}_emapplot.svg"
            if plot_file.exists():
                st.image(str(plot_file), width=750)
            else:
                st.warning(f"No Emap plot found for {combo}")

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
                / "emapplot"
            )

            download_database = st.session_state.get(
                "emap_params", {}
            ).get("database", "GO")
            database_marker = (
                "_Reactome_" if download_database == "Reactome" else "_GO_"
            )
            plot_files = (
                list(output_dir.glob(f"*{database_marker}*emapplot.svg"))
                if output_dir.exists()
                else []
            )

            if plot_files:
                with tempfile.TemporaryDirectory() as tmpdir:
                    tmpdir = Path(tmpdir)

                    dst = tmpdir / f"{combo}_{download_database}_emapplot"
                    dst.mkdir(parents=True, exist_ok=True)
                    for plot_file in plot_files:
                        shutil.copy2(plot_file, dst / plot_file.name)

                    zip_path = shutil.make_archive(
                        str(tmpdir / f"EmapPlot_{download_database}_{combo}"),
                        "zip",
                        tmpdir
                    )

                    with open(zip_path, "rb") as f:
                        st.download_button(
                            label=f"⬇️ Download {download_database} Emap Plot Results (ZIP)",
                            data=f,
                            file_name=f"EmapPlot_{download_database}_{combo}.zip",
                            mime="application/zip",
                        )
            else:
                st.info("No Emap plot results available for download.")
        else:
            st.info("Select a method and DEG / comparison result first.")
