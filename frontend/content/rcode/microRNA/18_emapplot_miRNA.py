import os
import re
import shutil
import tempfile
from pathlib import Path

import pandas as pd
import requests
import streamlit as st

from src.common.common import page_setup


# ----------------- 기본 설정 -----------------
params = page_setup()
st.title("🧬 GO Emap Plot Analysis")

FASTAPI_EMAP = os.getenv(
    "FASTAPI_EMAPPLOT_miRNA",
    os.getenv(
        "FASTAPI_EMAP",
        "http://design-pathway-backend:8000/api/emapplot-miRNA/",
    ),
)


# ----------------- Helper functions -----------------
def format_method(option: str) -> str:
    if option == "LRT":
        return "All groups"
    if option.startswith("wald_"):
        return f"Two groups: {option.replace('wald_', '').replace('_', ' ')}"
    return option


def get_strategy_folder_name(search_strategy: str) -> str:
    strategy_name = search_strategy

    if strategy_name == "validated_only":
        strategy_name = "validated"
    elif strategy_name == "predicted_only":
        strategy_name = "predicted"

    return strategy_name


def get_base_dir(p: dict) -> Path:
    return (
        Path(p["workspace"])
        / "csv-files"
        / "output"
        / p["method"]
        / "deg-miRNA"
        / p["combo_select"]
    )


def get_target_dir(p: dict) -> Path:
    return get_base_dir(p) / "target"


def get_enrich_root(p: dict) -> Path:
    target_dir = get_target_dir(p)
    strategy_folder = get_strategy_folder_name(p["search_strategy"])
    source_mode = p.get("source_mode", "target")

    if source_mode == "network":
        share_threshold = int(p.get("share_threshold", 2))
        return target_dir / f"{strategy_folder}_share_{share_threshold}"

    return target_dir / strategy_folder


def get_emap_output_dir(p: dict) -> Path:
    return get_enrich_root(p) / "emapplot"


def has_enrich_rds(enrich_root: Path) -> bool:
    for ont in ["BP", "CC", "MF"]:
        rds_file = enrich_root / ont / f"GO_{ont}_enrichResult.rds"
        if rds_file.exists():
            return True

    return False


def parse_share_threshold_from_folder(folder_name: str, strategy_folder: str) -> int | None:
    pattern = rf"^{re.escape(strategy_folder)}_share_(\d+)$"
    match = re.match(pattern, folder_name)

    if not match:
        return None

    return int(match.group(1))


def load_combo_options(deg_dir: Path) -> list[str]:
    combo_csv = deg_dir / "combo_names.csv"

    if not combo_csv.exists():
        return []

    try:
        combo_df = pd.read_csv(combo_csv)

        if "combo" in combo_df.columns:
            return combo_df["combo"].dropna().astype(str).str.strip().tolist()

        return combo_df.iloc[:, 0].dropna().astype(str).str.strip().tolist()

    except Exception:
        return []


def find_network_enrich_options(target_dir: Path, strategy_folder: str) -> list[dict]:
    options = []

    if not target_dir.exists():
        return options

    for folder in target_dir.iterdir():
        if not folder.is_dir():
            continue

        threshold = parse_share_threshold_from_folder(
            folder.name,
            strategy_folder,
        )

        if threshold is None:
            continue

        if has_enrich_rds(folder):
            options.append(
                {
                    "threshold": threshold,
                    "folder": folder,
                }
            )

    return sorted(options, key=lambda x: x["threshold"])


# ----------------- Workspace check -----------------
if "workspace" not in st.session_state:
    st.warning("⚠️ Workspace not initialized. Please go to Upload tab first.")
    st.stop()

workspace = Path(st.session_state.workspace_analysis)


# ----------------- 메인 탭 -----------------
main_tabs = st.tabs(["🧬 GO Emap Plot"])
emap_tab = main_tabs[0]

with emap_tab:
    sub_tabs = st.tabs(
        [
            "⚙️ Configure",
            "🚀 Run",
            "📊 Result",
            "⬇️ Download",
        ]
    )

    configure_tab, run_tab, result_tab, download_tab = sub_tabs

    # ----------------- Configure -----------------
    with configure_tab:
        analysis_info_path = (
            workspace
            / "csv-files"
            / "output"
            / "analysis_info.csv"
        )

        method_options = []

        if analysis_info_path.exists():
            try:
                info_df = pd.read_csv(analysis_info_path)

                if "analysis_type" in info_df.columns:
                    method_options = (
                        info_df["analysis_type"]
                        .dropna()
                        .unique()
                        .tolist()
                    )
                else:
                    st.warning("analysis_info.csv에 'analysis_type' 컬럼이 없습니다.")

            except Exception as e:
                st.warning(f"analysis_info.csv를 읽는 중 오류: {e}")

        else:
            st.warning(
                "분석 방법을 찾을 수 없습니다. Statistical Analysis를 먼저 실행해주세요. "
                "(analysis_info.csv 파일이 존재하지 않습니다.)"
            )
            st.stop()

        if not method_options:
            st.warning("분석 방법을 찾을 수 없습니다. DEG 분석을 먼저 실행해주세요.")
            st.stop()

        st.info(
            "GO Enrichment 결과가 생성된 조건만 EmapPlot 분석이 가능합니다. "
            "GO Enrichment를 아직 실행하지 않았다면 먼저 분석을 진행해주세요."
        )

        selected_method = st.selectbox(
            "분석 방법 선택",
            method_options,
            format_func=format_method,
            help="EmapPlot을 생성할 GO Enrichment 결과의 통계 분석 방법을 선택합니다.",
        )

        deg_dir = (
            workspace
            / "csv-files"
            / "output"
            / selected_method
            / "deg-miRNA"
        )

        with st.container(border=True):
            st.markdown("##### 🎯 Enrichment Result Selection")

            combo_options = load_combo_options(deg_dir)

            if not combo_options:
                st.warning(
                    f"combo_names.csv 파일을 찾지 못했거나 combo 목록이 비어 있습니다: "
                    f"{deg_dir / 'combo_names.csv'}"
                )
                st.stop()

            combo_select = st.selectbox(
                "Select Combo",
                options=combo_options,
                help="EmapPlot을 생성할 DEG miRNA combo 조건을 선택합니다.",
            )

            search_strategy = st.selectbox(
                "Select Search Strategy",
                options=[
                    "validated_only",
                    "predicted_only",
                    "validated_predicted",
                    "validated_first_missing_predicted",
                ],
                index=0,
                help="EmapPlot을 생성할 target strategy를 선택합니다.",
            )

        st.markdown("##### 🧬 EmapPlot Source Selection")

        source_mode_label = st.radio(
            "EmapPlot에 사용할 GO Enrichment 결과를 선택하세요",
            [
                "Target result",
                "Shared Target Filtering",
            ],
            index=0,
            horizontal=True,
            help=(
                "Target result: target/validated 또는 target/predicted 기반 GO enrichment 결과. "
                "Shared Target Filtering: target/validated_share_2 같은 shared target 기반 GO enrichment 결과."
            ),
        )

        source_mode = (
            "network"
            if source_mode_label == "Shared Target Filtering"
            else "target"
        )

        strategy_folder = get_strategy_folder_name(search_strategy)

        temp_p = {
            "workspace": str(workspace),
            "method": selected_method,
            "combo_select": combo_select,
            "search_strategy": search_strategy,
            "source_mode": source_mode,
            "share_threshold": 2,
        }

        target_dir = get_target_dir(temp_p)
        share_threshold = 2

        if source_mode == "target":
            enrich_root = get_enrich_root(temp_p)

            if not enrich_root.exists():
                st.warning(
                    "Target 기반 GO Enrichment 결과 폴더가 없습니다. "
                    f"먼저 GO Enrichment를 실행해주세요: {enrich_root}"
                )
                st.stop()

            if not has_enrich_rds(enrich_root):
                st.warning(
                    "선택한 Target 기반 GO Enrichment 결과에 emapplot용 RDS 파일이 없습니다. "
                    f"확인 경로: {enrich_root}"
                )
                st.stop()
            st.caption(f"입력 GO Enrichment 결과 폴더: `{enrich_root}`")


        else:
            network_options = find_network_enrich_options(
                target_dir,
                strategy_folder,
            )

            if not network_options:
                st.warning(
                    "Shared Target Filtering 기반 GO Enrichment 결과를 찾지 못했습니다. "
                    "먼저 GO Enrichment에서 Shared Target Filtering 모드로 분석을 실행해주세요. "
                    f"확인 경로: {target_dir}/{strategy_folder}_share_*"
                )
                st.stop()

            threshold_values = [
                item["threshold"]
                for item in network_options
            ]

            default_threshold = (
                st.session_state
                .get("network_config", {})
                .get("threshold", threshold_values[0])
            )

            default_index = (
                threshold_values.index(default_threshold)
                if default_threshold in threshold_values
                else 0
            )

            share_threshold = st.selectbox(
                "Shared target threshold 선택",
                threshold_values,
                index=default_index,
                format_func=lambda x: f"share_{x}",
                help="Shared Target Filtering GO Enrichment 결과의 threshold 값을 선택합니다.",
            )

            temp_p["share_threshold"] = int(share_threshold)
            enrich_root = get_enrich_root(temp_p)

        st.markdown("##### ⚙️ EmapPlot Basic Options")

        showCategory = st.number_input(
            "Number of categories to show",
            value=5,
            min_value=1,
            step=1,
            help="시각화할 상위 카테고리의 개수를 설정합니다.",
        )

        plot_width = st.number_input(
            "Plot width",
            value=8.0,
            step=0.5,
            help="생성될 그래프의 너비를 설정합니다.",
        )

        plot_height = st.number_input(
            "Plot height",
            value=6.0,
            step=0.5,
            help="생성될 그래프의 높이를 설정합니다.",
        )

        emap_payload = {
            "workspace": str(workspace),
            "method": selected_method,
            "combo_select": combo_select,
            "search_strategy": search_strategy,
            "source_mode": source_mode,
            "share_threshold": int(share_threshold),
            "show_n": int(showCategory),
            "width": float(plot_width),
            "height": float(plot_height),
            "min_edge": 0.2,
            "layout_type": "kk",
            "node_color_by": "p.adjust",
            "node_color_low": "#2C7FB8",
            "node_color_high": "#D95F5F",
            "size_category": 1.0,
            "color_edge": "#BEBEBE",
            "node_label_size": 4,
            "size_edge": 0.5,
            "label_format": 25,
        }

        st.markdown("##### 🎨 Advanced Layout & Style Options")

        use_custom_style = st.toggle(
            "Enable Advanced Layout & Style Customization",
            value=False,
            help="상세 디자인 인자를 수동으로 조절하여 API로 전송합니다.",
        )

        if use_custom_style:
            with st.container(border=True):
                c_lay1, c_lay2 = st.columns(2)

                with c_lay1:
                    layout_type = st.selectbox(
                        "Layout Type",
                        [
                            "nicely",
                            "kk",
                            "fr",
                            "circle",
                        ],
                        index=1,
                        help="네트워크 그래프의 노드 배치 알고리즘을 선택합니다.",
                    )

                with c_lay2:
                    node_color_by = st.selectbox(
                        "Node Color By",
                        [
                            "p.adjust",
                            "pvalue",
                            "qvalue",
                        ],
                        index=0,
                        help="노드 색상 매핑의 기준이 될 통계 지표를 선택합니다.",
                    )

                st.markdown("**Node Gradient Color Customization**")
                c_low, c_high = st.columns(2)

                with c_low:
                    node_color_low = st.color_picker(
                        "Color (Low Value / Significant)",
                        value="#2C7FB8",
                    )

                with c_high:
                    node_color_high = st.color_picker(
                        "Color (High Value)",
                        value="#D95F5F",
                    )

                st.markdown("**Size & Label Customization**")
                c_sz1, c_sz2 = st.columns(2)

                with c_sz1:
                    size_category = st.number_input(
                        "Category Node Size",
                        value=1.0,
                        step=0.1,
                        format="%.1f",
                    )
                    color_edge = st.color_picker(
                        "Edge Color",
                        value="#BEBEBE",
                    )
                    node_label_size = st.number_input(
                        "Node Label Font Size",
                        value=4,
                        step=1,
                    )

                with c_sz2:
                    size_edge = st.number_input(
                        "Edge Thickness",
                        value=0.5,
                        step=0.1,
                        format="%.1f",
                    )
                    label_format = st.number_input(
                        "Label Wrap Width (format)",
                        value=25,
                        step=1,
                    )
                    min_edge = st.number_input(
                        "Minimum Edge Similarity",
                        value=0.2,
                        step=0.05,
                        format="%.2f",
                        help="emapplot edge를 표시할 최소 similarity 기준입니다.",
                    )

            emap_payload.update(
                {
                    "layout_type": layout_type,
                    "node_color_by": node_color_by,
                    "node_color_low": node_color_low,
                    "node_color_high": node_color_high,
                    "size_category": float(size_category),
                    "color_edge": color_edge,
                    "size_edge": float(size_edge),
                    "node_label_size": int(node_label_size),
                    "label_format": int(label_format),
                    "min_edge": float(min_edge),
                }
            )

        if st.button("Save Configure", key="save_emap_config"):
            st.session_state["emap_params_miRNA"] = emap_payload
            st.success("EmapPlot configuration saved.")

    # ----------------- Run -----------------
    with run_tab:
        if "emap_params_miRNA" not in st.session_state:
            st.info("Configure 탭에서 설정을 먼저 완료해주세요.")

        else:
            payload = st.session_state["emap_params_miRNA"]
            output_dir = get_emap_output_dir(payload)
            enrich_root = get_enrich_root(payload)

            st.info(
                f"🧬 **현재 EmapPlot 분석 대상**\n"
                f"* Method: {payload['method']}\n"
                f"* Combo: {payload['combo_select']}\n"
                f"* Strategy: {payload['search_strategy']}\n"
                f"* Source: {payload.get('source_mode', 'target')}\n"
                f"* Share threshold: {payload.get('share_threshold', 2)}\n"
                f"* Enrichment root: `{enrich_root}`\n"
                f"* Output dir: `{output_dir}`"
            )

            if st.button("🚀 Run GO Emap Plot"):
                with st.spinner("Running Emap Plot via FastAPI..."):
                    try:
                        response = requests.post(
                            FASTAPI_EMAP,
                            json=payload,
                            timeout=300,
                        )

                        if response.status_code == 200:
                            if output_dir.exists():
                                shutil.rmtree(output_dir)

                            output_dir.mkdir(
                                parents=True,
                                exist_ok=True,
                            )

                            download_path = output_dir / "emapplot.zip"
                            download_path.write_bytes(response.content)

                            shutil.unpack_archive(
                                str(download_path),
                                extract_dir=str(output_dir),
                            )

                            if download_path.exists():
                                download_path.unlink()

                            st.session_state["emap_output_dir_miRNA"] = str(output_dir)

                            st.success(
                                "📦 Emap Plot results downloaded and unzipped successfully!"
                            )

                        else:
                            st.error(f"❌ Server error: {response.text}")

                    except requests.exceptions.RequestException as e:
                        st.error(f"Connection failed: {e}")

    # ----------------- Result -----------------
    with result_tab:
        if "emap_params_miRNA" not in st.session_state:
            st.info("Configure 탭에서 설정을 먼저 완료해주세요.")

        else:
            payload = st.session_state["emap_params_miRNA"]
            output_dir = get_emap_output_dir(payload)

            st.markdown(
                f"#### 📊 EmapPlot Result: "
                f"`{payload['combo_select']}` / "
                f"`{payload['search_strategy']}` / "
                f"`{payload.get('source_mode', 'target')}`"
            )

            if not output_dir.exists():
                st.warning(
                    "EmapPlot 결과 폴더가 없습니다. 먼저 Run 탭에서 분석을 실행해주세요."
                )

            else:
                for ont in ["BP", "CC", "MF"]:
                    st.markdown(f"### GO - {ont}")

                    plot_file = output_dir / f"GO_{ont}_emapplot.svg"

                    if plot_file.exists():
                        st.image(
                            str(plot_file),
                            width=750,
                        )
                    else:
                        st.warning(
                            f"No emap plot found for GO_{ont}."
                        )

    # ----------------- Download -----------------
    with download_tab:
        if "emap_params_miRNA" not in st.session_state:
            st.info("Configure 탭에서 설정을 먼저 완료해주세요.")

        else:
            payload = st.session_state["emap_params_miRNA"]
            output_dir = get_emap_output_dir(payload)

            if output_dir.exists() and any(output_dir.iterdir()):
                with tempfile.TemporaryDirectory() as tmpdir:
                    tmpdir = Path(tmpdir)

                    source_label = payload.get("source_mode", "target")

                    if source_label == "network":
                        source_label = f"shared_target_filtering_{payload.get('share_threshold', 2)}"

                    dst = tmpdir / (
                        f"{payload['combo_select']}_"
                        f"{payload['search_strategy']}_"
                        f"{source_label}_emapplot"
                    )

                    shutil.copytree(
                        output_dir,
                        dst,
                    )

                    zip_path = shutil.make_archive(
                        str(tmpdir / "EmapPlot_miRNA_Results"),
                        "zip",
                        root_dir=str(tmpdir),
                        base_dir=dst.name,
                    )

                    with open(zip_path, "rb") as f:
                        bytes_data = f.read()

                    st.download_button(
                        label="⬇️ Download Emap Plot Results (ZIP)",
                        data=bytes_data,
                        file_name=(
                            f"EmapPlot_"
                            f"{payload['combo_select']}_"
                            f"{payload['search_strategy']}_"
                            f"{source_label}.zip"
                        ),
                        mime="application/zip",
                    )

            else:
                st.info(
                    "No Emap plot results available for download. Please run the analysis first."
                )
