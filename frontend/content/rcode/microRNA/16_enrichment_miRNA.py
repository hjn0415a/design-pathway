import os
import re
import shutil
import tempfile
from pathlib import Path

import pandas as pd
import requests
import streamlit as st

from src.common.common import page_setup


# 기본 설정
params = page_setup()
st.title("🧬 GO Enrichment Analysis")

FASTAPI_ENRICH = os.getenv(
    "FASTAPI_ENRICHPLOT_miRNA",
    "http://design-pathway-backend:8000/api/enrichplot-miRNA/",
)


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


def get_target_input_file(p: dict) -> Path:
    return (
        get_target_dir(p)
        / f"miRNA_target_{p['search_strategy']}.csv"
    )


def get_share_input_file(p: dict) -> Path:
    share_threshold = int(p.get("share_threshold", 2))

    return (
        get_target_dir(p)
        / f"miRNA_target_{p['search_strategy']}_share_{share_threshold}.csv"
    )


def get_enrich_root(p: dict) -> Path:
    target_dir = get_target_dir(p)
    strategy_folder = get_strategy_folder_name(p["search_strategy"])
    source_mode = p.get("source_mode", "target")

    if source_mode == "network":
        share_threshold = int(p.get("share_threshold", 2))
        return target_dir / f"{strategy_folder}_share_{share_threshold}"

    return target_dir / strategy_folder


def parse_share_threshold(file_path: Path) -> int | None:
    match = re.search(r"_share_(\d+)\.csv$", file_path.name)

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
            return combo_df["combo"].dropna().astype(str).tolist()

        return combo_df.iloc[:, 0].dropna().astype(str).tolist()

    except Exception:
        return []


# ----------------- 메인 탭 -----------------
main_tabs = st.tabs(["🧬 GO Enrichment"])
enrich_tab = main_tabs[0]

with enrich_tab:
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
        if "workspace" not in st.session_state:
            st.warning("⚠️ Workspace not initialized. Please go to Upload tab first.")
            st.stop()

        workspace = Path(st.session_state.workspace_analysis)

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
                "분석 방법을 찾을 수 없습니다. statistical analysis 분석을 먼저 실행해주세요. "
                "(analysis_info.csv 파일이 존재하지 않습니다.)"
            )
            st.stop()

        if method_options:
            def format_func(option):
                if option == "LRT":
                    return "All groups"
                if option.startswith("wald_"):
                    return f"Two groups: {option.replace('wald_', '').replace('_', ' ')}"
                return option

            selected_method = st.selectbox(
                "분석 방법 선택",
                method_options,
                format_func=format_func,
                help="분석에 사용할 통계적 방법을 선택합니다.",
            )
        else:
            st.warning("분석 방법을 찾을 수 없습니다. DEG 분석을 먼저 실행해주세요.")
            st.stop()

        deg_dir = (
            workspace
            / "csv-files"
            / "output"
            / selected_method
            / "deg-miRNA"
        )

        combo_options = load_combo_options(deg_dir)

        if combo_options:
            combo_select = st.selectbox(
                "조합(Combo) 선택",
                combo_options,
                help="Enrichment 분석을 수행할 DEG 필터링 조건 조합을 선택합니다.",
            )
        else:
            st.warning(
                "선택한 조건에 매칭되는 DEG miRNA combo_names.csv를 찾을 수 없습니다. "
                "DEG miRNA filtering 단계를 먼저 완료해주세요."
            )
            st.stop()

        search_strategy = st.selectbox(
            "Target Search Strategy 선택",
            [
                "validated_only",
                "predicted_only",
                "validated_predicted",
                "validated_first_missing_predicted",
            ],
            index=0,
            help="GO enrichment에 사용할 miRNA target 파일 종류를 결정합니다.",
        )

        st.markdown("### 🧬 Enrichment 입력 데이터 선택")

        source_mode_label = st.radio(
            "GO Enrichment에 사용할 입력 데이터를 선택하세요",
            [
                "Target result",
                "Shared Target Filtering",
            ],
            index=0,
            horizontal=True,
            help=(
                "Target result: miRNA_target_*.csv 전체 target gene 기반 분석. "
                "Shared Target Filtering: miRNA_target_*_share_{threshold}.csv 기반 분석."
            ),
        )

        source_mode = (
            "network"
            if source_mode_label == "Shared Target Filtering"
            else "target"
        )

        target_dir = (
            workspace
            / "csv-files"
            / "output"
            / selected_method
            / "deg-miRNA"
            / combo_select
            / "target"
        )

        share_threshold = 2

        if source_mode == "target":
            target_input_file = (
                target_dir
                / f"miRNA_target_{search_strategy}.csv"
            )

            if not target_input_file.exists():
                st.warning(
                    "Target 입력 파일이 없습니다. "
                    f"먼저 ID Conversion & Target Prediction을 실행해주세요: {target_input_file}"
                )
                st.stop()

        else:
            share_pattern = f"miRNA_target_{search_strategy}_share_*.csv"
            share_files = sorted(target_dir.glob(share_pattern))

            threshold_options = []

            for file_path in share_files:
                threshold_value = parse_share_threshold(file_path)

                if threshold_value is not None:
                    threshold_options.append(
                        {
                            "threshold": threshold_value,
                            "file": file_path,
                        }
                    )

            threshold_options = sorted(
                threshold_options,
                key=lambda x: x["threshold"],
            )

            if not threshold_options:
                st.warning(
                    "Shared Target Filtering 입력 파일을 찾지 못했습니다. "
                    f"먼저 Shared Target Filtering을 실행해서 `{share_pattern}` 파일을 생성해주세요."
                )
                st.stop()

            threshold_values = [
                item["threshold"]
                for item in threshold_options
            ]

            default_threshold = st.session_state.get(
                "network_config",
                {},
            ).get("threshold", threshold_values[0])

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
                help="Shared Target Filtering에서 사용한 shared target threshold 값을 선택합니다.",
            )

            selected_share_file = (
                target_dir
                / f"miRNA_target_{search_strategy}_share_{share_threshold}.csv"
            )



        st.divider()
        st.markdown("### 📊 GO Enrichment 옵션 설정")

        showCategory = st.number_input(
            "Number of categories to show",
            value=10,
            step=1,
            help="시각화할 상위 N개의 pathway 개수",
        )

        pvalueCutoff = st.number_input(
            "P-value cutoff",
            value=0.05,
            step=0.01,
            format="%.3f",
            help="유의성 임계값",
        )

        org_db = st.selectbox(
            "OrgDb",
            [
                "org.Hs.eg.db",
                "org.Mm.eg.db",
                "org.Cf.eg.db",
                "org.At.tair.db",
                "org.Gg.eg.db",
                "org.Ss.eg.db",
            ],
            index=0,
        )

        plot_width = st.number_input(
            "Plot width",
            value=8.0,
            step=0.5,
        )

        plot_height = st.number_input(
            "Plot height",
            value=6.0,
            step=0.5,
        )

        st.session_state["enrich_miRNA_params"] = {
            "workspace": str(workspace),
            "method": selected_method,
            "combo_select": combo_select,
            "search_strategy": search_strategy,
            "showCategory": int(showCategory),
            "pvalueCutoff": float(pvalueCutoff),
            "org_db": org_db,
            "plot_width": float(plot_width),
            "plot_height": float(plot_height),
            "source_mode": source_mode,
            "share_threshold": int(share_threshold),
        }

    # ----------------- Run -----------------
    with run_tab:
        if "enrich_miRNA_params" in st.session_state:
            p = st.session_state["enrich_miRNA_params"]

            enrich_target_root = get_enrich_root(p)

            input_file = (
                get_share_input_file(p)
                if p.get("source_mode", "target") == "network"
                else get_target_input_file(p)
            )

            st.info(
                f"🧬 **현재 분석 대상을 확인하세요**\n"
                f"* Method: {p['method']}\n"
                f"* Combo: {p['combo_select']}\n"
                f"* Strategy: {p['search_strategy']}\n"
                f"* Source: {p.get('source_mode', 'target')}\n"
                f"* Input file: `{input_file.name}`\n"
                f"* Output root: `{enrich_target_root}`"
            )

            if st.button("🚀 Run GO Enrichment"):
                with st.spinner("Running GO Enrichment via FastAPI..."):
                    try:
                        response = requests.post(
                            FASTAPI_ENRICH,
                            json=p,
                            stream=False,
                        )

                        if response.status_code == 200:
                            if enrich_target_root.exists():
                                shutil.rmtree(enrich_target_root)

                            enrich_target_root.mkdir(
                                parents=True,
                                exist_ok=True,
                            )

                            download_path = enrich_target_root / "enrich_temp.zip"
                            download_path.write_bytes(response.content)

                            shutil.unpack_archive(
                                str(download_path),
                                extract_dir=str(enrich_target_root),
                            )

                            if download_path.exists():
                                download_path.unlink()

                            st.success(
                                "📦 GO Enrichment 완료 및 결과 압축 해제가 성공적으로 끝났습니다!"
                            )

                        else:
                            st.error(f"❌ Server error: {response.text}")

                    except requests.exceptions.RequestException as e:
                        st.error(f"Connection failed: {e}")

        else:
            st.info("Configure 탭에서 설정을 먼저 완료해주세요.")

    # ----------------- Result -----------------
    with result_tab:
        if "enrich_miRNA_params" in st.session_state:
            p = st.session_state["enrich_miRNA_params"]
            enrich_target_root = get_enrich_root(p)

            if enrich_target_root.exists():
                st.markdown(
                    f"### 📊 GO Enrichment 시각화 및 결과 테이블 "
                    f"(`{p['combo_select']}` / `{p['search_strategy']}` / "
                    f"`{p.get('source_mode', 'target')}`)"
                )

                ontology_tabs = st.tabs(
                    [
                        "BP (Biological Process)",
                        "CC (Cellular Component)",
                        "MF (Molecular Function)",
                    ]
                )

                for ont_tab, ont in zip(
                    ontology_tabs,
                    [
                        "BP",
                        "CC",
                        "MF",
                    ],
                ):
                    with ont_tab:
                        ont_dir = enrich_target_root / ont
                        result_file = ont_dir / f"GO_{ont}_result.csv"
                        plot_file = ont_dir / f"GO_{ont}_dotplot.svg"
                        no_result_file = ont_dir / f"GO_{ont}_no_result.csv"

                        if no_result_file.exists():
                            st.info(
                                f"ℹ️ 이 온톨로지({ont})에는 유의미한 GO Term 분석 결과가 존재하지 않습니다."
                            )
                            continue

                        col1, col2 = st.columns(
                            [
                                1,
                                1,
                            ],
                            gap="medium",
                        )

                        with col1:
                            st.markdown("#### 🟢 Enrichment Dotplot")

                            if plot_file.exists():
                                st.image(
                                    str(plot_file),
                                    use_container_width=True,
                                )
                            else:
                                st.caption("생성된 Dotplot 이미지 파일이 없습니다.")

                        with col2:
                            st.markdown("#### 📋 Result Table")

                            if result_file.exists():
                                try:
                                    df = pd.read_csv(result_file)
                                    st.markdown(f"**검색된 총 경로 수: {len(df)}**")
                                    st.dataframe(
                                        df,
                                        use_container_width=True,
                                        height=400,
                                    )
                                except Exception as e:
                                    st.error(f"테이블을 읽어오는 중 에러 발생: {e}")
                            else:
                                st.caption("결과 테이블 CSV 파일이 없습니다.")

            else:
                st.warning(
                    "⚠️ 분석 결과 디렉토리가 존재하지 않습니다. 먼저 Run 탭에서 분석을 구동해주세요."
                )

    # ----------------- Download -----------------
    with download_tab:
        if "enrich_miRNA_params" in st.session_state:
            p = st.session_state["enrich_miRNA_params"]
            enrich_target_root = get_enrich_root(p)

            if enrich_target_root.exists():
                with tempfile.TemporaryDirectory() as tmpdir:
                    source_label = p.get("source_mode", "target")

                    if source_label == "network":
                        source_label = f"shared_target_filtering_{p.get('share_threshold', 2)}"

                    download_bundle_dir = Path(tmpdir) / (
                        f"GO_Enrich_miRNA_"
                        f"{p['method']}_"
                        f"{source_label}_"
                        f"{p['combo_select']}_"
                        f"{get_strategy_folder_name(p['search_strategy'])}"
                    )

                    shutil.copytree(
                        enrich_target_root,
                        download_bundle_dir,
                    )

                    zip_path = shutil.make_archive(
                        str(Path(tmpdir) / "GO_Enrichment_Results"),
                        "zip",
                        root_dir=tmpdir,
                        base_dir=download_bundle_dir.name,
                    )

                    with open(zip_path, "rb") as f:
                        bytes_data = f.read()

                    st.download_button(
                        label="⬇️ Download GO Enrichment Results (ZIP)",
                        data=bytes_data,
                        file_name=(
                            f"GO_Enrich_miRNA_"
                            f"{p['method']}_"
                            f"{source_label}_"
                            f"{p['combo_select']}_"
                            f"{get_strategy_folder_name(p['search_strategy'])}.zip"
                        ),
                        mime="application/zip",
                    )

            else:
                st.info("다운로드할 수 있는 분석 결과가 없습니다.")
