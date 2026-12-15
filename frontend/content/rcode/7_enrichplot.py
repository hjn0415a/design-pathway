import os
import streamlit as st
import pandas as pd
import requests
import shutil
import tempfile
from pathlib import Path

from src.common.common import page_setup
from src.common.analysis_parameters import load_parameters

# 기본 설정
params = page_setup()
st.title("🧬 Functional Enrichment Analysis")

FASTAPI_ENRICH = os.getenv("FASTAPI_ENRICH", "http://design-pathway-backend:8000/api/enrichplot")


def get_analysis_targets(database):
    if database == "Reactome":
        return [("Reactome", "Reactome", "Reactome")]
    return [
        ("BP", "BP", "GO_BP"),
        ("CC", "CC", "GO_CC"),
        ("MF", "MF", "GO_MF"),
    ]


def extract_result_archive(response: requests.Response, output_dir: Path) -> None:
    """Extract a backend result ZIP and verify its enrichment artifacts."""
    output_dir.mkdir(parents=True, exist_ok=True)
    archive_path = output_dir / "result.zip"
    archive_path.write_bytes(response.content)
    try:
        shutil.unpack_archive(str(archive_path), extract_dir=str(output_dir))
    finally:
        archive_path.unlink(missing_ok=True)
    if (
        not any(output_dir.rglob("*_enrichResult.rds"))
        or not any(output_dir.glob("*/*/enrichment_analysis/parameters.json"))
    ):
        raise ValueError(
            "Result archive did not include the enrichment results and parameters.json."
        )



# ----------------- 메인 탭 -----------------
main_tabs = st.tabs(["🧬 Enrichment Analysis"])
enrich_tab = main_tabs[0]

with enrich_tab:
    sub_tabs = st.tabs(["⚙️ Configure", "🧬 Run Analysis", "📊 Result", "⬇️ Download"])
    configure_tab, run_tab, result_tab, download_tab = sub_tabs

    # ----------------- Configure -----------------
    with configure_tab:
              # analysis_info.csv 경로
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
            st.warning("분석 방법을 찾을 수 없습니다. statistical analysis 분석을 먼저 실행해주세요. (analysis_info.csv 파일이 존재하지 않습니다.)")
            st.stop()

        if method_options:
            def format_func(option):
                if option == "LRT":
                    return "All groups"
                if option.startswith("wald_"):
                    return f"Two groups: {option.replace('wald_', '').replace('_', ' ')}"
                return option
            selected_method = st.selectbox("분석 방법 선택", method_options, format_func=format_func, help="분석에 사용할 통계적 방법(two groups or more groups)을 선택합니다. 또는 업로드한 csv 파일명을 기준으로 선택합니다.")
            parameters_files = list(
                (
                    Path(st.session_state.workspace_analysis)
                    / "csv-files" / "output" / selected_method / "deg"
                ).glob("*/*/enrichment_analysis/parameters.json")
            )
            parameters_path = (
                max(parameters_files, key=lambda path: path.stat().st_mtime_ns)
                if parameters_files else None
            )
            saved_parameters = (
                load_parameters(parameters_path) if parameters_path else {}
            )
        else:
            # 💡 옵션 배열이 비어있어도 이후 코드가 진행되면 안 되므로 여기서도 중단합니다.
            st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요.")
            st.stop()

        st.markdown("#### Enrichment Analysis Parameters")
        database_options = ["GO", "Reactome"]
        database = st.selectbox(
            "Database",
            database_options,
            index=database_options.index(saved_parameters.get("database", "GO")) if saved_parameters.get("database", "GO") in database_options else 0,
            key=f"enrich_database_{selected_method}",
            help="Select Gene Ontology or Reactome pathway enrichment.",
        )
        pvalueCutoff = st.number_input("P-value cutoff", value=float(saved_parameters.get("pvalueCutoff", 0.9)), step=0.01, format="%.3f", key=f"enrich_pvalue_{selected_method}", help="유의미한 경로를 결정하기 위한 p-value 컷오프 값을 설정합니다.")
        org_options = (
            ["org.Hs.eg.db", "org.Mm.eg.db"]
            if database == "Reactome"
            else ["org.Hs.eg.db", "org.Mm.eg.db", "org.At.tair.db", "org.Gg.eg.db", "org.Ss.eg.db", "Ppatens", "Ccamphora", "Sthermophilus_ASCC1275", "Paralichthys_olivaceus"]
        )
        org_db = st.selectbox("OrgDb", org_options, index=org_options.index(saved_parameters.get("org_db", "org.Hs.eg.db")) if saved_parameters.get("org_db", "org.Hs.eg.db") in org_options else 0, key=f"enrich_orgdb_{selected_method}", format_func=lambda value: ({"Sthermophilus_ASCC1275": "Streptococcus thermophilus ASCC1275", "Paralichthys_olivaceus": "Olive flounder (Paralichthys olivaceus)"}.get(value, value)), help="분석 대상 생물종의 데이터베이스를 선택합니다. 광어는 NCBI GeneID를 사용합니다.")
        if database == "Reactome":
            st.caption("Reactome analysis is currently available for human and mouse.")
        symbol_options = [True, False]
        Symbol = st.selectbox("GeneID를 SYMBOL로 표기하고 싶을 때 TRUE로 설정해주세요. SYMBOL이 없는 ID의 경우에는 정보가 손실될 수 있습니다", symbol_options, index=symbol_options.index(bool(saved_parameters.get("Symbol", False))), key=f"enrich_symbol_{selected_method}")
        workspace = Path(st.session_state.workspace_analysis)
        enrich_payload = {
            "workspace": str(workspace),
            "method": selected_method,
            "pvalueCutoff": pvalueCutoff,
            "org_db": org_db,
            "database": database,
            "Symbol":Symbol
        }
        if st.button("💾 Save Configuration", key="save_enrichment_configuration", use_container_width=True):
            st.session_state["enrich_params"] = enrich_payload
            st.success("Configuration saved.")

    # ----------------- Run -----------------
    with run_tab:
        if "enrich_params" in st.session_state:
            payload = st.session_state["enrich_params"]
            selected_database = payload["database"]
            if st.button(f"🚀 Run {selected_database} Analysis"):

                with st.spinner(f"Running {selected_database} enrichment via FastAPI..."):
                    try:
                        response = requests.post(FASTAPI_ENRICH, json=payload, stream=False)

                        if response.status_code == 200:
                            run_method = payload["method"]
                            deg_dir = workspace / "csv-files" / "output" / run_method / "deg"
                            if deg_dir.exists():
                                shutil.rmtree(deg_dir)
                            extract_result_archive(response, deg_dir)

                            st.success(f"📦 {selected_database} analysis results downloaded and unzipped successfully!")

                        else:
                            st.error(f"❌ Server error: {response.text}")
                    except (requests.exceptions.RequestException, ValueError, shutil.ReadError) as e:
                        st.error(f"Connection failed: {e}")
        else:
            st.info("Please complete DEG filtering first before running enrichment.")

    # ----------------- Result -----------------
    with result_tab:
        analysis_config = st.session_state.get("enrich_params", {})
        result_method = analysis_config.get("method", selected_method)
        result_database = analysis_config.get("database", "GO")
        deg_dir = workspace / "csv-files" / "output" / result_method / "deg"
        combo_csv = deg_dir / "combo_names.csv"

        if not combo_csv.exists():
            st.info(f"No {result_database} analysis results available.")
        else:
            combos = pd.read_csv(combo_csv)["combo"].tolist()
            targets = get_analysis_targets(result_database)
            result_tabs = st.tabs([target[0] for target in targets])

            for result_tab_item, (label, directory, prefix_suffix) in zip(result_tabs, targets):
                with result_tab_item:
                    st.subheader(f"Database: {label}")

                    for combo in combos:
                        file_prefix = f"{result_method}_{combo}_{prefix_suffix}"
                        result_file = (
                            deg_dir
                            / combo
                            / directory
                            / f"{file_prefix}_result.csv"
                        )

                        st.markdown(f"### {combo}")
                        if result_file.exists():
                            try:
                                result_df = pd.read_csv(result_file)
                                st.markdown(f"**Rows: {len(result_df)}**")
                                st.dataframe(
                                    result_df,
                                    use_container_width=True,
                                    height=350,
                                )
                            except Exception as e:
                                st.error(f"Failed to read table for {combo}: {e}")
                        else:
                            st.info(f"No {label} analysis result table available.")


    # ----------------- Download -----------------
    with download_tab:
        analysis_config = st.session_state.get("enrich_params", {})
        download_method = analysis_config.get("method", selected_method)
        download_database = analysis_config.get("database", "GO")
        deg_dir = workspace / "csv-files" / "output" / download_method / "deg"
        combo_csv = deg_dir / "combo_names.csv"

        if combo_csv.exists():
            combos = pd.read_csv(combo_csv)["combo"].tolist()

            if combos:
                with tempfile.TemporaryDirectory() as tmpdir:
                    tmpdir = Path(tmpdir)
                    files_dir = tmpdir / f"{download_database}_Analysis_Results"
                    files_dir.mkdir(parents=True, exist_ok=True)
                    copied_combo_count = 0

                    for combo in combos:
                        source_dir = deg_dir / combo
                        target_dir = files_dir / combo

                        if source_dir.is_dir():
                            shutil.copytree(source_dir, target_dir)
                            copied_combo_count += 1

                    if copied_combo_count > 0:
                        zip_path = shutil.make_archive(
                            str(tmpdir / f"{download_database}_Enrichment_Results"),
                            "zip",
                            files_dir,
                        )
                        zip_data = Path(zip_path).read_bytes()

                        st.download_button(
                            label=f"⬇️ Download {download_database} Enrichment Results (ZIP)",
                            data=zip_data,
                            file_name=f"{download_database}_Enrichment_Results.zip",
                            mime="application/zip"
                        )
                    else:
                        st.info(
                            "No combo result directories are available for download."
                        )
            else:
                st.info("No combo results found.")
        else:
            st.info("No enrichment results available for download.")
