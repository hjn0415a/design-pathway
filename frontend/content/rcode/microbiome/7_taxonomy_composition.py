import base64
import os
from pathlib import Path

import pandas as pd
import requests
import streamlit as st

from src.common.common import page_setup

params = page_setup()

st.markdown("## Taxonomy Composition")

FASTAPI_TAXONOMY_COMPOSITION = os.getenv(
    "FASTAPI_MICROBIOME_TAXONOMY_COMPOSITION",
    "http://design-pathway-backend:8000/api/microbiome-taxonomy-composition/",
)

metadata_dir = Path(st.session_state.workspace_analysis, "metadata")
composition_dir = Path(st.session_state.workspace_analysis, "taxonomy", "composition")

metadata_files = sorted(metadata_dir.glob("*.csv"))
if not metadata_files:
    st.info("metadata 파일이 없습니다. 먼저 microbiome file upload를 완료해주세요.")
    st.stop()

metadata = pd.read_csv(metadata_files[0], dtype=str)
if "SampleID" not in metadata.columns:
    metadata = metadata.rename(columns={metadata.columns[0]: "SampleID"})

group_candidates = [col for col in metadata.columns if col != "SampleID"]
if not group_candidates:
    st.warning("group으로 사용할 metadata 열이 없습니다.")
    st.stop()

tab1, tab2, tab3 = st.tabs(["Configure", "Run", "Result"])

with tab1:
    st.markdown("### Configure Taxonomy Composition")
    rank = st.selectbox("Taxonomy rank", ["Phylum", "Class", "Order", "Family", "Genus", "Species"])
    group_col = st.selectbox(
        "Group metadata column", group_candidates, key="taxonomy_composition_group_col"
    )
    top_n = st.number_input("Top N taxa", min_value=1, max_value=50, value=15, step=1)
    run_da = st.checkbox("MaAsLin2 통계 분석", value=True, key="taxonomy_composition_run_da")
    adjust_covariates = False
    covariates = []
    reference_group = None
    min_prevalence, min_abundance, fdr_threshold = 0.1, 0.0, 0.05
    config_error = None
    if run_da:
        adjust_covariates = st.checkbox("공변수 보정", key="taxonomy_composition_adjust_covariates")
        if adjust_covariates:
            covariates = st.multiselect(
                "Covariate metadata columns", group_candidates, key="taxonomy_composition_covariates"
            )
            if group_col in covariates:
                config_error = "비교 그룹으로 선택한 열은 공변수로 사용할 수 없습니다."
            elif not covariates:
                config_error = "공변수를 하나 이상 선택해주세요."
        group_levels = sorted(value for value in metadata[group_col].dropna().unique() if value.strip())
        if len(group_levels) < 2:
            config_error = "MaAsLin2 분석에는 두 개 이상의 그룹이 필요합니다."
        else:
            reference_group = st.selectbox("Reference group", group_levels)
        with st.expander("MaAsLin2 settings"):
            min_prevalence = st.slider("Minimum prevalence (%)", 0, 99, 10) / 100
            min_abundance = st.number_input(
                "Minimum relative abundance", min_value=0.0, max_value=1.0,
                value=0.0, step=0.001, format="%.4f",
            )
            fdr_threshold = st.number_input(
                "FDR threshold", min_value=0.001, max_value=1.0, value=0.05, step=0.01, format="%.3f"
            )
        if config_error:
            st.error(config_error)
    st.session_state["taxonomy_composition_config"] = {
        "rank": rank,
        "group_col": group_col,
        "top_n": top_n,
        "run_da": run_da,
        "adjust_covariates": adjust_covariates,
        "covariates": covariates,
        "reference_group": reference_group,
        "min_prevalence": min_prevalence,
        "min_abundance": min_abundance,
        "fdr_threshold": fdr_threshold,
    }

with tab2:
    st.markdown("### Run Taxonomy Composition")
    config = st.session_state["taxonomy_composition_config"]
    st.write(f"Taxonomy rank: `{config['rank']}`")
    st.write(f"Group column: `{config['group_col']}`")
    st.write(f"Top N taxa: `{config['top_n']}`")
    if config["run_da"]:
        st.write("Statistical method: `MaAsLin2 (LM / LOG / BH)`")
        st.write(f"Reference group: `{config['reference_group']}`")
        if config["adjust_covariates"]:
            st.write(f"Covariates: {', '.join(config['covariates'])}")

    if st.button(
        "🚀 Start Taxonomy Composition", key="run_taxonomy_composition",
        disabled=config_error is not None,
    ):
        with st.spinner("Taxonomy composition 실행 중..."):
            try:
                response = requests.post(
                    FASTAPI_TAXONOMY_COMPOSITION,
                    json={
                        "workspace": str(st.session_state.workspace_analysis),
                        **config,
                    },
                )

                if response.status_code == 200:
                    result = response.json()
                    composition_dir.mkdir(parents=True, exist_ok=True)

                    for file_key, filename in result["files"].items():
                        content = base64.b64decode(result["file_contents"][file_key])
                        (composition_dir / filename).write_bytes(content)

                    st.session_state["taxonomy_composition_completed"] = True
                    st.session_state["taxonomy_composition_files"] = result["files"]
                    st.success(f"서버 응답: {result['message']}")
                else:
                    st.error(f"❌ 서버 응답 에러: {response.status_code} - {response.text}")

            except Exception as e:
                st.error(f"❌ 에러 발생: {e}")

with tab3:
    if not st.session_state.get("taxonomy_composition_completed"):
        st.info("먼저 Run 탭에서 taxonomy composition을 완료해주세요.")
    else:
        files = st.session_state.get("taxonomy_composition_files", {})
        composition_tab, da_tab = st.tabs(["Composition", "Differential Abundance"])
        with composition_tab:
            for title, file_key in (
                ("Sample composition", "sample_plot"),
                ("Group composition", "group_plot"),
            ):
                image_path = composition_dir / files.get(file_key, "")
                st.markdown(f"### {title}")
                if image_path.is_file():
                    st.image(str(image_path))

            for title, file_key in (
                ("Sample composition table", "sample_csv"),
                ("Group composition table", "group_csv"),
            ):
                csv_path = composition_dir / files.get(file_key, "")
                if csv_path.is_file():
                    st.markdown(f"### {title}")
                    st.dataframe(pd.read_csv(csv_path))

        with da_tab:
            if "da_group_csv" not in files:
                st.info("MaAsLin2 통계 분석 결과가 없습니다.")
            else:
                settings_path = composition_dir / files["da_settings_csv"]
                if settings_path.is_file():
                    settings = pd.read_csv(settings_path, dtype={"reference_group": str})
                    summary = settings.iloc[0]
                    st.markdown("### MaAsLin2")
                    st.write(f"Reference group: `{summary['reference_group']}`")
                    counts = st.columns(3)
                    counts[0].metric("Samples", int(summary["n_samples"]))
                    counts[1].metric("Excluded samples", int(summary["n_excluded"]))
                    counts[2].metric("Significant associations", int(summary["n_significant"]))
                    with st.expander("Analysis settings"):
                        st.dataframe(settings)
                plot_path = composition_dir / files["da_plot"]
                if plot_path.is_file():
                    st.image(str(plot_path))
                group_path = composition_dir / files["da_group_csv"]
                if group_path.is_file():
                    st.markdown("### Group associations")
                    associations = pd.read_csv(group_path, dtype={"feature": str, "value": str, "reference_group": str})
                    significant_only = st.checkbox("Significant only", key="taxonomy_da_significant_only")
                    if significant_only:
                        associations = associations[associations["significant"] == True]
                    if associations.empty:
                        st.info("표시할 그룹 연관성 결과가 없습니다.")
                    st.dataframe(associations)
                for label, file_key, mime in (
                    ("Group results CSV", "da_group_csv", "text/csv"),
                    ("All associations CSV", "da_all_csv", "text/csv"),
                    ("Analysis settings CSV", "da_settings_csv", "text/csv"),
                    ("Analysis log", "da_log", "text/plain"),
                ):
                    path = composition_dir / files[file_key]
                    if path.is_file():
                        st.download_button(label, path.read_bytes(), file_name=path.name,
                                           mime=mime, key=f"taxonomy_download_{file_key}")
