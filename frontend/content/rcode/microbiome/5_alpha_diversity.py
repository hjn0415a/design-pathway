import base64
import os
from pathlib import Path

import pandas as pd
import requests
import streamlit as st

from src.common.common import page_setup

params = page_setup()

st.markdown("## Alpha Diversity")

FASTAPI_ALPHA_DIVERSITY = os.getenv(
    "FASTAPI_MICROBIOME_ALPHA_DIVERSITY",
    "http://design-pathway-backend:8000/api/microbiome-alpha-diversity/",
)

metadata_dir = Path(st.session_state.workspace_analysis, "metadata")
alpha_dir = Path(st.session_state.workspace_analysis, "asv", "alpha_diversity")

metadata_files = sorted(metadata_dir.glob("*.csv"))
if not metadata_files:
    st.info("metadata 파일이 없습니다. 먼저 microbiome file upload를 완료해주세요.")
    st.stop()

metadata = pd.read_csv(metadata_files[0])
if "SampleID" not in metadata.columns:
    metadata = metadata.rename(columns={metadata.columns[0]: "SampleID"})

group_candidates = [col for col in metadata.columns if col != "SampleID"]
if not group_candidates:
    st.warning("group으로 사용할 metadata 열이 없습니다.")
    st.stop()

tab1, tab2, tab3 = st.tabs(["Configure", "Run", "Result"])

with tab1:
    st.markdown("### Configure Alpha Diversity")
    group_col = st.selectbox(
        "Group metadata column", group_candidates, key="microbiome_alpha_group_col"
    )
    adjust_covariates = st.checkbox(
        "공변수 보정", key="microbiome_alpha_adjust_covariates"
    )
    covariates = []
    config_error = None
    if adjust_covariates:
        covariates = st.multiselect(
            "Covariate metadata columns",
            group_candidates,
            key="microbiome_alpha_covariates",
        )
        if group_col in covariates:
            config_error = "비교 그룹으로 선택한 열은 공변수로 사용할 수 없습니다."
        elif not covariates:
            config_error = "공변수를 하나 이상 선택해주세요."
        if config_error:
            st.error(config_error)

with tab2:
    st.markdown("### Run Alpha Diversity")
    st.write(f"Group column: `{group_col}`")
    if adjust_covariates:
        st.write(f"Covariates: {', '.join(covariates)}")
    st.write(f"Statistical method: {'lm' if adjust_covariates else 'Wilcoxon / Kruskal-Wallis'}")

    if st.button(
        "🚀 Start Alpha Diversity",
        key="run_microbiome_alpha_diversity",
        disabled=config_error is not None,
    ):
        with st.spinner("Alpha diversity 실행 중..."):
            try:
                response = requests.post(
                    FASTAPI_ALPHA_DIVERSITY,
                    json={
                        "workspace": str(st.session_state.workspace_analysis),
                        "group_col": group_col,
                        "adjust_covariates": adjust_covariates,
                        "covariates": covariates,
                    },
                )

                if response.status_code == 200:
                    result = response.json()
                    alpha_dir.mkdir(parents=True, exist_ok=True)

                    for file_key, filename in result["files"].items():
                        content = base64.b64decode(result["file_contents"][file_key])
                        (alpha_dir / filename).write_bytes(content)

                    st.session_state["microbiome_alpha_completed"] = True
                    st.session_state["microbiome_alpha_files"] = result["files"]
                    st.success(f"서버 응답: {result['message']}")
                else:
                    st.error(f"❌ 서버 응답 에러: {response.status_code} - {response.text}")

            except Exception as e:
                st.error(f"❌ 에러 발생: {e}")

with tab3:
    if not st.session_state.get("microbiome_alpha_completed"):
        st.info("먼저 Run 탭에서 alpha diversity를 완료해주세요.")
    else:
        files = st.session_state.get("microbiome_alpha_files", {})
        plot_path = alpha_dir / files.get("alpha_diversity_plot", "")
        csv_path = alpha_dir / files.get("alpha_diversity_csv", "")
        global_stats_path = alpha_dir / files.get("alpha_diversity_global_stats", "")
        pairwise_stats_path = alpha_dir / files.get("alpha_diversity_pairwise_stats", "")

        if plot_path.exists():
            st.image(str(plot_path))
        if csv_path.exists():
            st.markdown("### Alpha diversity table")
            st.dataframe(pd.read_csv(csv_path))
        if global_stats_path.exists():
            st.markdown("### Global statistics")
            st.dataframe(pd.read_csv(global_stats_path))
        if pairwise_stats_path.exists():
            st.markdown("### Pairwise statistics")
            st.dataframe(pd.read_csv(pairwise_stats_path))
