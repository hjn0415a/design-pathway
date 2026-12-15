import base64
import os
from pathlib import Path

import pandas as pd
import requests
import streamlit as st

from src.common.common import page_setup

params = page_setup()

st.markdown("## Beta Diversity")

FASTAPI_BETA_DIVERSITY = os.getenv(
    "FASTAPI_MICROBIOME_BETA_DIVERSITY",
    "http://design-pathway-backend:8000/api/microbiome-beta-diversity/",
)

metadata_dir = Path(st.session_state.workspace_analysis, "metadata")
beta_dir = Path(st.session_state.workspace_analysis, "asv", "beta_diversity")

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
    st.markdown("### Configure Beta Diversity")
    group_col = st.selectbox(
        "Group metadata column", group_candidates, key="microbiome_beta_group_col"
    )
    adjust_covariates = st.checkbox(
        "공변수 보정", key="microbiome_beta_adjust_covariates"
    )
    covariates = []
    config_error = None
    if adjust_covariates:
        covariates = st.multiselect(
            "Covariate metadata columns", group_candidates, key="microbiome_beta_covariates"
        )
        if group_col in covariates:
            config_error = "비교 그룹으로 선택한 열은 공변수로 사용할 수 없습니다."
        elif not covariates:
            config_error = "공변수를 하나 이상 선택해주세요."
        if config_error:
            st.error(config_error)
    distance_method = st.selectbox("Distance method", ["bray", "jaccard"])
    st.session_state["microbiome_beta_config"] = {
        "group_col": group_col,
        "distance_method": distance_method,
        "adjust_covariates": adjust_covariates,
        "covariates": covariates,
    }

with tab2:
    st.markdown("### Run Beta Diversity")
    config = st.session_state.get("microbiome_beta_config", {"group_col": group_candidates[0], "distance_method": "bray"})
    st.write(f"Group column: `{config['group_col']}`")
    st.write(f"Distance method: `{config['distance_method']}`")
    if config["adjust_covariates"]:
        st.write(f"Covariates: {', '.join(config['covariates'])}")
    st.write(f"Statistical method: {'Adjusted PERMANOVA' if config['adjust_covariates'] else 'PERMANOVA'}")

    if st.button(
        "🚀 Start Beta Diversity",
        key="run_microbiome_beta_diversity",
        disabled=config_error is not None,
    ):
        with st.spinner("Beta diversity 실행 중..."):
            try:
                response = requests.post(
                    FASTAPI_BETA_DIVERSITY,
                    json={
                        "workspace": str(st.session_state.workspace_analysis),
                        "group_col": config["group_col"],
                        "distance_method": config["distance_method"],
                        "adjust_covariates": config["adjust_covariates"],
                        "covariates": config["covariates"],
                    },
                )

                if response.status_code == 200:
                    result = response.json()
                    beta_dir.mkdir(parents=True, exist_ok=True)

                    for file_key, filename in result["files"].items():
                        content = base64.b64decode(result["file_contents"][file_key])
                        (beta_dir / filename).write_bytes(content)

                    st.session_state["microbiome_beta_completed"] = True
                    st.session_state["microbiome_beta_files"] = result["files"]
                    st.success(f"서버 응답: {result['message']}")
                else:
                    st.error(f"❌ 서버 응답 에러: {response.status_code} - {response.text}")

            except Exception as e:
                st.error(f"❌ 에러 발생: {e}")

with tab3:
    if not st.session_state.get("microbiome_beta_completed"):
        st.info("먼저 Run 탭에서 beta diversity를 완료해주세요.")
    else:
        files = st.session_state.get("microbiome_beta_files", {})
        plot_path = beta_dir / files.get("beta_pcoa_plot", "")
        pcoa_csv_path = beta_dir / files.get("beta_pcoa_csv", "")
        global_stats_path = beta_dir / files.get("beta_global_stats", "")
        pairwise_stats_path = beta_dir / files.get("beta_pairwise_stats", "")

        if plot_path.exists():
            st.image(str(plot_path))
        if pcoa_csv_path.exists():
            st.markdown("### PCoA coordinates")
            st.dataframe(pd.read_csv(pcoa_csv_path))
        if global_stats_path.exists():
            st.markdown("### Global statistics")
            st.dataframe(pd.read_csv(global_stats_path))
        if pairwise_stats_path.exists():
            st.markdown("### Pairwise statistics")
            st.dataframe(pd.read_csv(pairwise_stats_path))
