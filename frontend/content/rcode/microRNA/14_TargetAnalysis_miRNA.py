import io
import os
import zipfile
from pathlib import Path

import pandas as pd
import requests
import streamlit as st

from src.common.common import page_setup


page_setup()
st.markdown("## miRNA Target Analysis")
st.caption("Validated targets are retrieved from miRTarBase only.")

API_URL = os.getenv(
    "FASTAPI_TARGETANALYSIS_miRNA",
    "http://design-pathway-backend:8000/api/targetanalysis-miRNA/",
)
RESULT_NAME = "miRNA_target_validated_only.csv"
SPECIES = {
    "Human (Homo sapiens)": "hsa",
    "Mouse (Mus musculus)": "mmu",
    "Rat (Rattus norvegicus)": "rno",
}
TARGET_COLUMNS = [
    "target_type", "species", "SYMBOL", "ENTREZID", "ENSEMBL",
    "database_n", "database_list", "evidence_grade", "support_type_list",
    "experiment_list", "pubmed_id_list",
]


def load_methods(workspace: Path) -> list[str]:
    path = workspace / "csv-files" / "output" / "analysis_info.csv"
    if not path.is_file():
        st.error("analysis_info.csv was not found. Run statistical analysis first.")
        st.stop()
    data = pd.read_csv(path)
    if "analysis_type" not in data:
        st.error("analysis_info.csv does not contain 'analysis_type'.")
        st.stop()
    methods = data["analysis_type"].dropna().astype(str).unique().tolist()
    if not methods:
        st.error("No analysis methods were found in analysis_info.csv.")
        st.stop()
    return methods


def deg_dir(config: dict) -> Path:
    return Path(config["workspace"]) / "csv-files" / "output" / config["method"] / "deg-miRNA"


def load_combos(root: Path) -> list[str]:
    path = root / "combo_names.csv"
    if not path.is_file():
        return []
    data = pd.read_csv(path)
    return data.iloc[:, 0].dropna().astype(str).tolist()


def result_files(root: Path, combos: list[str]) -> list[Path]:
    return [
        root / combo / "target" / RESULT_NAME
        for combo in combos
        if (root / combo / "target" / RESULT_NAME).is_file()
    ]


def extract_results(response: requests.Response, root: Path) -> None:
    try:
        with zipfile.ZipFile(io.BytesIO(response.content)) as archive:
            allowed = {
                f"{combo}/target/{name}"
                for combo in load_combos(root)
                for name in (RESULT_NAME, "search_strategy_names.csv")
            }
            for name in allowed.intersection(archive.namelist()):
                path = root / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(archive.read(name))
    except zipfile.BadZipFile as error:
        raise ValueError("Backend response was not a ZIP file") from error


def order_columns(data: pd.DataFrame) -> pd.DataFrame:
    first = [column for column in ["miRNA"] if column in data]
    targets = [column for column in TARGET_COLUMNS if column in data]
    middle = [column for column in data if column not in first + targets]
    return data[first + middle + targets]


if "workspace" not in st.session_state:
    st.warning("Workspace is not initialized. Please start from the Upload step.")
    st.stop()

workspace = Path(st.session_state.workspace_analysis)
configure_tab, run_tab, result_tab, download_tab = st.tabs(
    ["Configure", "Run", "Result", "Download"]
)

with configure_tab:
    st.markdown("### Configure")
    method = st.selectbox("Analysis method", load_methods(workspace))
    species_label = st.selectbox("Species", list(SPECIES))
    combos = load_combos(workspace / "csv-files" / "output" / method / "deg-miRNA")

    if combos:
        st.caption(f"{len(combos)} DEG miRNA combinations will be processed.")
        st.dataframe(pd.DataFrame({"combo": combos}), hide_index=True, use_container_width=True)
        if st.button("Save Configuration"):
            st.session_state.mirna_id_conversion_config = {
                "workspace": str(workspace),
                "method": method,
                "species": SPECIES[species_label],
            }
            st.success("Configuration saved.")
    else:
        st.warning("No DEG miRNA results were found. Run DEG miRNA filtering first.")

with run_tab:
    st.markdown("### Run miRTarBase Analysis")
    config = st.session_state.get("mirna_id_conversion_config")
    if not config:
        st.info("Save the configuration first.")
    else:
        st.info(
            f"Method: `{config['method']}`  \n"
            f"Species: `{config['species']}`  \n"
            "Database: `miRTarBase` (validated only)"
        )
        if st.button("Start Target Analysis"):
            with st.spinner("Querying validated miRNA targets..."):
                try:
                    response = requests.post(API_URL, json=config)
                    if response.status_code != 200:
                        st.error(f"Server error: {response.text}")
                    else:
                        root = deg_dir(config)
                        extract_results(response, root)
                        files = result_files(root, load_combos(root))
                        st.session_state.mirna_id_conversion_result_dir = str(root)
                        st.success(f"Completed. {len(files)} result files are available.")
                except (requests.RequestException, ValueError) as error:
                    st.error(str(error))

with result_tab:
    st.markdown("### Results")
    root_value = st.session_state.get("mirna_id_conversion_result_dir")
    if not root_value:
        st.info("Run target analysis first.")
    else:
        root = Path(root_value)
        combos = load_combos(root)
        tabs = st.tabs(combos) if combos else []
        for combo, tab in zip(combos, tabs):
            with tab:
                path = root / combo / "target" / RESULT_NAME
                if path.is_file():
                    data = order_columns(pd.read_csv(path))
                    st.dataframe(data, use_container_width=True)
                    st.caption(f"Rows: {len(data)}")
                else:
                    st.info(f"No result for {combo}.")

with download_tab:
    st.markdown("### Download")
    root_value = st.session_state.get("mirna_id_conversion_result_dir")
    if not root_value:
        st.info("Run target analysis first.")
    else:
        root = Path(root_value)
        files = result_files(root, load_combos(root))
        if files:
            buffer = io.BytesIO()
            with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
                for path in files:
                    archive.write(path, path.relative_to(root))
            st.download_button(
                "Download miRTarBase Results (ZIP)",
                buffer.getvalue(),
                f"miRNA_target_mirtarbase_{st.session_state.mirna_id_conversion_config['method']}.zip",
                "application/zip",
            )
        else:
            st.info("No result files are available.")
