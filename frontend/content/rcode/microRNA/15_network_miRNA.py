import io
import os
import zipfile
from pathlib import Path

import pandas as pd
import requests
import streamlit as st
import streamlit.components.v1 as components

from src.common.common import page_setup


params = page_setup()

st.markdown("## 🧬 Shared Target Filtering")
st.write(
    "Retain genes targeted by at least N distinct miRNAs and visualize their target relationships."
)
st.caption(
    "Genes are matched by ENTREZID. If that column is absent, SYMBOL is used, "
    "followed by ENSEMBL."
)

FASTAPI_NETWORK_PLOT = os.getenv(
    "FASTAPI_NETWORK_miRNA",
    "http://design-pathway-backend:8000/api/network-miRNA/",
)

if "workspace" not in st.session_state:
    st.warning("Workspace is not initialized. Please start from the Upload step.")
    st.stop()

workspace_path = Path(st.session_state.workspace_analysis)

# Discard pre-migration configuration that lacks the direct combo key.
if (
    st.session_state.get("network_config")
    and "combo_select" not in st.session_state.network_config
):
    st.session_state.pop("network_config", None)
    st.session_state.pop("network_out_dir", None)
    st.session_state.pop("network_share_file", None)


def get_network_out_dir(config: dict) -> Path:
    folder_suffix = Path(config["target_file_name"]).stem + "_shared_target_network"

    return (
        Path(config["workspace"])
        / "csv-files"
        / "output"
        / config["method"]
        / "deg-miRNA"
        / config["combo_select"]
        / "network"
        / folder_suffix
    )


def get_target_dir(config: dict) -> Path:
    return (
        Path(config["workspace"])
        / "csv-files"
        / "output"
        / config["method"]
        / "deg-miRNA"
        / config["combo_select"]
        / "target"
    )


def get_share_file_path(config: dict) -> Path:
    return (
        get_target_dir(config)
        / f"{Path(config['target_file_name']).stem}_share_{config['threshold']}.csv"
    )


def load_method_options(workspace: Path) -> list[str]:
    analysis_info = workspace / "csv-files" / "output" / "analysis_info.csv"
    if not analysis_info.is_file():
        return []

    try:
        data = pd.read_csv(analysis_info)
    except Exception:
        return []

    if "analysis_type" not in data:
        return []

    return [
        method
        for method in data["analysis_type"].dropna().astype(str).unique()
        if (workspace / "csv-files" / "output" / method / "deg-miRNA").is_dir()
    ]


def load_combo_options(deg_dir: Path) -> list[str]:
    combo_file = deg_dir / "combo_names.csv"
    if not combo_file.is_file():
        return []

    try:
        data = pd.read_csv(combo_file)
        column = "combo" if "combo" in data else data.columns[0]
        return data[column].dropna().astype(str).tolist()
    except Exception:
        return []


def load_target_options(target_dir: Path) -> list[str]:
    if not target_dir.is_dir():
        return []

    names = []
    strategy_file = target_dir / "search_strategy_names.csv"
    if strategy_file.is_file():
        try:
            data = pd.read_csv(strategy_file)
            if "target_name" in data:
                names = [
                    f"{Path(name).stem}.csv"
                    for name in data["target_name"].dropna().astype(str)
                ]
        except Exception:
            pass

    if not names:
        names = [path.name for path in target_dir.glob("miRNA_target_*.csv")]
    return sorted(
        {
            name
            for name in names
            if "_share_" not in Path(name).stem and (target_dir / name).is_file()
        }
    )


def extract_network_zip(
    response: requests.Response,
    out_dir: Path,
    target_dir: Path,
) -> tuple[bool, str]:
    content = response.content or b""

    if content[:2] != b"PK":
        return False, "Backend response was not a valid ZIP structure."

    try:
        out_dir.mkdir(parents=True, exist_ok=True)
        target_dir.mkdir(parents=True, exist_ok=True)

        with zipfile.ZipFile(io.BytesIO(content)) as zf:
            names = zf.namelist()

            for name in names:
                file_name = Path(name).name

                if (
                    file_name.startswith("miRNA_target_")
                    and "_share_" in Path(file_name).stem
                ):
                    output_path = target_dir / file_name
                else:
                    output_path = out_dir / file_name

                output_path.parent.mkdir(parents=True, exist_ok=True)
                output_path.write_bytes(zf.read(name))

        return True, f"Successfully saved {len(names)} shared target filtering result files."

    except zipfile.BadZipFile as e:
        return False, f"Failed to extract backend stream data: {e}"


tab1, tab2, tab3, tab4 = st.tabs(
    [
        "⚙️ Configure",
        "🚀 Run",
        "📊 Result",
        "⬇️ Download",
    ]
)


with tab1:
    st.markdown("### 1. Select Target Analysis Results")

    saved_target = st.session_state.get("mirna_id_conversion_config", {})
    saved_network = st.session_state.get("network_config", {})
    method_options = load_method_options(workspace_path)

    if not method_options:
        st.warning("No miRNA target-analysis methods were found.")
        selected_method = None
        combo_select = None
        target_file_name = None
    else:
        default_method = saved_network.get("method", saved_target.get("method"))
        selected_method = st.selectbox(
            "Analysis Method",
            method_options,
            index=method_options.index(default_method) if default_method in method_options else 0,
        )

        deg_base_dir = (
            workspace_path / "csv-files" / "output" / selected_method / "deg-miRNA"
        )
        combo_options = load_combo_options(deg_base_dir)
        default_combo = saved_network.get("combo_select")

        if not combo_options:
            st.warning(f"No combo names were found for `{selected_method}`.")
            combo_select = None
            target_file_name = None
        else:
            combo_select = st.selectbox(
                "Combo Name",
                combo_options,
                index=combo_options.index(default_combo) if default_combo in combo_options else 0,
            )

            target_dir = deg_base_dir / combo_select / "target"
            target_options = load_target_options(target_dir)
            default_target = saved_network.get("target_file_name")

            if target_options:
                target_file_name = st.selectbox(
                    "Source Target",
                    target_options,
                    index=(
                        target_options.index(default_target)
                        if default_target in target_options
                        else 0
                    ),
                )

            else:
                st.warning(f"No source target CSV was found in `{target_dir}`.")
                target_file_name = None

    st.divider()
    st.markdown("### 2. Configure Shared Target Filtering")

    col1, col2 = st.columns(2)

    with col1:
        threshold = st.number_input(
            "Minimum miRNAs per Target Gene",
            min_value=2,
            max_value=50,
            value=2,
            help="Retain genes targeted by at least this many distinct miRNAs.",
        )

    with col2:
        layout_name = st.selectbox(
            "Network Layout",
            [
                "spring",
                "kamada_kawai",
                "circular",
                "shell",
                "spectral",
                "random",
            ],
            index=0,
        )

    if st.button(
        "Save Filtering Settings",
        key="save_network_config",
        disabled=not all([selected_method, combo_select, target_file_name]),
    ):
        st.session_state.network_config = {
            "workspace": str(workspace_path),
            "method": selected_method,
            "combo_select": combo_select,
            "target_file_name": target_file_name,
            "selected_mirnas": "all",
            "threshold": int(threshold),
            "max_plot_genes_arg": 0,
            "layout_name": layout_name,
        }

        st.success("Shared Target Filtering settings saved.")


with tab2:
    st.markdown("### Run Shared Target Filtering")

    if "network_config" not in st.session_state:
        st.warning("Save filtering settings in the Configure tab first.")

    else:
        net_cfg = {**st.session_state.network_config, "selected_mirnas": "all"}
        st.json({key: value for key, value in net_cfg.items() if key != "selected_mirnas"})

        if st.button("Run Shared Target Filtering", key="run_network_engine"):
            with st.spinner("Filtering shared target genes and generating the network visualization..."):
                try:
                    response = requests.post(
                        FASTAPI_NETWORK_PLOT,
                        json=net_cfg,
                    )

                    if response.status_code == 200:
                        out_dir = get_network_out_dir(net_cfg)
                        target_dir = get_target_dir(net_cfg)

                        extracted, detail = extract_network_zip(
                            response,
                            out_dir,
                            target_dir,
                        )

                        if extracted:
                            st.session_state.network_done = True
                            st.session_state.network_out_dir = str(out_dir)
                            st.session_state.network_share_file = str(
                                get_share_file_path(net_cfg)
                            )

                            st.success("Shared Target Filtering completed successfully.")
                            st.caption(detail)

                        else:
                            st.error("Failed to save filtering results.")

                    else:
                        st.error(f"Shared Target Filtering failed: {response.text}")

                except requests.exceptions.RequestException as e:
                    st.error(f"Could not connect to the Shared Target Filtering service: {e}")


with tab3:
    st.markdown("### Shared Target Filtering Results")

    if "network_out_dir" not in st.session_state:
        st.info("Run Shared Target Filtering first.")

    else:
        out_dir = Path(st.session_state.network_out_dir)
        html_path = out_dir / "shared_target_network.html"

        if html_path.exists():
            with open(html_path, "r", encoding="utf-8") as f:
                html_content = f.read()

            st.markdown("#### Shared Target Network")
            components.html(
                html_content,
                height=650,
                scrolling=True,
            )

        else:
            st.warning("Shared Target Network visualization was not found.")

        st.divider()
        st.markdown("#### Network Nodes Preview")

        node_csv = out_dir / "shared_target_network_nodes.csv"

        if node_csv.exists():
            df_nodes = pd.read_csv(node_csv)
            st.dataframe(df_nodes, use_container_width=True)
        else:
            st.info("Network nodes CSV was not found.")

        st.divider()
        st.markdown("#### Filtered Target Rows Preview")

        share_file_value = st.session_state.get("network_share_file")

        if share_file_value:
            share_file = Path(share_file_value)

        elif "network_config" in st.session_state:
            share_file = get_share_file_path(st.session_state.network_config)

        else:
            share_file = None

        if share_file is not None and share_file.is_file():
            df_share = pd.read_csv(share_file)
            st.caption(f"Shared target source file: `{share_file.name}`")
            st.dataframe(df_share, use_container_width=True)

        elif share_file is not None and share_file.exists() and share_file.is_dir():
            st.warning(f"Shared target path is a directory, not a CSV file: `{share_file}`")

        else:
            st.info("Shared target source CSV was not found.")


with tab4:
    st.markdown("### Download Shared Target Filtering Results")

    if "network_out_dir" not in st.session_state:
        st.info("Run Shared Target Filtering first to generate downloadable files.")

    elif "network_config" not in st.session_state:
        st.info("Filtering settings were not found. Please run Shared Target Filtering again.")

    else:
        out_dir = Path(st.session_state.network_out_dir)

        local_zip_path = out_dir / "miRNA_network_python_results.zip"

        with zipfile.ZipFile(local_zip_path, "w", zipfile.ZIP_DEFLATED) as lf:
            for f_item in out_dir.glob("*"):
                if (
                    f_item.is_file()
                    and f_item.name != "miRNA_network_python_results.zip"
                ):
                    lf.write(
                        f_item,
                        arcname=f_item.name,
                    )

            share_file = get_share_file_path(st.session_state.network_config)

            if share_file.exists() and share_file.is_file():
                lf.write(
                    share_file,
                    arcname=share_file.name,
                )

        if local_zip_path.exists():
            with open(local_zip_path, "rb") as f:
                bytes_data = f.read()

            st.download_button(
                label="Download Shared Target Filtering Results (ZIP)",
                data=bytes_data,
                file_name=(
                    "miRNA_Shared_Target_Filtering_"
                    f"{Path(st.session_state.network_config['target_file_name']).stem}.zip"
                ),
                mime="application/zip",
            )
