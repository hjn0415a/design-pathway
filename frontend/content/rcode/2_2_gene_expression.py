import os
import shutil
from pathlib import Path

import pandas as pd
import requests
import streamlit as st

from src.common.common import page_setup


page_setup()
st.title("Gene Expression Point Plot")

FASTAPI_GENE_EXPRESSION = os.getenv(
    "FASTAPI_GENE_EXPRESSION",
    "http://design-pathway-backend:8000/api/gene-expression/point",
)

workspace = Path(st.session_state.workspace_analysis)
output_root = workspace / "csv-files" / "output"
analysis_info_path = output_root / "analysis_info.csv"


def available_expression_methods():
    if not analysis_info_path.exists():
        return []
    try:
        methods = (
            pd.read_csv(analysis_info_path)["analysis_type"]
            .dropna()
            .astype(str)
            .unique()
            .tolist()
        )
    except (KeyError, pd.errors.EmptyDataError, pd.errors.ParserError):
        return []

    return [
        method
        for method in methods
        if (output_root / method / f"merged_results_{method}.csv").exists()
    ]


def load_gene_options(method):
    result_file = output_root / method / f"merged_results_{method}.csv"
    data = pd.read_csv(result_file, dtype=str, low_memory=False)
    id_column = data.columns[0]
    symbol_column = next(
        (
            column
            for column in data.columns
            if column.upper() in {"SYMBOL", "GENE_NAME"}
        ),
        None,
    )
    genes = data[[id_column] + ([symbol_column] if symbol_column else [])].copy()
    genes[id_column] = genes[id_column].fillna("").str.strip()
    genes = genes[genes[id_column] != ""].drop_duplicates(id_column)

    options = []
    for _, row in genes.iterrows():
        gene_id = row[id_column]
        symbol = "" if symbol_column is None else str(row[symbol_column]).strip()
        label = f"{symbol} ({gene_id})" if symbol and symbol.lower() != "nan" else gene_id
        options.append((gene_id, label))
    return options


configure_tab, run_tab, result_tab, download_tab = st.tabs(
    ["⚙️ Configure", "🚀 Run", "📊 Result", "⬇️ Download"]
)

with configure_tab:
    methods = available_expression_methods()
    if not methods:
        selected_method = None
        selected_gene_id = None
        st.info("Run statistical analysis first.")
    else:
        selected_method = st.selectbox(
            "Analysis method",
            methods,
            format_func=lambda method: (
                "All groups"
                if method == "LRT"
                else method.replace("wald_", "").replace("_", " ")
            ),
        )
        gene_options = load_gene_options(selected_method)
        gene_lookup = dict(gene_options)
        selected_gene_id = st.selectbox(
            "Gene",
            options=[gene_id for gene_id, _ in gene_options],
            format_func=lambda gene_id: gene_lookup[gene_id],
            index=None,
            placeholder="Search by gene symbol or ID...",
        )

    width_col, height_col, text_col = st.columns(3)
    with width_col:
        plot_width = st.number_input("Plot Width", 3.0, 15.0, 6.5, 0.5)
    with height_col:
        plot_height = st.number_input("Plot Height", 3.0, 15.0, 5.5, 0.5)
    with text_col:
        base_text_size = st.number_input("Text Size", 6, 24, 12, 1)

    gene_expression_payload = {
        "workspace": str(workspace),
        "method": selected_method,
        "gene_id": selected_gene_id,
        "width": plot_width,
        "height": plot_height,
        "base_text_size": int(base_text_size),
    }
    if st.button("💾 Save Configuration", key="save_gene_expression_configuration", use_container_width=True):
        st.session_state["gene_expression_params"] = gene_expression_payload
        st.success("Configuration saved.")

with run_tab:
    saved_gene_expression_params = st.session_state.get("gene_expression_params")
    params = saved_gene_expression_params or {}
    if not params.get("method") or not params.get("gene_id"):
        st.info("Select an analysis method and gene in Configure.")
    else:
        st.write(f"Method: **{params['method']}**")
        st.write(f"Gene: **{params['gene_id']}**")
        is_stale = saved_gene_expression_params != gene_expression_payload
        if is_stale:
            st.warning("Configure 탭에서 설정이 저장된 값과 달라졌습니다. Run 전에 'Save Configuration'을 다시 눌러주세요.")
        if st.button("🚀 Run Gene Expression Point Plot", use_container_width=True, disabled=is_stale):
            with st.spinner("Generating expression bar plot..."):
                try:
                    response = requests.post(
                        FASTAPI_GENE_EXPRESSION,
                        json=params,
                        timeout=300,
                    )
                    if response.status_code == 200:
                        safe_gene_id = "".join(
                            character
                            if character.isalnum() or character in "_.-"
                            else "_"
                            for character in params["gene_id"]
                        )
                        output_dir = (
                            output_root
                            / params["method"]
                            / "gene_expression"
                        )
                        output_file = output_dir / f"point_{safe_gene_id}.svg"
                        output_dir.mkdir(parents=True, exist_ok=True)
                        archive_path = output_dir / "gene_expression_result.zip"
                        archive_path.write_bytes(response.content)
                        try:
                            shutil.unpack_archive(str(archive_path), extract_dir=str(output_dir))
                        finally:
                            archive_path.unlink(missing_ok=True)
                        if not output_file.is_file() or not (output_dir / "parameters.json").is_file():
                            raise ValueError("Gene expression archive did not include the SVG and parameters.json.")
                        st.session_state["gene_expression_output"] = output_file
                        st.success("Gene expression point plot generated.")
                    else:
                        st.error(f"Server error: {response.text}")
                except requests.exceptions.Timeout:
                    st.error("Request timeout (5 minutes).")
                except (requests.exceptions.RequestException, ValueError, shutil.ReadError) as error:
                    st.error(f"Connection failed: {error}")

with result_tab:
    output_file = st.session_state.get("gene_expression_output")
    if output_file and Path(output_file).exists():
        st.image(str(output_file), caption="Gene Expression Point Plot", width=800)
    else:
        st.info("Run a gene expression bar plot first.")

with download_tab:
    output_file = st.session_state.get("gene_expression_output")
    if output_file and Path(output_file).exists():
        output_file = Path(output_file)
        st.download_button(
            "⬇️ Download Point Plot SVG",
            data=output_file.read_bytes(),
            file_name=output_file.name,
            mime="image/svg+xml",
        )
    else:
        st.info("No gene expression result is available.")
