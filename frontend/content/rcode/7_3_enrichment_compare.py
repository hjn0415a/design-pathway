import io
import os
import shutil
import tempfile
import zipfile
from pathlib import Path

import pandas as pd
import requests
import streamlit as st

from src.common.common import page_setup


page_setup()
st.title("📊 Enrichment Compare Dotplot")
FASTAPI_COMPARE = os.getenv("FASTAPI_ENRICH", "http://design-pathway-backend:8000/api/enrichplot").rstrip("/") + "/compare"
workspace = Path(st.session_state.workspace)
mrna_output_root = workspace / "mrna" / "csv-files" / "output"
mirna_output_root = workspace / "microrna" / "csv-files" / "output"
mrna_info_path = mrna_output_root / "analysis_info.csv"
mirna_info_path = mirna_output_root / "analysis_info.csv"
if not mrna_info_path.exists() and not mirna_info_path.exists():
    st.warning("Run mRNA and microRNA statistical analysis and DEG filtering first.")
    st.stop()

sources = {}


def clean_value(value):
    if pd.isna(value):
        return ""
    text = str(value).strip()
    return "" if text.lower() in {"", "nan", "none", "na", "n/a"} else text


def row_value(row, named_column, position):
    if named_column in row.index:
        value = clean_value(row[named_column])
        if value:
            return value
    if len(row.index) > position:
        return clean_value(row.iloc[position])
    return ""


if mrna_info_path.exists():
    mrna_info = pd.read_csv(mrna_info_path)
    for _, row in mrna_info.iterrows():
        method = row_value(row, "deg_method", 2)
        deg_filter = row_value(row, "deg_filter", 3)
        deg_path = row_value(row, "deg_path", 4)
        if not method or not deg_filter or not deg_path:
            continue
        path = mrna_output_root / deg_path
        if path.is_file():
            sources[path.relative_to(workspace).as_posix()] = f"mRNA | {method} | {deg_filter}"

if mirna_info_path.exists():
    mirna_info = pd.read_csv(mirna_info_path)
    for _, row in mirna_info.iterrows():
        method = row_value(row, "mirna_deg_method", 2)
        mirna_filter = row_value(row, "mirna_filter", 3)
        mirna_path = row_value(row, "mirna_path", 4)
        if not method or not mirna_filter or not mirna_path:
            continue
        mirna_file = mirna_output_root / mirna_path
        target_dir = mirna_file.parent / "target"
        if not mirna_file.is_file() or not target_dir.is_dir():
            continue
        for path in sorted(target_dir.glob("miRNA_target_*.csv")):
            strategy = path.stem.removeprefix("miRNA_target_")
            sources[path.relative_to(workspace).as_posix()] = f"miRNA targets | {method} | {mirna_filter} | {strategy}"

mrna_options = [path for path, label in sources.items() if label.startswith("mRNA | ")]
mirna_options = [path for path, label in sources.items() if label.startswith("miRNA targets | ")]

if not mrna_options or not mirna_options:
    st.warning("One mRNA DEG set and one miRNA target gene set are required. Run DEG filtering and, for miRNA, Target Analysis first.")
    st.stop()

configure_tab, run_tab, result_tab, download_tab = st.tabs(
    ["⚙️ Configure", "📈 Generate Plot", "🖼️ Result", "⬇️ Download"]
)
with configure_tab:
    selected_mrna = st.selectbox("mRNA DEG gene set", mrna_options, format_func=sources.get)
    selected_mirna = st.selectbox("miRNA target gene set", mirna_options, format_func=sources.get)
    st.caption("기존 DEG를 그대로 사용합니다. miRNA는 선택한 DEG의 표적 유전자로 비교합니다. 같은 생물종의 결과를 선택하세요.")
    database = st.selectbox("Database", ["GO", "Reactome"])
    organisms = ["org.Hs.eg.db", "org.Mm.eg.db"]
    if database == "GO":
        organisms += ["org.Ss.eg.db", "org.At.tair.db", "org.Gg.eg.db"]
    org_db = st.selectbox("OrgDb", organisms)
    p_cut = st.number_input("P-value cutoff", min_value=0.001, max_value=1.0, value=0.05, step=0.01, format="%.3f")
    show_category = st.number_input("Number of categories to show", min_value=1, value=10, step=1)
    plot_width = st.number_input("Plot width", min_value=0.5, value=10.0, step=0.5)
    plot_height = st.number_input("Plot height", min_value=0.5, value=8.0, step=0.5)
    readable = st.checkbox("Readable gene symbols", value=True,
                           help="If enabled, geneID values in enrichment results are converted to gene symbols when supported.")
    st.caption("X축: 선택한 gene set · Y축: pathway · 점 크기: GeneRatio · 색상: adjusted P-value")

result_dir = workspace / "mrna-micro" / "enrichment_compare" / database
with run_tab:
    st.write(sources[selected_mrna])
    st.write(sources[selected_mirna])
    if st.button("📈 Generate Compare Dotplot"):
        payload = {
            "workspace": str(workspace),
            "sources": [
                {"label": sources[selected_mrna], "path": selected_mrna},
                {"label": sources[selected_mirna], "path": selected_mirna},
            ],
            "org_db": org_db,
            "database": database, "pvalueCutoff": p_cut, "showCategory": show_category,
            "plot_width": plot_width, "plot_height": plot_height, "readable": readable,
        }
        with st.spinner("Running enrichment comparison..."):
            try:
                response = requests.post(FASTAPI_COMPARE, json=payload)
                if response.status_code != 200:
                    st.error(f"Server error: {response.text}")
                else:
                    with tempfile.TemporaryDirectory() as tmpdir:
                        with zipfile.ZipFile(io.BytesIO(response.content)) as archive:
                            archive.extractall(tmpdir)
                        if result_dir.exists():
                            shutil.rmtree(result_dir)
                        shutil.copytree(tmpdir, result_dir)
                    st.success("Enrichment comparison completed.")
            except requests.exceptions.RequestException as exc:
                st.error(f"Connection failed: {exc}")

with result_tab:
    if not result_dir.exists():
        st.info("Generate the compare dotplot first.")
    else:
        st.caption(f"Last saved {database} comparison")
        st.dataframe(pd.read_csv(result_dir / "input_sets.csv"), hide_index=True)
        input_files = sorted(result_dir.glob("inputs/**/filtered_*.csv"))
        if input_files:
            with st.expander("Original DEG data"):
                input_file = st.selectbox("DEG file", input_files,
                                           format_func=lambda p: str(p.relative_to(result_dir / "inputs")))
                st.dataframe(pd.read_csv(input_file), hide_index=True)
        targets = ["Reactome"] if database == "Reactome" else ["BP", "CC", "MF"]
        for tab, target in zip(st.tabs(targets), targets):
            with tab:
                plot_path = result_dir / f"{target}_compare_dotplot.svg"
                if plot_path.exists():
                    st.image(str(plot_path))
                    st.dataframe(pd.read_csv(result_dir / f"{target}_compare_result.csv"))
                else:
                    st.info("No enriched terms passed the cutoff.")

with download_tab:
    if result_dir.exists():
        buffer = io.BytesIO()
        with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
            for path in sorted(result_dir.rglob("*")):
                if path.is_file():
                    archive.write(path, path.relative_to(result_dir))
        st.download_button("⬇️ Download Comparison (ZIP)", buffer.getvalue(),
                           file_name=f"{database}_Compare.zip", mime="application/zip")
    else:
        st.info("No comparison results available.")
