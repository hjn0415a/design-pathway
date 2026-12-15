import io
import json
import os
import zipfile
from pathlib import Path

import pandas as pd
import plotly.io as pio
import requests
import streamlit as st

from src.common.common import page_setup


page_setup()
st.title("🧬 Pathway mRNA–miRNA Network")
FASTAPI_NETWORK = os.getenv("FASTAPI_PATHWAY_MIRNA_NETWORK", "http://design-pathway-backend:8000/api/pathway-mirna-network")
workspace = Path(st.session_state.workspace)
integrated_root = workspace / "mrna-micro"


configure_tab, run_tab, result_tab, download_tab = st.tabs(
    ["⚙️ Configure", "🚀 Run", "📊 Result", "⬇️ Download"]
)
with configure_tab:
    pathway_source = st.selectbox("Pathway result", ["GO(BP)", "GO(CC)", "GO(MF)", "Reactome"])
    database = "Reactome" if pathway_source == "Reactome" else "GO"
    ontology = "Reactome" if pathway_source == "Reactome" else pathway_source.removeprefix("GO(").removesuffix(")")
    compare_dir = integrated_root / "enrichment_compare" / database
    result_file = compare_dir / f"{ontology}_compare_result.csv"
    if not compare_dir.exists():
        st.error("Compare result folder not found.")
        st.stop()
    if not result_file.exists():
        st.error("Compare result file not found.")
        st.stop()
    try:
        pathways = pd.read_csv(result_file, dtype=str)
    except pd.errors.EmptyDataError:
        pathways = pd.DataFrame()
    st.dataframe(pathways, hide_index=True)
    pathway_id = st.text_input("Pathway ID", placeholder="예: GO:0006955 또는 R-HSA-...")
    width = st.number_input("Plot width (px)", min_value=400, max_value=3000, value=1100, step=100)
    height = st.number_input("Plot height (px)", min_value=400, max_value=3000, value=800, step=100)
    st.caption("빨강: 증가 · 파랑: 감소 · 회색: 0 또는 값 없음. 원: mRNA · 마름모: miRNA. 선은 표적 관계입니다.")
    st.caption("선택한 mRNA DEG 중 pathway에 속한 유전자와, 여기에 연결된 miRNA DEG를 표시합니다. 같은 생물종과 비교 조건을 선택하세요.")

result_dir = integrated_root / "pathway_mirna" / database / ontology / (pathway_id or "").replace(":", "_").replace("/", "_")
with run_tab:
    if st.button("🚀 Generate Pathway Network", disabled=not pathway_id.strip()):
        payload = dict(workspace=str(workspace), database=database, ontology=ontology,
                       pathway_id=pathway_id.strip(), width=width, height=height)
        with st.spinner("Connecting pathway DEGs and miRNA targets..."):
            try:
                response = requests.post(FASTAPI_NETWORK, json=payload)
                if response.status_code != 200:
                    st.error(f"Server error: {response.text}")
                else:
                    result_dir.mkdir(parents=True, exist_ok=True)
                    with zipfile.ZipFile(io.BytesIO(response.content)) as archive:
                        archive.extractall(result_dir)
                    st.success("Pathway network generated.")
            except requests.exceptions.RequestException as exc:
                st.error(f"Connection failed: {exc}")

with result_tab:
    network_file = result_dir / "network.json"
    if pathway_id and network_file.exists():
        saved = json.loads((result_dir / "parameters.json").read_text())
        st.caption(f"Saved network: {saved['database']} / {saved['ontology']} / {saved['pathway_id']}")
        st.plotly_chart(pio.read_json(network_file), use_container_width=True)
        with st.expander("Gene expression and target links"):
            st.dataframe(pd.read_csv(result_dir / "nodes.csv"), hide_index=True)
            st.dataframe(pd.read_csv(result_dir / "edges.csv"), hide_index=True)
    else:
        st.info("Generate the pathway network first.")

with download_tab:
    if pathway_id and network_file.exists():
        buffer = io.BytesIO()
        with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
            for path in sorted(result_dir.iterdir()):
                if path.is_file():
                    archive.write(path, path.name)
        st.download_button("⬇️ Download Network (HTML / CSV / JSON)", buffer.getvalue(),
                           file_name=f"{pathway_id.replace(':', '_')}_miRNA_network.zip", mime="application/zip")
    else:
        st.info("No network results available.")
