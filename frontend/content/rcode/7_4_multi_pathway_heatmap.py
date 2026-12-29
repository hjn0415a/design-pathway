"""Selection, execution and results for Multi pathway heatmaps."""

import hashlib
import io
import json
import os
import shutil
import zipfile
from pathlib import Path

import pandas as pd
import requests
import streamlit as st

from src.common.analysis_parameters import load_parameters

OUTPUT_FILES = (
    "multi_pathway_heatmap.svg", "pathway_gene_membership.csv",
    "heatmap_zscore.csv", "heatmap_rows.csv",
)
ARCHIVE_FILES = (*OUTPUT_FILES, "parameters.json")


def result_key(payload):
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()[:16]


def save_results(content, output_dir):
    # Read and validate the complete archive before changing local results.
    with zipfile.ZipFile(io.BytesIO(content)) as archive:
        files = {name: archive.read(name) for name in ARCHIVE_FILES}
    if output_dir.exists():
        shutil.rmtree(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    for name, data in files.items():
        (output_dir / name).write_bytes(data)
    (output_dir / "multi_pathway_heatmap.zip").write_bytes(content)


def render_multi_pathway_heatmap():
    st.title("Multi Pathway Heatmap")
    workspace = Path(st.session_state.workspace_analysis)
    configure, run, result, download = st.tabs([
        "⚙️ Configure", "🚀 Run", "📊 Result", "⬇️ Download"
    ])

    def choose(label, options, key):
        if st.session_state.get(key) not in options:
            st.session_state[key] = options[0]
        return st.selectbox(label, options, key=key)

    with configure:
        # 분석 방법은 Pathway enrichment 상단에서 공통으로 선택됩니다.
        method = st.session_state.get("pathway_enrichment_method")
        if not method:
            st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요.")
            return
        combo_file = workspace / "csv-files" / "output" / method / "deg" / "combo_names.csv"
        if not combo_file.exists():
            st.info("선택한 분석의 DEG filtering을 먼저 실행해주세요.")
            return
        try:
            combos = pd.read_csv(combo_file)["combo"].dropna().unique().tolist()
        except (ValueError, KeyError, OSError) as exc:
            st.error(f"조합 목록을 읽을 수 없습니다: {exc}")
            return
        if not combos:
            st.info("사용 가능한 DEG 조합이 없습니다.")
            return
        combo = choose("Combination", combos, f"multi_combo_{method}")
        database = choose(
            "Database",
            ["GO", "Reactome"],
            f"multi_database_{method}_{combo}",
        )
        ontology = (
            choose(
                "Ontology",
                ["BP", "CC", "MF"],
                f"multi_ontology_{method}_{combo}_{database}",
            )
            if database == "GO" else "Reactome"
        )
        context = dict(workspace=str(workspace), method=method, combo_name=combo,
                       database=database, ontology=ontology)
        context_key = result_key(context)
        analysis_dir = workspace / "csv-files" / "output" / method / "deg" / combo / ontology
        output_dir = analysis_dir / "multi_heatmap"
        saved_parameters = load_parameters(output_dir / "parameters.json")
        saved_pathway_ids = {
            str(pathway_id)
            for pathway_id in saved_parameters.get("pathway_ids", [])
        }
        suffix = f"GO_{ontology}" if database == "GO" else "Reactome"
        table_file = analysis_dir / f"{method}_{combo}_{suffix}_result.csv"
        if not table_file.exists():
            st.info("선택한 조건의 Enrichment Analysis를 먼저 실행해주세요.")
            return
        try:
            table = pd.read_csv(table_file, dtype={"ID": str})
            if not {"ID", "Description", "geneID"}.issubset(table.columns):
                raise ValueError("ID, Description, geneID 컬럼이 필요합니다.")
        except (ValueError, OSError) as exc:
            st.error(f"Enrichment 결과를 읽을 수 없습니다: {exc}")
            return
        st.caption("Select 열에서 pathway를 2개 이상 선택하세요. 공통 유전자는 각 pathway에 반복 표시됩니다.")
        editable = table.copy()
        editable.insert(0, "Select", editable["ID"].astype(str).isin(saved_pathway_ids))
        edited = st.data_editor(
            editable, key=f"multi_selection_{context_key}_{table_file.stat().st_mtime_ns}",
            hide_index=True, use_container_width=True, height=350,
            disabled=list(table.columns),
            column_config={"Select": st.column_config.CheckboxColumn("Select", default=False)},
        )
        selected = edited.loc[edited["Select"]]
        pathway_ids = selected["ID"].dropna().drop_duplicates().tolist()
        genes = set()
        for value in selected["geneID"].dropna():
            genes.update(g.strip() for g in str(value).split("/") if g.strip())
        st.caption(f"선택한 pathway {len(pathway_ids)}개 · 고유 유전자 {len(genes)}개 (발현 데이터 매핑 전)")
        gene_type = st.text_input(
            "Pathway GeneID Type",
            value=saved_parameters.get("pathway_geneid_type", "ENTREZID"),
            key=f"multi_gene_type_{context_key}",
            help="Enrichment 결과 geneID의 종류입니다. 예: ENTREZID, SYMBOL, TAIR",
        ).strip()
        payload = dict(context, pathway_ids=pathway_ids, pathway_geneid_type=gene_type)
        # Save Configuration을 눌러야 세션에 실행용 설정이 저장됩니다.
        if st.button("💾 Save Configuration", key="save_multi_pathway_heatmap_configuration", use_container_width=True):
            st.session_state["multi_pathway_heatmap_params"] = payload
            st.success("Configuration saved.")

    with run:
        saved_multi_pathway_heatmap_params = st.session_state.get("multi_pathway_heatmap_params")
        is_stale = saved_multi_pathway_heatmap_params != payload
        st.write(f"{database} / {ontology} · {len(pathway_ids)} pathways")
        if len(pathway_ids) < 2 or not gene_type:
            st.info("Pathway를 2개 이상 선택하고 GeneID Type을 입력해주세요.")
        elif saved_multi_pathway_heatmap_params is None:
            st.warning("아직 설정을 저장하지 않았습니다. Run 전에 'Save Configuration'을 눌러주세요.")
        elif is_stale:
            st.warning("Configure 탭에서 설정이 저장된 값과 달라졌습니다. Run 전에 'Save Configuration'을 다시 눌러주세요.")

        if st.button(
            "🚀 Generate Multi Heatmap",
            disabled=len(pathway_ids) < 2 or not gene_type or is_stale,
        ):
            with st.spinner("Multi pathway heatmap을 생성하는 중입니다..."):
                try:
                    url = os.getenv("FASTAPI_MULTI_PATHWAY_HEATMAP", "http://design-pathway-backend:8000/api/multi_pathway_heatmap/")
                    response = requests.post(url, json=saved_multi_pathway_heatmap_params, timeout=(10, 660))
                    if response.status_code != 200:
                        st.error(f"생성 실패: {response.text}")
                    else:
                        save_results(response.content, output_dir)
                        (output_dir / "request.json").write_text(json.dumps(saved_multi_pathway_heatmap_params, indent=2))
                        st.success("Multi heatmap을 생성했습니다. Result 탭에서 확인하세요.")
                except (requests.RequestException, OSError, ValueError, KeyError, zipfile.BadZipFile) as exc:
                    st.error(f"Multi heatmap 생성 또는 저장 실패: {exc}")

    with result:
        svg = output_dir / "multi_pathway_heatmap.svg"
        if svg.exists():
            st.image(str(svg))
            with st.expander("유전자 매핑 및 소속 관계"):
                st.dataframe(pd.read_csv(output_dir / "pathway_gene_membership.csv"), use_container_width=True)
        else:
            st.info("현재 선택으로 생성한 결과가 없습니다. Run 탭에서 실행하세요.")
    with download:
        archive = output_dir / "multi_pathway_heatmap.zip"
        if archive.exists():
            st.download_button("⬇️ Download Multi Heatmap (ZIP)", archive.read_bytes(),
                               file_name=archive.name, mime="application/zip")
        else:
            st.info("히트맵 생성 후 SVG와 유전자·Z-score 표를 내려받을 수 있습니다.")
