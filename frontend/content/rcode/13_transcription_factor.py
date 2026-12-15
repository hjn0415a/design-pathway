"""TF activity inference from complete differential-expression signatures."""
import io
import json
import os
from pathlib import Path
import zipfile

import pandas as pd
import requests
import streamlit as st
from src.common.common import page_setup


def registered_inputs(output_root):
    """Discover statistical and comparison inputs only through analysis_info.csv."""
    registry_path = output_root / "analysis_info.csv"
    if not registry_path.is_file():
        return {}
    registry = pd.read_csv(registry_path, dtype=str, keep_default_na=False)
    if "analysis_type" not in registry.columns:
        raise ValueError("analysis_info.csv에 analysis_type 열이 없습니다.")
    records = registry.to_dict("records")
    inputs = {}
    root = output_root.resolve()
    for record in records:
        method = record["analysis_type"]
        if not method or method.upper() == "LRT" or record.get("data_type") == "mirna":
            continue
        directory = (root / method).resolve()
        if directory.parent != root:
            continue
        comparison = record.get("record_type") == "venn"
        if comparison and record.get("data_type") != "deg":
            continue
        original = (directory / f"merged_results_{method}.csv").resolve()
        if not comparison and (original.parent != directory or not original.is_file()):
            continue
        regions = {}
        for child in records:
            if (child.get("deg_method") != method
                    or child.get("record_type") != ("venn" if comparison else "deg_filter")
                    or not child.get("deg_filter") or not child.get("deg_path")):
                continue
            region = child["deg_filter"]
            path = (root / child["deg_path"]).resolve()
            expected = directory / "deg" / region / "filtered_gene_list.csv"
            if path.is_relative_to(directory) and path == expected and path.is_file():
                regions[region] = path
        inputs[method] = {"directory": directory, "original": original,
                          "comparison": comparison, "regions": regions}
    return dict(sorted(inputs.items(), key=lambda item: (item[1]["comparison"], item[0])))


page_setup()
st.title("Transcription Factor")
st.caption("TF ULM / ORA + CollecTRI · Commercial")
st.info("ULM은 전체 유전자의 stat으로 TF 활성을 추론합니다. ORA는 저장된 DEG에 표적이 풍부한 TF를 찾습니다.")
endpoint = os.getenv("FASTAPI_TRANSCRIPTION_FACTOR", "http://design-pathway-backend:8000/api/transcription-factor/")
configure_tab, run_tab, result_tab, download_tab = st.tabs(["Configure", "Run", "Result", "Download"])
with configure_tab:
    workspace = st.session_state.get("workspace_analysis")
    workspace_scope = str(workspace)
    tf_method = st.selectbox("TF 분석 방식", ["ULM", "ORA"], key=f"tf_method_{workspace_scope}")
    try:
        inputs = registered_inputs(Path(workspace) / "csv-files" / "output") if workspace else {}
    except (ValueError, OSError, UnicodeError) as exc:
        st.error(f"등록된 분석 결과를 읽을 수 없습니다: {exc}")
        st.stop()
    inputs = {name: item for name, item in inputs.items()
              if tf_method == "ORA" or not item["comparison"]}
    deg_filter = ""
    raw = None
    result_path = None
    comparison = False
    if inputs:
        selected_method = st.selectbox(
            "분석 결과", list(inputs),
            format_func=lambda name: f"Comparison · {name}" if inputs[name]["comparison"] else name,
            key=f"tf_selected_method_{workspace_scope}_{tf_method}",
        )
        selected = inputs[selected_method]
        comparison = selected["comparison"]
        if tf_method == "ORA":
            regions = selected["regions"]
            if not regions:
                if comparison:
                    st.warning("이 Comparison은 등록되어 있지만 선택할 수 있는 Venn 영역 결과 파일이 없습니다. DEG Venn Diagram에서 결과를 확인하거나 다시 실행해 주세요.")
                else:
                    st.info("먼저 선택한 분석 결과에서 DEG 분석을 실행하세요.")
                st.stop()
            deg_filter = st.selectbox("Comparison 영역" if comparison else "DEG 결과", list(regions), key=f"tf_deg_filter_{workspace_scope}_{selected_method}")
            result_path = selected["directory"] / "transcription_factor" / "ora" / deg_filter / "transcription_factor_results.zip"
            input_path = regions[deg_filter] if comparison else selected["original"]
        else:
            result_path = selected["directory"] / "transcription_factor" / "transcription_factor_results.zip"
            input_path = selected["original"]
        try:
            raw = input_path.read_bytes()
        except OSError as exc:
            st.error(f"선택한 결과 파일을 읽을 수 없습니다: {exc}")
            st.stop()
    else:
        st.info("등록된 분석 결과가 없습니다. Statistical analysis 또는 DEG Venn 분석을 먼저 실행하세요.")

    if raw is not None:
        try:
            frame = pd.read_csv(io.BytesIO(raw))
        except (ValueError, UnicodeError) as exc:
            st.error(f"CSV를 읽을 수 없습니다: {exc}")
            st.stop()
        gene_column = "SYMBOL"
        statistic_column = "stat"
        required = ((gene_column, statistic_column) if tf_method == "ULM"
                    else () if comparison else (gene_column, "padj", "log2FoldChange"))
        missing = [column for column in required if column not in frame.columns]
        if missing:
            st.error(f"선택한 분석 결과에 필수 열이 없습니다: {', '.join(missing)}.")
            st.stop()
        st.dataframe(frame.head(10), use_container_width=True)
        if comparison:
            st.info("선택한 Comparison 영역을 ORA 분석 대상으로 사용합니다. 배경 파일은 백엔드의 이 워크스페이스 안에 준비해 주세요.")
            st.code(f"mrna/csv-files/output/{selected_method}/merged_results_{selected_method}.csv", language="text")
            st.caption("배경 파일에는 SYMBOL, padj, log2FoldChange 열이 필요합니다. 유효한 전체 SYMBOL이 배경이 되며, 선택한 영역의 SYMBOL을 모두 포함하고 그보다 커야 합니다.")
        parameter_scope = f"{workspace_scope}_{tf_method}_{selected_method}_{deg_filter}"
        organism = st.selectbox("생물종", ["human", "mouse"], key=f"tf_organism_{parameter_scope}")
        minimum = st.number_input("TF당 최소 매칭 표적 수", min_value=3, max_value=100, value=5, key=f"tf_minimum_{parameter_scope}")
        if tf_method == "ULM":
            st.caption("중복 symbol은 stat 절댓값이 가장 큰 행을 사용합니다. 결측값과 무한값은 제외합니다.")
        elif not comparison:
            st.caption("저장된 DEG를 사용합니다. 배경은 원본에서 padj와 log2FoldChange가 유효한 고유 SYMBOL입니다. 최소 표적 수는 배경과의 매칭 기준입니다.")

with run_tab:
    if raw is None:
        st.info("Configure에서 입력 데이터를 선택하세요.")
    else:
        if st.button("Run Transcription Factor", type="primary"):
            with st.spinner("Commercial CollecTRI 네트워크 조회 및 TF 활성 분석 중…"):
                try:
                    workspaceid = Path(st.session_state["workspace"]).name
                    response = requests.post(
                        endpoint,
                        data={"workspaceid": workspaceid, "method": selected_method,
                              "organism": organism, "min_targets": minimum,
                              "tf_method": tf_method, "deg_filter": deg_filter},
                        timeout=600,
                    )
                    if response.ok:
                        result_path.parent.mkdir(parents=True, exist_ok=True)
                        with zipfile.ZipFile(io.BytesIO(response.content)) as archive:
                            for name in ("tf_activity.csv", "tf_ora.csv", "collectri_commercial.csv", "metadata.json", "resource_licenses.json"):
                                if name in archive.namelist():
                                    (result_path.parent / name).write_bytes(archive.read(name))
                        result_path.write_bytes(response.content)
                        st.success("분석 결과를 저장했습니다. Result와 Download 탭에서 확인하세요.")
                    else:
                        st.error(f"분석 실패: {response.text}")
                except requests.RequestException as exc:
                    st.error(f"백엔드 연결 실패: {exc}")


with result_tab:
    result = result_path.read_bytes() if result_path is not None and result_path.is_file() else None
    if result:
        with zipfile.ZipFile(io.BytesIO(result)) as archive:
            metadata = json.loads(archive.read("metadata.json"))
            is_ora = metadata.get("tf_method") == "ORA"
            table = pd.read_csv(archive.open("tf_ora.csv" if is_ora else "tf_activity.csv"))
        st.subheader("TF ORA results" if is_ora else "TF activity results")
        if is_ora:
            st.caption(f"{metadata['organism']} · DEG {metadata['deg_genes']:,}개 · 배경 {metadata['background_genes']:,}개 · {metadata['deg_filter']}")
            st.write("DEG에 표적이 풍부한 TF를 찾습니다. 활성 증가·감소를 뜻하지 않습니다. 단측 Fisher 검정 및 TF 간 BH 보정을 사용합니다.")
        else:
            st.caption(f"최근 실행 결과 · {metadata['organism']} · stat · 매칭 유전자 {metadata['matched_genes']:,}개")
            st.write("양수 활성은 비교 방향에서 활성 증가, 음수는 감소를 시사합니다. TF 발현량 자체를 의미하지 않습니다. padj는 TF 간 BH 보정값입니다.")
        cutoff = st.slider("표시할 adjusted p-value 상한", 0.0, 1.0, 0.05, 0.01)
        shown = table[table.padj <= cutoff]
        st.dataframe(shown, use_container_width=True, hide_index=True)
        if not shown.empty:
            metric = "fold_enrichment" if is_ora else "activity"
            top = shown.assign(magnitude=shown[metric].abs()).nlargest(30, "magnitude").sort_values(metric)
            st.bar_chart(top.set_index("TF")[[metric]], horizontal=True)
        else:
            st.info("현재 기준에 해당하는 TF가 없습니다.")
    else:
        st.info("Run에서 분석을 실행하세요.")

with download_tab:
    if result:
        st.download_button("Download results + commercial network (ZIP)", result, "transcription_factor_results.zip", "application/zip")
    else:
        st.info("분석 완료 후 결과를 다운로드할 수 있습니다.")
st.markdown("자료: [CollecTRI](https://doi.org/10.1093/nar/gkad841) · [decoupler](https://decoupler.scverse.org/) · [OmniPath 이용 조건](https://omnipathdb.org/)")
st.caption("CollecTRI 조회는 commercial로 고정됩니다. 포함된 원천 자료의 저작자 표시와 이용 조건을 유지해야 합니다.")
