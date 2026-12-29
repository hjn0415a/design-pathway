from pathlib import Path
import shutil

import pandas as pd
import requests
import streamlit as st

from src.common.analysis_parameters import load_parameters



def render_filtering(params):

    st.markdown("## Expression Filtering")
    st.caption(
        "통계 분석 전에 저발현 유전자를 제거합니다. 원본 파일은 유지되고 필터링된 CSV가 새로 생성됩니다."
    )

    FASTAPI_EXPRESSION_FILTER = "http://design-pathway-backend:8000/api/expression-filter/"
    csv_dir = Path(st.session_state.workspace_analysis, "csv-files")
    csv_files = sorted(
        file.name for file in csv_dir.glob("*.csv")
        if not file.name.startswith("filtered_")
    )
    result_dir = csv_dir / "expression_filter"
    parameters_path = result_dir / "parameters.json"
    saved_parameters = load_parameters(parameters_path)
    selected_csv_name = None

    configure_tab, run_tab, result_tab, download_tab = st.tabs(
        ["Configure", "Run", "Result", "Download"]
    )

    filter_payload = None

    with configure_tab:
        st.markdown("### Configure Expression Filter")

        if not csv_files:
            st.info("먼저 File Upload 페이지에서 CSV 파일을 업로드해주세요.")
        else:
            selected_csv_name = st.selectbox(
                "분석할 CSV 파일",
                csv_files,
                index=csv_files.index(saved_parameters["source_filename"]) if saved_parameters.get("source_filename") in csv_files else None,
                placeholder="Select a file...",
            )

            if selected_csv_name:
                selected_csv_path = csv_dir / selected_csv_name
                try:
                    raw_df = pd.read_csv(selected_csv_path, header=None)
                    if raw_df.shape[0] < 3 or raw_df.shape[1] < 2:
                        st.error(
                            "샘플명 행, 그룹 행, 유전자 데이터 행이 포함된 CSV가 필요합니다."
                        )
                    else:
                        group_values = raw_df.iloc[1, 1:]
                        valid_samples = group_values.notna() & group_values.astype(str).str.strip().ne("")
                        sample_count = int(valid_samples.sum())
                        gene_count = len(raw_df) - 2

                        st.markdown("#### Input Summary")
                        metric_columns = st.columns(2)
                        metric_columns[0].metric("Samples", sample_count)
                        metric_columns[1].metric("Genes", gene_count)

                        preview_df = raw_df.iloc[1:].copy()
                        preview_df.columns = raw_df.iloc[0]
                        st.dataframe(preview_df.head(10), use_container_width=True)

                        min_expression = st.number_input(
                            "Minimum expression value",
                            value=float(saved_parameters.get("min_expression", 10.0)),
                            step=1.0,
                            help="각 유전자의 샘플 값이 이 값 이상이면 발현된 샘플로 계산합니다.",
                        )
                        min_samples = st.number_input(
                            "Minimum number of samples",
                            min_value=1,
                            max_value=max(sample_count, 1),
                            value=min(int(saved_parameters.get("min_samples", 3)), max(sample_count, 1)),
                            step=1,
                            help="최소 발현값 조건을 만족해야 하는 샘플 수입니다.",
                        )

                        filter_payload = {
                            "file_path": str(selected_csv_path),
                            "file_name": selected_csv_name,
                            "min_expression": float(min_expression),
                            "min_samples": int(min_samples),
                        }
                        if st.button("💾 Save Configuration", use_container_width=True):
                            st.session_state["expression_filter_config"] = filter_payload
                            st.success("설정이 저장되었습니다. Run 탭에서 필터링을 실행해주세요.")
                except Exception as exc:
                    st.error(f"CSV 파일을 읽는 중 오류가 발생했습니다: {exc}")

    with run_tab:
        st.markdown("### Run Expression Filtering")

        config = st.session_state.get("expression_filter_config")
        # 지금 Configure 탭에서 "선택된" 파일(live)을 최우선으로 삼습니다.
        # config["file_name"]은 "💾 Save Configuration"을 눌렀을 때만 갱신되므로,
        # 드롭다운만 바꾸고 저장을 안 누르면 이전 파일 기준으로 남아있던 버그가 있었습니다.
        active_csv_name = selected_csv_name or (config.get("file_name") if config else None)

        if active_csv_name:
            candidate_output_path = result_dir / f"filtered_{active_csv_name}"
            current_output_path = candidate_output_path if candidate_output_path.is_file() else None
        else:
            current_output_path = None

        st.session_state["expression_filter_output"] = current_output_path

        is_stale = config != filter_payload

        if not config:
            st.info("Configure 탭에서 필터 조건을 먼저 저장해주세요.")
        elif is_stale:
            st.warning("Configure 탭에서 설정이 저장된 값과 달라졌습니다. Run 전에 'Save Configuration'을 다시 눌러주세요.")
        else:
            st.info(
                f"File: {config['file_name']}  \n"
                f"Condition: expression ≥ {config['min_expression']:g} in at least "
                f"{config['min_samples']} sample(s)"
            )

            if st.button("🚀 Start Filtering", use_container_width=True):
                with st.spinner("발현 데이터 필터링 중..."):
                    try:
                        response = requests.post(
                            FASTAPI_EXPRESSION_FILTER,
                            data={
                                "selected_csv_path": config["file_path"],
                                "min_samples": str(config["min_samples"]),
                                "min_count": str(config["min_expression"]),
                            },
                            timeout=300,
                        )
                        if response.status_code == 200:
                            result_dir.mkdir(parents=True, exist_ok=True)
                            archive_path = result_dir / "expression_filter_result.zip"
                            archive_path.write_bytes(response.content)
                            try:
                                shutil.unpack_archive(
                                    str(archive_path),
                                    extract_dir=str(result_dir),
                                )
                            finally:
                                archive_path.unlink(missing_ok=True)
                            result = load_parameters(result_dir / "parameters.json")
                            output_filename = Path(result["output_filename"]).name
                            shutil.copy2(result_dir / output_filename, csv_dir / output_filename)
                            st.session_state["expression_filter_output"] = result_dir / output_filename
                            st.success(
                                f"필터링이 완료되었습니다: {result['filtered_gene_count']:,}개 유전자 유지"
                            )
                        else:
                            try:
                                detail = response.json().get("detail", response.text)
                            except ValueError:
                                detail = response.text
                            st.error(f"서버 오류: {detail}")
                    except requests.exceptions.RequestException as exc:
                        st.error(f"백엔드 연결 오류: {exc}")

    with result_tab:
        st.markdown("### Filtering Result")
        output_path = st.session_state.get("expression_filter_output")

        if not output_path or not output_path.is_file():
            st.info("Run 탭에서 필터링을 먼저 실행해주세요.")
        else:
            # parameters.json(마지막 실행 기록)에 기대지 않고, 지금 보고 있는 파일과
            # 그 원본 파일의 실제 행 수를 세어 계산합니다. 이렇게 하면 2group/3group을
            # 번갈아 봐도 항상 지금 보고 있는 파일 기준의 정확한 수치가 나옵니다.
            filtered_gene_count = max(len(pd.read_csv(output_path, header=None)) - 2, 0)
            source_name = output_path.name.removeprefix("filtered_")
            source_path = csv_dir / source_name
            if source_path.is_file():
                source_gene_count = max(len(pd.read_csv(source_path, header=None)) - 2, 0)
                removed_gene_count = source_gene_count - filtered_gene_count
                metric_columns = st.columns(3)
                metric_columns[0].metric("Input genes", f"{source_gene_count:,}")
                metric_columns[1].metric("Retained genes", f"{filtered_gene_count:,}")
                metric_columns[2].metric("Removed genes", f"{removed_gene_count:,}")
            else:
                st.caption(f"원본 파일({source_name})을 찾을 수 없어 Retained genes만 표시합니다.")
                st.metric("Retained genes", f"{filtered_gene_count:,}")

            filtered_df = pd.read_csv(output_path, header=None)
            preview_df = filtered_df.iloc[1:].copy()
            preview_df.columns = filtered_df.iloc[0]
            st.markdown(f"#### {output_path.name}")
            st.dataframe(preview_df, use_container_width=True)
            st.info(
                "Statistical Analysis 페이지에서 이 파일을 선택하면 동일한 유전자 집합으로 분석할 수 있습니다."
            )

    with download_tab:
        st.markdown("### Download Filtered Data")
        output_path = st.session_state.get("expression_filter_output")

        if not output_path or not output_path.is_file():
            st.info("Run 탭에서 필터링을 먼저 실행해주세요.")
        else:
            st.download_button(
                label=f"📥 Download {output_path.name}",
                data=output_path.read_bytes(),
                file_name=output_path.name,
                mime="text/csv",
                use_container_width=True,
            )
