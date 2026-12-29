import streamlit as st
from pathlib import Path
import requests
import pandas as pd
import shutil
from src.common.upload import csv_upload
from src.common.analysis_parameters import load_parameters
import io
import zipfile


def render_statistical_analysis(params):

    st.markdown("## Statistical Analysis (DESeq2)")

    FASTAPI_STATISTICAL_ANALYSIS = "http://design-pathway-backend:8000/api/statistical-analysis"
    ANALYSIS_CONFIG_KEY = "mrna_analysis_config"

    # 1. 분석할 CSV 파일 선택
    csv_dir = Path(st.session_state.workspace_analysis, "csv-files")
    csv_files = [f.name for f in csv_dir.glob("*.csv")]
    from src.common.tester_datasets import analysis_file_labels
    csv_labels = analysis_file_labels(csv_files, "mrna")
    output_dir = csv_dir / "output"
    parameter_files = [
        path for path in output_dir.glob("*/parameters.json")
        if any(path.parent.glob("merged_results_*.csv"))
    ]
    latest_parameters_path = max(parameter_files, key=lambda path: path.stat().st_mtime_ns) if parameter_files else None
    saved_parameters = load_parameters(latest_parameters_path) if latest_parameters_path else {}

    # Create tabs for Configure, Run, Result, Download
    tab1, tab2, tab3, tab4 = st.tabs(["Configure", "Run", "Result", "Download"])

    analysis_payload = None

    with tab1:
        st.markdown("### Configure Statistical Analysis Parameters")
        st.caption("ℹ️ 분석할 CSV 파일을 선택해주세요. 파일은 'File Upload' 탭에서 업로드할 수 있습니다.")
    
        selected_csv_name = st.selectbox(
            "Select a CSV file for analysis",
            csv_files,
            format_func=lambda name: csv_labels.get(name, name),
            index=csv_files.index(saved_parameters["file_name"]) if saved_parameters.get("file_name") in csv_files else None,
            placeholder="Select a file...",
        )

        if selected_csv_name:
            selected_csv_path = csv_dir / selected_csv_name
            try:
                # 1. 데이터 로드 및 프리뷰
                full_df = pd.read_csv(selected_csv_path, header=None)
            
                if len(full_df) < 2:
                    st.error("❌ 파일 형식이 올바르지 않습니다. 최소한 Sample ID와 Group 정보가 포함되어야 합니다.")
                else:
                    # 프리뷰 데이터 정리 (1행을 컬럼으로 설정)
                    preview_df = full_df.iloc[1:].copy()
                    preview_df.columns = full_df.iloc[0]
                    st.markdown("#### CSV Preview")
                    st.dataframe(preview_df.head(10))

                    # 2. 분석 옵션 설정 영역
                    st.divider() # 시각적 구분선
                    method_prefix = st.text_input("Method prefix (optional)", value=str(saved_parameters.get("method_prefix", "")), help="예: mrna, mirna, dataset1. 비워두면 기존 method 이름을 사용합니다.")
                    overwrite = st.checkbox("동일한 method의 기존 분석 및 후속 결과 덮어쓰기", value=bool(saved_parameters.get("overwrite", False)))
                    do_analysis = st.checkbox("🔄 Statistical analysis (DESeq2, edgeR, limma) 실행하시겠습니까?", value=bool(saved_parameters.get("do_analysis", True)))
                
                    control_group = "none"
                    data_type = "Count Data"
                    log_transform = "False"
                    independent_filtering = True
                    alpha = 0.1
                    batch_effect = False
                    metadata_name = ""
                    metadata_bytes = None
                    if do_analysis:
                        group_row = full_df.iloc[1, 1:].dropna().unique().tolist()
                        if group_row:
                            st.markdown("#### Select Control Group")
                            control_group = st.selectbox(
                                "Control Group (Reference)", 
                                group_row,
                                index=group_row.index(saved_parameters["control_group"]) if saved_parameters.get("control_group") in group_row else 0,
                                help="DESeq2 계산의 기준이 될 대조군을 선택하세요."
                            )

 
                        else:
                            st.warning("⚠️ 두 번째 행에서 유효한 그룹 정보를 찾을 수 없습니다.")
                        data_type = st.selectbox(
                            "분석하실 통계방법을 선택하세요",
                            ["DESeq2 (Count Data)", "limma", "limma-trend"],
                            index=["DESeq2 (Count Data)", "limma", "limma-trend"].index(saved_parameters.get("data_type", "DESeq2 (Count Data)")) if saved_parameters.get("data_type", "DESeq2 (Count Data)") in ["DESeq2 (Count Data)", "limma", "limma-trend"] else 0,
                            help="Count Data에는 DESeq2만 지원합니다. limma와 limma-trend는 정규화된 표현형 입력을 사용합니다."
                        )

                        if data_type == "DESeq2 (Count Data)":
                            batch_effect = st.checkbox("Batch effect를 보정하시겠습니까?", value=bool(saved_parameters.get("batch_effect", False)))
                            if batch_effect:
                                metadata_file = st.file_uploader("Sample metadata CSV", type="csv")
                                if metadata_file:
                                    metadata_df = pd.read_csv(metadata_file)
                                    st.dataframe(metadata_df.head(10))
                                    metadata_name = metadata_file.name
                                    metadata_bytes = metadata_file.getvalue()
                        else:
                            # limma / limma-trend는 DESeq2 방식의 batch-effect 보정 UI와 metadata upload를 사용하지 않는다.
                            batch_effect = False
                            metadata_name = ""
                            metadata_bytes = None

                        if data_type == "Normalized Data":
                            st.info("⚠️ limma-trend는 정규화된 값(FPKM/TMM)을 분석하는데 주로 사용합니다. 이는 샘플 간 라이브러리 크기 차이가 크지 않다는 가정하에 통계적 유의성을 검토함을 의미합니다. 지금 베타버전으로 안정성 테스트 진행중입니다.")
                        has_advanced_values = (
                            saved_parameters.get("independent_filtering", True) is not True
                            or float(saved_parameters.get("alpha", 0.1)) != 0.1
                            or bool(saved_parameters.get("log_transform", False))
                        )
                        if st.toggle("Advanced Parameters", value=has_advanced_values):
                            if data_type == "DESeq2 (Count Data)":
                                filtering_col, alpha_col = st.columns(2)
                                with filtering_col:
                                    independent_filtering = st.selectbox(
                                        "Independent filtering", options=[True, False],
                                        index=0 if bool(saved_parameters.get("independent_filtering", True)) else 1,
                                        help="낮은 평균 count의 유전자를 다중검정 보정에서 제외합니다. 해제하면 이 필터링 없이 padj를 계산합니다."
                                    )
                                with alpha_col:
                                    alpha = st.number_input(
                                        "Alpha (FDR)", min_value=0.001, max_value=0.999,
                                        value=float(saved_parameters.get("alpha", 0.1)), step=0.01, format="%.3f",
                                        help="DESeq2 results()의 유의수준입니다. Independent filtering은 이 alpha에서 유의한 유전자 수를 최대화하도록 필터 기준을 정합니다. 기본값은 0.1입니다."
                                    )
                            log_transform = st.toggle(
                                "Log2 Transform 적용 하시겠습니까?", value=bool(saved_parameters.get("log_transform", False)),
                                help="업로드하신 데이터에 log2 변환을 적용하시겠습니까?"
                            )
                    else:
                        st.info("💡 통계 분석을 진행하지 않고 기본 처리만 진행합니다.")

            



                
                    analysis_payload = {
                        "do_analysis": do_analysis,
                        "file_path": str(selected_csv_path),
                        "file_name": selected_csv_name,
                        "control_group": control_group,
                        "data_type": data_type,
                        "log_transform": log_transform,
                        "method_prefix": method_prefix.strip(),
                        "overwrite": overwrite,
                        "independent_filtering": independent_filtering,
                        "alpha": alpha,
                        "batch_effect": batch_effect,
                        "metadata_name": metadata_name,
                        "metadata_bytes": metadata_bytes
                    }
                    # 3. Save Configuration 버튼
                    if st.button("💾 Save Configuration", use_container_width=True,
                                 disabled=batch_effect and metadata_bytes is None):
                        # 세션 상태에 설정값 저장
                        st.session_state[ANALYSIS_CONFIG_KEY] = analysis_payload
                        st.success(f"✅ 설정이 저장되었습니다! 'Run' 탭으로 이동하여 분석을 시작하세요.")
                    


            except Exception as e:
                st.error(f"Error reading CSV: {str(e)}")
    

    with tab2:    
         st.markdown("### Run Statistical Analysis")
         st.session_state["statistical_analysis_output_dir"] = str(output_dir)
         config = st.session_state.get(ANALYSIS_CONFIG_KEY)
         is_stale = config != analysis_payload
         if config is None:
             st.warning("아직 설정을 저장하지 않았습니다. Run 전에 'Save Configuration'을 눌러주세요.")
         elif is_stale:
             st.warning("Configure 탭에서 설정이 저장된 값과 달라졌습니다. Run 전에 'Save Configuration'을 다시 눌러주세요.")
         else:
            st.info(f"""Configuration loaded.
                    File: {config['file_name']}
                    Analysis: {'Yes' if config['do_analysis'] else 'No'}
                    Control Group: {config['control_group']}
                    Prefix: {config.get('method_prefix') or '(none)'}""")

            if config['do_analysis'] and config['data_type'] == "DESeq2 (Count Data)":
                st.caption(
                    f"Independent filtering: {'On' if config.get('independent_filtering', True) else 'Off'} · "
                    f"Alpha (FDR): {config.get('alpha', 0.1):.3f}"
                )

            if st.button("🚀 Start Analysis", use_container_width=True):
                with st.spinner("분석을 진행 중입니다.."):
                    try:
                        payload = {
                            "do_analysis": str(config["do_analysis"]),
                            "selected_csv_path": config['file_path'],
                            "control_group": config['control_group'],
                            "data_type": config['data_type'],
                            "log_transform": str(config['log_transform']),
                            "method_prefix": config.get("method_prefix", ""),
                            "overwrite": config.get("overwrite", False),
                            "independent_filtering": str(config.get("independent_filtering", True)),
                            "alpha": str(config.get("alpha", 0.1)),
                            "batch_effect": str(config['batch_effect'])
                        }
                        files = None
                        if config['batch_effect']:
                            files = {"metadata_file": (config['metadata_name'], config['metadata_bytes'], "text/csv")}
                        response = requests.post(
                            FASTAPI_STATISTICAL_ANALYSIS,
                            data=payload,
                            files=files,
                            stream=True)
                    
                        if response.status_code == 200:
                            output_dir = csv_dir / "output"
                            # 이번에 받은 method만 교체하고 다른 분석 결과는 보존합니다.
                            with zipfile.ZipFile(io.BytesIO(response.content)) as archive:
                                methods = {name.split('/')[0] for name in archive.namelist() if '/' in name}
                            for method in methods:
                                if (output_dir / method).is_dir():
                                    shutil.rmtree(output_dir / method)
                            output_dir.mkdir(parents=True, exist_ok=True)
                            download_path = output_dir / "statistical_analysis.zip"


                            # ZIP 파일 저장
                            download_path.write_bytes(response.content)
                            shutil.unpack_archive(str(download_path), extract_dir=str(output_dir))

                            # deg.zip 파일 삭제
                            if download_path.exists():
                                download_path.unlink()

                            st.success("✅ Statistical analysis generated successfully!")
                        else:
                            st.error(f"❌ Server error: {response.text}")
                    except requests.exceptions.RequestException as e:
                        st.error(f"❌ Connection error: {e}")
                    
    with tab3:
        st.markdown("### Statistical Analysis Results")

        output_dir = Path(st.session_state["statistical_analysis_output_dir"])
        if output_dir.exists() and output_dir.is_dir():
                # 2. output 폴더 안의 하위 폴더 리스트 가져오기
                sub_dirs = [d for d in output_dir.iterdir() if d.is_dir()]
            
                if sub_dirs:
                    # 사용자가 폴더를 선택할 수 있게 Selectbox 생성
                    dir_names = [d.name for d in sub_dirs]
                    selected_dir_name = st.selectbox("조회할 분석 결과 폴더를 선택하세요:", dir_names)
                
                    # 선택된 폴더 경로 설정
                    selected_result_dir = output_dir / selected_dir_name
                    result_files = list(selected_result_dir.glob("*.csv")) # CSV만 필터링
                
                    if result_files:
                        for file in result_files:
                            st.markdown(f"#### 📄 {file.name}")
                            try:
                                df = pd.read_csv(file)
                                st.dataframe(df, use_container_width=True)
                            except Exception as e:
                                st.error(f"{file.name} 파일을 읽는 중 오류 발생: {e}")
                    else:
                        st.info(f"'{selected_dir_name}' 폴더 안에 CSV 파일이 없습니다.")
                else:
                    st.info("output 폴더 내에 분석 결과 폴더가 존재하지 않습니다.")
        else:
            st.warning("output 폴더가 아직 생성되지 않았습니다. 분석을 먼저 실행해주세요.")

    with tab4:
        st.markdown("### 📥 Download Statistical Analysis Results")
        output_dir = Path(st.session_state["statistical_analysis_output_dir"])
        if output_dir.exists() and output_dir.is_dir():
                # 1. 하위 폴더 리스트 확보
                sub_dirs = [d for d in output_dir.iterdir() if d.is_dir()]
            
                if sub_dirs:
                    dir_names = [d.name for d in sub_dirs]
                    selected_dir_name = st.selectbox("압축 다운로드할 폴더를 선택하세요:", dir_names)
                
                    target_path = output_dir / selected_dir_name
                
                    # 2. 메모리 상에서 압축 파일 생성 (서버에 파일을 남기지 않음)
                    # 파일이 너무 크다면 서버 부하가 생길 수 있으므로 주의!
                    buf = io.BytesIO()
                
                    # shutil.make_archive는 파일로 저장하므로, 임시 파일을 만들거나 zipfile 사용
                    # 여기서는 가장 직관적인 zipfile 방식을 사용합니다.

                    def create_zip(path):
                        buffer = io.BytesIO()
                        with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as z:
                            for file in path.rglob("*"): # 하위 모든 파일 탐색
                                if file.is_file():
                                    z.write(file, arcname=file.relative_to(path))
                        return buffer.getvalue()

                    # 3. 다운로드 버튼 실행
                    st.info(f"'{selected_dir_name}' 폴더 내의 모든 결과를 압축하여 다운로드합니다.")
                
                    zip_data = create_zip(target_path)
                
                    st.download_button(
                        label=f"🎁 {selected_dir_name} 폴더 전체 다운로드 (.zip)",
                        data=zip_data,
                        file_name=f"{selected_dir_name}.zip",
                        mime="application/zip"
                    )
                else:
                    st.info("출력된 폴더가 없습니다.")
        else:
            st.warning("output 폴더를 찾을 수 없습니다.")
