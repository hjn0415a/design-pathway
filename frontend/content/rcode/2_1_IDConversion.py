import streamlit as st
from pathlib import Path
import requests
import pandas as pd
import shutil
from src.common.upload import csv_upload
from src.common.analysis_parameters import load_parameters

def _already_converted_reason(df: pd.DataFrame) -> str | None:
    """같은 파일에 ID Conversion을 반복 실행해 컬럼이 중복으로 쌓였는지 확인합니다.

    원본 CSV도 처음부터 ENSEMBL/SYMBOL/gene_type을 함께 포함하는 경우가 많으므로
    "ID 타입 컬럼이 여러 개"라는 것만으로는 판단하지 않고, 실제로 같은 컬럼명이
    중복된 경우(반복 실행 시 발생하는 증상)만 차단합니다.
    """
    if df.columns.duplicated().any():
        dup_names = sorted(set(df.columns[df.columns.duplicated()]))
        return f"중복된 컬럼이 있습니다: {', '.join(dup_names)}"

    return None


def render_id_conversion(params):

    st.markdown("## ID Conversion")

    FASTAPI_ID_CONVERSION = "http://design-pathway-backend:8000/api/idconversion"

    # 1. 분석할 CSV 파일 선택
    csv_dir = Path(st.session_state.workspace_analysis, "csv-files")
    csv_files = [f.name for f in csv_dir.glob("*.csv") if f.name != "id_conversion_result.csv"]
    result_dir = csv_dir / "id_conversion"
    parameters_path = result_dir / "parameters.json"
    saved_parameters = load_parameters(parameters_path)
    selected_csv_name = None

    # Create tabs for Configure, Run, Result, Download
    tab1, tab2, tab3, tab4 = st.tabs(["Configure", "Run", "Result", "Download"])

    id_conversion_payload = None

    with tab1:
        st.markdown("### Configure ID Conversion Parameters")
        st.info("하나의 ID가 여러개의 ID로 conversion이 될 수 있습니다. 이 경우 첫 번째 ID로만 변환이 됩니다.")
        do_id_conversion = st.checkbox("🔄 ID Conversion을 실행하시겠습니까?", value=bool(saved_parameters), help="ID 변환이 필요하지 않다면 체크를 해제하세요.")
        if do_id_conversion:
            st.caption("ℹ️ ID 변환할 CSV 파일을 선택해주세요.")
            selected_csv_name = st.selectbox(
                "Select a CSV file for ID conversion",
                csv_files,
                index=csv_files.index(saved_parameters["csv_filename"]) if saved_parameters.get("csv_filename") in csv_files else None,
                placeholder="Select a file...",
            )
        
            if selected_csv_name:
                selected_csv_path = csv_dir / selected_csv_name
                try:
                    df = pd.read_csv(selected_csv_path)
                    st.markdown("#### CSV Preview")
                    st.dataframe(df)

                    already_converted_reason = _already_converted_reason(df)
                    if already_converted_reason:
                        st.warning(
                            f"⚠️ 이 파일은 이미 ID Conversion이 적용된 것으로 보여 재실행을 막았습니다. "
                            f"({already_converted_reason}) 원본(변환 전) CSV를 선택해주세요."
                        )
                        st.stop()

                    # Input ID Type 선택
                    st.markdown("#### Input ID Type")
                    from_type = st.selectbox(
                        "Select the input ID type",
                        ["ENSEMBL", "ENTREZID", "SYMBOL", "TAIR", "ENSEMBLPROT", "UNIPROT"],
                        index=["ENSEMBL", "ENTREZID", "SYMBOL", "TAIR", "ENSEMBLPROT", "UNIPROT"].index(saved_parameters.get("from_type", "ENSEMBL")) if saved_parameters.get("from_type", "ENSEMBL") in ["ENSEMBL", "ENTREZID", "SYMBOL", "TAIR", "ENSEMBLPROT", "UNIPROT"] else 0,
                        help="CSV의 ID 열 이름은 선택한 타입과 같아야 합니다. UniProt accession은 UNIPROT을 선택하세요. (예: P04637)"
                    )
                
                    # 종 선택
                    st.markdown("#### Species")
                    species_options = {
                        "Human": "org.Hs.eg.db",
                        "Mouse": "org.Mm.eg.db",
                        "Pig (Sus scrofa)": "org.Ss.eg.db",
                        "chicken": "org.Gg.eg.db",
                        "Arabidopsis": "org.At.tair.db",
                        "chicken": "org.Gg.eg.db",
                    }
                    selected_species = st.selectbox(
                        "Select species",
                        list(species_options.keys()),
                        index=list(species_options.values()).index(saved_parameters.get("Species")) if saved_parameters.get("Species") in species_options.values() else 0,
                        help="Select the organism for ID conversion"
                    )
                    user_species_pkg = species_options[selected_species]
                    st.info(f"Selected species package: {user_species_pkg}")
                    # Output ID Types 선택
                    st.markdown("#### Output ID Types")
                    all_output_types = ["ENTREZID", "SYMBOL", "ENSEMBL", "ENSEMBLPROT"]
                    existing_columns = set(df.columns)
                    excluded_types = [t for t in all_output_types if t in existing_columns]
                    available_types = [t for t in all_output_types if t not in existing_columns]
                    if excluded_types:
                        st.caption(
                            f"ℹ️ 이미 컬럼으로 존재하는 ID 타입은 중복 생성을 막기 위해 선택지에서 제외했습니다: "
                            f"{', '.join(excluded_types)}"
                        )
                    to_types = st.multiselect(
                        "Select the ID types to convert to",
                        available_types,
                        default=[value for value in saved_parameters.get("to_types", ["ENTREZID"]) if value in available_types],
                        help="Select one or more ID types to convert to"
                    )
               
                    id_conversion_payload = {
                        "csv_path": str(selected_csv_path),
                        "from_type": from_type,
                        "to_types": to_types,
                        "selected_species": user_species_pkg
                    }
                    # 저장 버튼
                    if st.button("💾 Save Configuration", key="save_config"):
                        st.session_state.id_conversion_config = id_conversion_payload
                        st.success("✅ Configuration saved successfully!")
                except Exception as e:
                    st.error(f"Error reading CSV: {str(e)}")
            else:
                st.info("ID conversion을 실행할 때 하나의 ID가 여러 ID로 conversion이 되면 첫번째 ID로만 변환이 됩니다.")

    with tab2:
        st.markdown("### Run ID Conversion")

        config = st.session_state.get("id_conversion_config")
        # 지금 Configure 탭에서 "선택된" 파일(live)을 최우선으로 삼습니다.
        # config["csv_path"]는 "💾 Save Configuration"을 눌렀을 때만 갱신되므로,
        # 드롭다운만 바꾸고 저장을 안 누르면 이전 파일 기준으로 남아있던 버그가 있었습니다.
        active_csv_name = selected_csv_name or (Path(config["csv_path"]).name if config else None)
        if active_csv_name:
            candidate_result_path = result_dir / active_csv_name
            st.session_state["id_conversion_result"] = (
                str(candidate_result_path) if candidate_result_path.is_file() else None
            )
        else:
            st.session_state["id_conversion_result"] = None

        is_stale = config != id_conversion_payload

        if not config:
            st.warning("아직 설정을 저장하지 않았습니다. Run 전에 'Save Configuration'을 눌러주세요.")
        elif is_stale:
            st.warning("Configure 탭에서 설정이 저장된 값과 달라졌습니다. Run 전에 'Save Configuration'을 다시 눌러주세요.")
        else:
            st.info(f"""
            **Configuration:**
            - CSV File: {Path(config['csv_path']).name}
            - Input ID Type: {config['from_type']}
            - Species: {config['selected_species']}
            - Output ID Types: {', '.join(config['to_types'])}
            """)

            run_blocked_reason = None
            try:
                current_df = pd.read_csv(config["csv_path"])
                run_blocked_reason = _already_converted_reason(current_df)
                if not run_blocked_reason:
                    overlapping_types = [t for t in config["to_types"] if t in current_df.columns]
                    if overlapping_types:
                        run_blocked_reason = (
                            f"선택한 Output ID Types 중 이미 컬럼으로 존재하는 항목이 있습니다: "
                            f"{', '.join(overlapping_types)}"
                        )
            except Exception:
                pass
            if run_blocked_reason:
                st.error(
                    f"⚠️ 이 파일은 이미 ID Conversion이 적용된 것으로 보여 재실행을 막았습니다. "
                    f"({run_blocked_reason}) Configure 탭에서 원본(변환 전) CSV를 선택하거나 Output ID Types를 다시 설정해주세요."
                )

            if st.button("🚀 Start ID Conversion", key="run_conversion", disabled=bool(run_blocked_reason)):
                with st.spinner("Converting IDs..."):
                    try:
                        payload = {
                            "csv_path": config['csv_path'],
                            "from_type": config['from_type'],
                            "Species": config['selected_species'],
                            "to_types": ",".join(config['to_types'])
                        }
                        response = requests.post(
                            FASTAPI_ID_CONVERSION,
                            data=payload
                        )
                    
                        if response.status_code == 200:
                            result_dir.mkdir(parents=True, exist_ok=True)
                            archive_path = result_dir / "id_conversion_result.zip"
                            archive_path.write_bytes(response.content)
                            try:
                                shutil.unpack_archive(
                                    str(archive_path),
                                    extract_dir=str(result_dir),
                                )
                            finally:
                                archive_path.unlink(missing_ok=True)
                            restored = load_parameters(result_dir / "parameters.json")
                            result_path = result_dir / Path(restored["csv_filename"]).name
                            shutil.copy2(result_path, config["csv_path"])
                            st.session_state.id_conversion_result = str(result_path)
                            st.success("✅ ID conversion completed successfully!")
                        else: # <--- 반드시 else로 묶어야 함
                            st.error(f"❌ Server error: {response.text}")
                    except requests.exceptions.RequestException as e:
                        st.error(f"❌ Connection error: {e}")

    with tab3:
        st.markdown("### Conversion Result")
    
        if not st.session_state.get("id_conversion_result"):
            if csv_files:
                legacy_result = st.selectbox(
                    "기존 ID Conversion 결과로 확인할 CSV",
                    [csv_dir / name for name in csv_files],
                    format_func=lambda path: path.name,
                    key=f"legacy_id_conversion_result_{st.session_state.workspace_analysis}",
                )
                try:
                    st.dataframe(pd.read_csv(legacy_result), use_container_width=True)
                    st.caption("이 결과는 parameters.json 도입 전에 생성되어 당시 파라미터는 복원할 수 없습니다.")
                except Exception as exc:
                    st.error(f"Error reading result: {exc}")
            else:
                st.info("Run the ID conversion in the 'Run' tab to see results.")
        else:
            result_path = Path(st.session_state.id_conversion_result)
            if result_path.exists():
                try:
                    df_result = pd.read_csv(result_path)
                    st.markdown(f"#### Result: {result_path.name}")
                    st.dataframe(df_result)
                    st.caption(f"Total rows: {len(df_result)}")
                except Exception as e:
                    st.error(f"Error reading result: {str(e)}")
            else:
                st.info("Result file not found.")

    with tab4:
        st.markdown("### Download Results")
    
        if not st.session_state.get("id_conversion_result"):
            if csv_files:
                legacy_download = st.selectbox(
                    "다운로드할 기존 CSV",
                    [csv_dir / name for name in csv_files],
                    format_func=lambda path: path.name,
                    key=f"legacy_id_conversion_download_{st.session_state.workspace_analysis}",
                )
                st.download_button(
                    label=f"📥 Download {legacy_download.name}",
                    data=legacy_download.read_bytes(),
                    file_name=legacy_download.name,
                    mime="text/csv",
                )
            else:
                st.info("Run the ID conversion in the 'Run' tab to download results.")
        else:
            result_path = Path(st.session_state.id_conversion_result)
            if result_path.exists():
                with open(result_path, "rb") as f:
                    st.download_button(
                        label="📥 Download ID Conversion Result (CSV)",
                        data=f.read(),
                        file_name=result_path.name,
                        mime="text/csv"
                    )
                st.success("✅ Click the button above to download the converted IDs.")
            else:
                st.info("Result file not found. Please run the ID conversion first.")
