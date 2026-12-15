import os
import streamlit as st
import pandas as pd
import requests
import shutil
import tempfile
from pathlib import Path

from src.common.common import page_setup
from src.common.analysis_parameters import load_parameters

# ----------------- 기본 설정 -----------------
params = page_setup()
st.title("🧬 GSEA GO Analysis")

FASTAPI_GSEGO = os.getenv("FASTAPI_GSEGO", "http://design-pathway-backend:8000/api/gsego")


def extract_result_archive(response: requests.Response, output_dir: Path) -> None:
    """Extract a backend result ZIP and verify its GSEGO artifacts."""
    output_dir.mkdir(parents=True, exist_ok=True)
    archive_path = output_dir / "result.zip"
    archive_path.write_bytes(response.content)
    try:
        shutil.unpack_archive(str(archive_path), extract_dir=str(output_dir))
    finally:
        archive_path.unlink(missing_ok=True)
    if not any(output_dir.glob("*_gse_*.rds")) or not (output_dir / "parameters.json").is_file():
        raise ValueError("Result archive did not include the GSEGO results and parameters.json.")
PPATENS_ORGDB = "Ppatens"

# ----------------- 메인 탭 -----------------
main_tabs = st.tabs(["🧬 GSEA GO Analysis"])
gsea_tab = main_tabs[0]

with gsea_tab:
    sub_tabs = st.tabs(["⚙️ Configure", "🚀 Run", "📊 Result", "⬇️ Download"])
    configure_tab, run_tab, result_tab, download_tab = sub_tabs

    # ----------------- Configure -----------------
    with configure_tab:
        id_map_table = {
        "org.At.tair.db": "TAIR",
        "org.Hs.eg.db": "ENTREZID",
        "org.Mm.eg.db": "ENTREZID",
        "org.Ss.eg.db": "ENTREZID",
        "org.Rn.eg.db": "ENTREZID",
        "org.Dr.eg.db": "ENTREZID",
        "org.Gg.eg.db": "ENTREZID",
        "org.Ce.eg.db": "WORMBASE",
        PPATENS_ORGDB: "GENE",
        "Ccamphora": "GENE",
        "Sthermophilus_ASCC1275": "GENE",
        "Paralichthys_olivaceus": "ENTREZID",
        }
        analysis_info_path = Path(st.session_state.workspace_analysis) / "csv-files" / "output" / "analysis_info.csv"
        method_options = []
        selected_method = None

        if analysis_info_path.exists():
            try:
                info_df = pd.read_csv(analysis_info_path)
                # 'analysis_type' 컬럼에서 wald, LRT 추출
                if "analysis_type" in info_df.columns:
                    method_options = [
                        m for m in info_df["analysis_type"].dropna().unique().tolist() 
                        if m != "LRT"]
                else:
                    st.warning("analysis_info.csv에 'analysis_type' 컬럼이 없습니다.")
            except Exception as e:
                st.warning(f"analysis_info.csv를 읽는 중 오류: {e}")
        else:
            # 💡 파일이 없으면 경고 후 실행을 완전히 중단합니다.
            st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요. (analysis_info.csv 파일이 존재하지 않습니다.)")
            st.stop()

        st.info("GSEA GO 분석은 Statistical analysis 분석이 완료된 후에 실행할 수 있습니다. Statistical analysis를 먼저 완료해주세요.")
        if method_options:
            def format_func(option):
                if option.startswith("wald_"):
                    return f"Two groups: {option.replace('wald_', '').replace('_', ' ')}"
                return option

            selected_method = st.selectbox("분석 방법 선택", method_options, format_func=format_func, help="분석에 사용할 통계적 방법(two groups or more groups)을 선택합니다. 또는 업로드한 csv 파일명을 기준으로 선택합니다.")
            saved_parameters = load_parameters(
                Path(st.session_state.workspace_analysis) / "csv-files" / "output" /
                selected_method / "gsego" / "parameters.json"
            )
        else:
            # 💡 옵션 배열이 비어있어도 이후 코드가 진행되면 안 되므로 여기서도 중단합니다.
            st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요.")
            st.stop()    



        orgdb_options = ["org.Hs.eg.db", "org.Mm.eg.db", "org.Ss.eg.db", "org.At.tair.db", "org.Gg.eg.db", PPATENS_ORGDB, "Ccamphora", "Sthermophilus_ASCC1275", "Paralichthys_olivaceus"]
        org_db = st.selectbox("OrgDb", orgdb_options, index=orgdb_options.index(saved_parameters.get("orgdb", "org.Hs.eg.db")) if saved_parameters.get("orgdb", "org.Hs.eg.db") in orgdb_options else 0, key=f"gsego_orgdb_{selected_method}", format_func=lambda value: ({"Sthermophilus_ASCC1275": "Streptococcus thermophilus ASCC1275", "Paralichthys_olivaceus": "Olive flounder (Paralichthys olivaceus)"}.get(value, value)), help="분석 대상 생물종의 데이터베이스를 선택합니다. 광어는 NCBI GeneID를 사용합니다.")
        st.divider()
                
        if selected_method and org_db:
            st.info(f"Selected method: {selected_method}")
            
            # 1. 경로 설정 (analysis_info.csv가 있는 폴더의 하위 폴더로 접근)
            output_dir = analysis_info_path.parent
            target_csv_path = output_dir / selected_method / f"merged_results_{selected_method}.csv"
            
            if target_csv_path.exists():
                df = pd.read_csv(target_csv_path)
                
                # 2. 맵핑 테이블에서 필요한 target ID 타입 확인
                target_id_type = id_map_table.get(org_db)
                
                # 3. 컬럼 존재 여부 체크
                if target_id_type not in df.columns:
                    st.warning(f"⚠️ '{target_id_type}' 컬럼이 데이터에 없습니다. ID Conversion이 필요합니다.")
                    
                    # 여기에 ID Conversion 실행 버튼이나 로직 추가
                    if st.button(f"{target_id_type} 변환 실행"):
                        st.switch_page("content/rcode/2_1_IDConversion.py")
                else:
                    st.success(f"✅ '{target_id_type}' 컬럼이 확인되었습니다. 분석을 계속할 수 있습니다.")
                    st.dataframe(df)
            else:
                st.error(f"파일을 찾을 수 없습니다: {target_csv_path}")

        
        min_gs_size = st.number_input("Minimum gene set size", value=int(saved_parameters.get("min_gs_size", 10)), step=1, key=f"gsego_min_gs_{selected_method}", help="분석에 포함할 유전자 세트의 최소 크기를 설정합니다.")
        max_gs_size = st.number_input("Maximum gene set size", value=int(saved_parameters.get("max_gs_size", 1000)), step=10, key=f"gsego_max_gs_{selected_method}", help="분석에 포함할 유전자 세트의 최대 크기를 설정합니다.")
        pvalue_cutoff = st.number_input("P-ajusted value cutoff", value=float(saved_parameters.get("pvalue_cutoff", 0.9)), step=0.01, format="%.2f", key=f"gsego_pvalue_{selected_method}", help="유의미한 결과를 선별하기 위한 P-adjusted value 기준값을 설정합니다.")
        workspace = Path(st.session_state.workspace_analysis)
        output_dir = workspace / "csv-files" / "output" / selected_method / "gsego"

        # 선택된 CSV가 있을 때만 st.session_state에 저장
        gsego_payload = {
                "workspace": str(workspace),
                "method": selected_method,
                "orgdb": org_db,
                "min_gs_size": min_gs_size,
                "max_gs_size": max_gs_size,
                "pvalue_cutoff": pvalue_cutoff,
            }
        if st.button("💾 Save Configuration", key="save_gsego_configuration", use_container_width=True):
            st.session_state["gsego_params"] = gsego_payload
            st.success("Configuration saved.")

    # ----------------- Run -----------------
    with run_tab:
        if "gsego_params" in st.session_state:
            if st.button("🚀 Run GSEA GO Analysis"):
                payload = st.session_state["gsego_params"]

                with st.spinner("Running GSEA GO Analysis via FastAPI..."):
                    try:
                        response = requests.post(FASTAPI_GSEGO, json=payload, stream=False)

                        if response.status_code == 200:
                            if output_dir.exists():
                                shutil.rmtree(output_dir)
                            extract_result_archive(response, output_dir)

                            st.success("📦 GSEA GO results downloaded and unzipped successfully!")

                        else:
                            st.error(f"❌ Server error: {response.text}")
                    except (requests.exceptions.RequestException, ValueError, shutil.ReadError) as e:
                        st.error(f"Connection failed: {e}")
        else:
            st.info("Please complete DEG filtering first before running GSEA GO Analysis.")

    # # ----------------- Result -----------------
    with result_tab:
        if output_dir.exists():
            ontologies = ["BP", "CC", "MF"]
            ontology_tabs = st.tabs(ontologies)

            for ont_tab, ont in zip(ontology_tabs, ontologies):
                with ont_tab:
                    csv_file = output_dir / f"{selected_method}_gse_{ont}.csv"  # gsego_{ont}.svg → gse_{ont}.csv
                    st.markdown(f"### {ont} Ontology Results")

                    if csv_file.exists():
                        try:
                            df = pd.read_csv(csv_file)
                            if df.empty:
                                st.info("No enriched terms found for this ontology.")
                            else:
                                st.dataframe(df)  # 테이블로 출력
                        except Exception as e:
                            st.error(f"Failed to read CSV file: {e}")
                    else:
                        st.warning(f"No CSV found for {ont}")
        else:
            st.info("No GSEA GO results found. Please run the analysis first.")

    # # ----------------- Download -----------------
    with download_tab:
        if output_dir.exists() and any(output_dir.iterdir()):
            with tempfile.TemporaryDirectory() as tmpdir:
                zip_path = shutil.make_archive(os.path.join(tmpdir, "GSEA_GO_results"), "zip", output_dir)
                with open(zip_path, "rb") as f:
                    st.download_button(
                        label="⬇️ Download GSEA GO Results (ZIP)",
                        data=f,
                        file_name="GSEA_GO_results.zip",
                        mime="application/zip",
                    )
        else:
            st.info("No GSEA GO results available for download.")
