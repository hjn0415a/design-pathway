import os
import requests
import streamlit as st
from pathlib import Path
import pandas as pd
import tempfile
import shutil

from src.common.common import page_setup
from src.common.analysis_parameters import load_parameters

# 기본 설정
params = page_setup()
st.title("🧬 DEG Analysis")

FASTAPI_DEG = os.getenv("FASTAPI_DEG", "http://design-pathway-backend:8000/api/deg/")

# ----------------- 업로드된 CSV 확인 -----------------
if "workspace" not in st.session_state:
    st.warning("⚠️ Workspace not initialized. Please go to Upload tab first.")
    csv_files = []
else:
    pass



# ----------------- 메인 탭 -----------------
main_tabs = st.tabs(["🧬 DEG Filtering"])
deg_tab = main_tabs[0]

with deg_tab:
    sub_tabs = st.tabs(["⚙️ Configure", "🚀 Run", "📊 Result", "⬇️ Download"])
    configure_tab, run_tab, result_tab, download_tab = sub_tabs

    # ----------------- Configure -----------------
    with configure_tab:
        id_map_table = {
        "org.At.tair.db": "TAIR",
        "org.Hs.eg.db": "ENTREZID",
        "org.Mm.eg.db": "ENTREZID",
        "org.Ss.eg.db": "ENTREZID",
        "org.Gg.eg.db": "ENTREZID",
        "Ppatens": "GENE",
        "Ccamphora": "GENE",
        "Sthermophilus_ASCC1275": "GENE",
        "Paralichthys_olivaceus": "ENTREZID",
        }
        # analysis_info.csv 경로
        analysis_info_path = Path(st.session_state.workspace_analysis) / "csv-files" / "output" / "analysis_info.csv"
        method_options = []
        selected_method = None

        if analysis_info_path.exists():
            try:
                info_df = pd.read_csv(analysis_info_path)
                # 'analysis_type' 컬럼에서 wald, LRT 추출
                if "analysis_type" in info_df.columns:
                    method_options = info_df["analysis_type"].dropna().unique().tolist()
                else:
                    st.warning("analysis_info.csv에 'analysis_type' 컬럼이 없습니다.")
            except Exception as e:
                st.warning(f"analysis_info.csv를 읽는 중 오류: {e}")
        else:
            # 💡 파일이 없으면 경고 후 실행을 완전히 중단합니다.
            st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요. (analysis_info.csv 파일이 존재하지 않습니다.)")
            st.stop()

        if method_options:
            def format_func(option):
                if option == "LRT":
                    return "All groups"
                if option.startswith("wald_"):
                    return f"Two groups: {option.replace('wald_', '').replace('_', ' ')}"
                return option
            
            selected_method = st.selectbox("분석 방법 선택", method_options, format_func=format_func, help="분석에 사용할 통계적 방법(two groups or more groups)을 선택합니다. 또는 업로드한 csv 파일명을 기준으로 선택합니다.")
            st.session_state.selected_method_deg = selected_method
            saved_parameters = load_parameters(
                Path(st.session_state.workspace_analysis) / "csv-files" / "output" /
                selected_method / "deg" / "parameters.json"
            )
        else:
            # 💡 옵션 배열이 비어있어도 이후 코드가 진행되면 안 되므로 여기서도 중단합니다.
            st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요.")
            st.stop()

        org_db = st.selectbox("OrgDb", ["org.Hs.eg.db", "org.Mm.eg.db", "org.Ss.eg.db", "org.At.tair.db", "org.Gg.eg.db", "Ppatens", "Ccamphora", "Sthermophilus_ASCC1275", "Paralichthys_olivaceus"], index=0, key=f"deg_org_db_{selected_method}", format_func=lambda value: ({"Sthermophilus_ASCC1275": "Streptococcus thermophilus ASCC1275", "Paralichthys_olivaceus": "Olive flounder (Paralichthys olivaceus)"}.get(value, value)), help="분석 대상 생물종의 데이터베이스를 선택합니다. 광어는 NCBI GeneID를 사용합니다.")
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
                    st.dataframe(df.head())
            else:
                st.error(f"파일을 찾을 수 없습니다: {target_csv_path}")


        
        direction_options = ["All", "Up", "Down"]
        saved_direction = str(saved_parameters.get("direction", "all")).title()
        direction = st.radio(
            "Direction", direction_options,
            index=direction_options.index(saved_direction) if saved_direction in direction_options else 0,
            horizontal=True,
            key=f"deg_direction_{selected_method}",
        )
        fc_input = st.text_input("Fold Change thresholds (comma-separated)", str(saved_parameters.get("fc_input", "2")), key=f"deg_fc_input_{selected_method}", help="Fold Change 임계값들을 쉼표(,)로 구분하여 입력합니다. (예: 1.5, 2)")
        pvalue_options = ["padj", "pvalue"]
        saved_pvalue_column = str(saved_parameters.get("pvalue_column", "padj"))

        pvalue_column = st.selectbox("P-value 기준", pvalue_options, index=(pvalue_options.index(saved_pvalue_column) if saved_pvalue_column in pvalue_options else 0), key=f"deg_pvalue_column_{selected_method}",
            format_func=lambda value: ("Adjusted p-value (padj)" if value == "padj" else "P-value (pvalue)"), help="DEG 필터링에 사용할 통계 결과 열을 선택합니다.",)

        pval_input = st.text_input(f"{pvalue_column} thresholds (comma-separated)", str(saved_parameters.get("pval_input", "0.05,0.01")), key=f"deg_pval_input_{selected_method}", help="adjusted P-value 임계값들을 쉼표(,)로 구분하여 입력합니다. (예: 0.05, 0.01)")
        deg_payload = {
            "workspace": str(st.session_state.workspace_analysis),
            "method": selected_method,
            "fc_input": fc_input,
            "pval_input": pval_input,
            "pvalue_column": pvalue_column,
            "direction": direction.lower(),
        }
        if st.button("💾 Save Configuration", key="save_deg_configuration", use_container_width=True):
            st.session_state["deg_params"] = deg_payload
            st.success("Configuration saved.")

    # ----------------- Run -----------------
    with run_tab:
        workspace = Path(st.session_state.workspace_analysis)
        current_deg_dir = (
            workspace / "csv-files" / "output" / selected_method / "deg"
            if selected_method else None
        )
        if current_deg_dir:
            st.session_state["deg_output_dir"] = current_deg_dir

        payload = st.session_state.get("deg_params", {})
        deg_dir = st.session_state.get("deg_output_dir")
        if st.button("🚀 Run DEG Filtering", disabled=payload != deg_payload):
            with st.spinner("Running DEG filtering via FastAPI..."):
                try:
                    response = requests.post(FASTAPI_DEG, data=payload, stream=False)

                    if response.status_code == 200:
                        output_root = workspace / "csv-files" / "output"
                        download_path = output_root / "deg.zip"
                        if deg_dir.exists():
                            shutil.rmtree(deg_dir)
                        download_path.parent.mkdir(parents=True, exist_ok=True)

                        # ZIP 파일 저장
                        download_path.write_bytes(response.content)
                        shutil.unpack_archive(str(download_path), extract_dir=str(output_root))

                        # deg.zip 파일 삭제
                        if download_path.exists():
                            download_path.unlink()

                        st.success("✅ Deg generated successfully!")

                    else:
                        st.error(f"❌ Server error: {response.text}")
                except requests.exceptions.RequestException as e:
                    st.error(f"Connection failed: {e}")


    #----------------- Result ----------------
    with result_tab:
        deg_dir = st.session_state.get("deg_output_dir")
        if deg_dir and deg_dir.exists():
            combo_csv = deg_dir / "combo_names.csv"
            if combo_csv.exists():
                combos = pd.read_csv(combo_csv)["combo"].tolist()
                if combos:
                    st.markdown("### 🧩 Filtered Results by Combination")
                    combo_tabs = st.tabs(combos)
                    for combo, tab in zip(combos, combo_tabs):
                        with tab:
                            file_path = deg_dir / combo / "filtered_gene_list.csv"
                            if file_path.exists():
                                df = pd.read_csv(file_path)
                                st.markdown(f"**Genes: {len(df)}**")
                                if df.empty:
                                    st.info("조건을 만족하는 유전자가 없습니다.")
                                else:
                                    st.dataframe(df, use_container_width=True)
                            else:
                                st.warning(f"No results found for {combo}")
            else:
                st.info("No DEG results found yet.")
        elif deg_dir:
            st.warning("Output directory does not exist.")
        else:
            st.info("Configure 탭에서 설정을 저장한 뒤 DEG filtering을 실행해주세요.")

    # ----------------- Download -----------------
    with download_tab:
        deg_dir = st.session_state.get("deg_output_dir")
        if deg_dir and (deg_dir / "combo_names.csv").exists():
            combos = pd.read_csv(deg_dir / "combo_names.csv")["combo"].tolist()
            if combos:
                with tempfile.TemporaryDirectory() as tmpdir:
                    for combo in combos:
                        src = deg_dir / combo
                        dst = Path(tmpdir, combo)
                        if src.exists():
                            shutil.copytree(src, dst)
                    zip_path = shutil.make_archive(os.path.join(tmpdir, "Deg_combos"), "zip", tmpdir)
                    with open(zip_path, "rb") as f:
                        st.download_button(
                            label="⬇️ Download DEG Results (ZIP)",
                            data=f,
                            file_name="Deg_combos.zip",
                            mime="application/zip"
                        )
        else:
            st.info("No files available for download.")
