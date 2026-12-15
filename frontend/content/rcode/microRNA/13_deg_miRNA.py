import os
import requests
import streamlit as st
from pathlib import Path
import pandas as pd
import tempfile
import shutil

from src.common.common import page_setup

# 기본 설정
params = page_setup()
st.title("🧬 DEG Analysis")

FASTAPI_DEG = os.getenv("FASTAPI_DEG_miRNA", "http://design-pathway-backend:8000/api/deg-miRNA/")


def is_mirna_method(output_root: Path, method: str) -> bool:
    merged_path = output_root / method / f"merged_results_{method}.csv"
    if not merged_path.is_file():
        return False

    try:
        columns = pd.read_csv(merged_path, nrows=0).columns
    except Exception:
        return False

    return "mirna" in {column.strip().casefold() for column in columns}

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
        # analysis_info.csv 경로
        output_root = Path(st.session_state.workspace_analysis) / "csv-files" / "output"
        analysis_info_path = output_root / "analysis_info.csv"
        method_options = []
        selected_method = None

        if analysis_info_path.exists():
            try:
                info_df = pd.read_csv(analysis_info_path)
                if "analysis_type" in info_df.columns:
                    all_methods = info_df["analysis_type"].dropna().astype(str).unique().tolist()
                    method_options = [
                        method
                        for method in all_methods
                        if is_mirna_method(output_root, method)
                    ]
                else:
                    st.warning("analysis_info.csv에 'analysis_type' 컬럼이 없습니다.")
            except Exception as e:
                st.warning(f"analysis_info.csv를 읽는 중 오류: {e}")
        else:
            st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요. (analysis_info.csv 파일이 존재하지 않습니다.)")
            st.stop()

        if method_options:
            def format_func(option):
                if option == "LRT":
                    return "All groups"
                if option.startswith("wald_"):
                    return f"Two groups: {option.replace('wald_', '').replace('_', ' ')}"
                return option
            
            selected_method = st.selectbox("분석 방법 선택", method_options, format_func=format_func, help="분석에 사용할 통계적 방법 등을 선택합니다.")
            st.session_state.mirna_selected_method_deg = selected_method
        else:
            st.warning("miRNA 분석 방법을 찾을 수 없습니다. miRNA Statistical Analysis를 먼저 실행해주세요.")
            st.stop()

        st.divider()
                
        if selected_method:
            st.info(f"Selected method: {selected_method}")

        direction = st.radio("Direction", ["All", "Up", "Down"], horizontal=True)
        fc_input = st.text_input("Fold Change thresholds (comma-separated)", "2")
        pvalue_column = st.selectbox(
            "P-value 기준", ["padj", "pvalue"],
            format_func=lambda value: "Adjusted p-value (padj)" if value == "padj" else "P-value (pvalue)",
            help="DEG 필터링에 사용할 통계 결과 열을 선택합니다."
        )
        pval_input = st.text_input(f"{pvalue_column} thresholds (comma-separated)", "0.05,0.01")

    # ----------------- Run -----------------
    with run_tab:
        workspace = Path(st.session_state.workspace_analysis)
        
        deg_dir = workspace / "csv-files" / "output" / selected_method / "deg-miRNA"

        if st.button("🚀 Run DEG Filtering"):
            with st.spinner("Running DEG filtering via FastAPI..."):
                try:
                    payload = {
                        "workspace": str(workspace),
                        "method": selected_method,
                        "fc_input": fc_input,
                        "pval_input": pval_input,
                        "pvalue_column": pvalue_column,
                        "direction": direction.lower(),
                    }
                    
                    response = requests.post(FASTAPI_DEG, json=payload, stream=False)

                    if response.status_code == 200:
                        output_root = workspace / "csv-files" / "output"
                        download_path = output_root / "deg_miRNA.zip"
                        if deg_dir.exists():
                            shutil.rmtree(deg_dir)
                        download_path.parent.mkdir(parents=True, exist_ok=True)

                        # ZIP 파일 쓰고 풀기
                        download_path.write_bytes(response.content)
                        
                        shutil.unpack_archive(str(download_path), extract_dir=str(output_root))

                        # zip 임시 파일 제거
                        if download_path.exists():
                            download_path.unlink()

                        st.success("✅ Deg generated successfully!")

                    else:
                        st.error(f"❌ Server error: {response.text}")
                except requests.exceptions.RequestException as e:
                    st.error(f"Connection failed: {e}")

    #----------------- Result ----------------
    with result_tab:
        if deg_dir.exists():
            combo_csv = deg_dir / "combo_names.csv"
            if combo_csv.exists():
                combos = pd.read_csv(combo_csv)["combo"].tolist()
                if combos:
                    st.markdown("### 🧩 Filtered Results by Combination")
                    combo_tabs = st.tabs(combos)
                    for combo, tab in zip(combos, combo_tabs):
                        with tab:
                            file_path = deg_dir / combo / "filtered_miRNA_list.csv"
                            if file_path.exists():
                                df = pd.read_csv(file_path)
                                st.markdown(f"**Genes: {len(df)}**")
                                if df.empty:
                                    st.info("조건을 만족하는 miRNA가 없습니다.")
                                else:
                                    st.dataframe(df, use_container_width=True)
                            else:
                                st.warning(f"No results found for {combo}")
            else:
                st.info("No miRNA DEG results found yet.")
        else:
            st.warning("Output directory does not exist. Please run the analysis first.")

    # ----------------- Download -----------------
    with download_tab:
        if deg_dir.exists() and (deg_dir / "combo_names.csv").exists():
            combos = pd.read_csv(deg_dir / "combo_names.csv")["combo"].tolist()
            if combos:
                with tempfile.TemporaryDirectory() as tmpdir:
                    for combo in combos:
                        src = deg_dir / combo
                        dst = Path(tmpdir, combo)
                        if src.exists():
                            shutil.copytree(src, dst)
                    zip_path = shutil.make_archive(os.path.join(tmpdir, "Deg_miRNA_combos"), "zip", tmpdir)
                    with open(zip_path, "rb") as f:
                        st.download_button(
                            label="⬇️ Download DEG Results (ZIP)",
                            data=f,
                            file_name=f"Deg_{selected_method}_miRNA.zip",
                            mime="application/zip"
                        )
        else:
            st.info("No files available for download.")
