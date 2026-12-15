import os
import streamlit as st
import requests
from pathlib import Path
from src.common.common import page_setup
import pandas as pd

# 기본 설정
params = page_setup()
st.title("📉 PCA (Principal Component Analysis)")

FASTAPI_PCA = os.getenv("FASTAPI_PCA", "http://design-pathway-backend:8000/api/pca/")

# ----------------- 메인 탭 -----------------
main_tab = st.tabs(["📉 PCA Plot"])[0]

with main_tab:
    sub_tabs = st.tabs(["⚙️ Configure", "🚀 Run", "📊 Result", "⬇️ Download"])
    configure_tab, run_tab, result_tab, download_tab = sub_tabs

    # Configure
    with configure_tab:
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
            st.warning("analysis_info.csv 파일이 존재하지 않습니다.")

        if method_options:
            def format_func(option):
                if option == "LRT":
                    return "All groups"
                if option.startswith("wald_"):
                    return f"Two groups: {option.replace('wald_', '').replace('_', ' ')}"
                return option

            selected_method = st.selectbox("분석 방법 선택", method_options, format_func=format_func, help="분석에 사용할 통계적 방법(Wald test 또는 LRT)을 선택합니다.")
            st.session_state.mirna_selected_method_pca = selected_method
        else:
            st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요.")

        width_pca = st.number_input("Plot Width", value=8.0, step=0.5, min_value=1.0, help="PCA 그래프의 너비를 설정합니다.")
        height_pca = st.number_input("Plot Height", value=5.0, step=0.5, min_value=1.0, help="PCA 그래프의 높이를 설정합니다.")
        top_n_genes = st.number_input("Top N genes (by variance)", value=5000, step=50, min_value=1, help="분산이 큰 상위 N개의 유전자를 사용하여 PCA를 수행합니다.")

        # Configure에서 설정값 저장
        pca_payload = {
            "workspace": str(st.session_state.workspace_analysis),
            "method": selected_method,
            "width": width_pca,
            "height": height_pca,
            "top_n_genes": int(top_n_genes),
            "point_shape": 16,
            "point_size": 3,
            "label_size": 3,
            "show_sample_label": True,
            # "show_ellipse": True
        }

        # ----------------- 신규 옵션 및 토글 제어 -----------------
        st.markdown("##### 🎨 Advanced Point & Label Options (Custom)")
        
        # 디자인을 고급화할 것인지 여부를 결정하는 토글 스위치
        use_custom_style = st.toggle(
            "Enable Advanced Point & Label Customization", 
            value=False, 
            help="이 스위치를 활성화하면 포인트 모양, 크기 및 샘플 이름 표시 여부 인자가 API 파라미터에 추가됩니다."
        )

        if use_custom_style:
            with st.container(border=True):
                # 1. 포인트 셰이프 매핑 정의 및 선택
                st.markdown("**Point Style Customization**")
                shape_mapping = {
                    "Circle (●)": 16,
                    "Square (■)": 15,
                    "Triangle (▲)": 17,
                    "Diamond (◆)": 18,
                    "Bordered Circle (☉)": 21
                }
                c_shp, c_ptsz = st.columns(2)
                with c_shp:
                    selected_shape_label = st.selectbox("Point Shape", list(shape_mapping.keys()), index=0, help="PCA 산점도에 표시될 포인트의 마커 모양을 선택합니다.")
                    point_shape = shape_mapping[selected_shape_label]
                with c_ptsz:
                    point_size = st.number_input("Point Size", value=3, step=1, min_value=1, help="산점도 마커 포인트의 크기를 지정합니다.")

                # 2. 레이블 크기 및 노출 여부 토글 컴포넌트
                st.markdown("**Label & Layout Customization**")
                c_lblsz, c_lblshw = st.columns(2)
                with c_lblsz:
                    label_size = st.number_input("Label Font Size", value=3, step=1, min_value=1, help="샘플 텍스트 레이블의 폰트 크기를 지정합니다.")
                with c_lblshw:
                    show_sample_label = st.checkbox("Show Sample Labels", value=True, help="체크하면 각 포인트 옆에 샘플 이름을 텍스트로 시각화합니다.")
                
                # 3. 신뢰 타원선 노출 여부
                # show_ellipse = st.checkbox("Show Confidence Ellipse", value=True, help="체크하면 각 그룹별 신뢰 구역 타원(Ellipse) 선을 그래프에 추가합니다.")

            # 토글 ON일 때 payload 딕셔너리에 데이터 병합 (Form Data 전송 규격을 고려해 명확하게 파싱)
            pca_payload.update({
                "point_shape": point_shape,
                "point_size": point_size,
                "label_size": label_size,
                "show_sample_label": str(show_sample_label).upper(),  # R 백엔드 호환성을 고려한 대문자 문자열 바인딩
                # "show_ellipse": str(show_ellipse).upper()
            })

        # 설정값 세션 상태 저장 데이터 갱신
        st.session_state["mirna_pca_params"] = pca_payload

    # Run
    with run_tab:
        payload = st.session_state.get("mirna_pca_params", {})
        selected_method = payload.get("method")

        if selected_method:
            display_text = "All groups" if selected_method == "LRT" else (f"Two groups: {selected_method.replace('wald_', '').replace('_', ' ')}" if selected_method.startswith("wald_") else selected_method)
            st.info(f"선택된 분석 방법: **{display_text}**")

            # FastAPI에서 저장하는 위치와 동일한 경로 설정
            output_dir = Path(st.session_state.workspace_analysis) / "csv-files" / "output" / selected_method / "pca"
            output_filename = f"pca_{selected_method}_top{int(payload['top_n_genes'])}.svg"
            mirna_output_svg_pca = output_dir / output_filename

            # session_state에 저장
            st.session_state.mirna_output_svg_pca = mirna_output_svg_pca

            if st.button("🚀 Run PCA"):
                with st.spinner("Running PCA analysis..."):
                    try:
                        response = requests.post(FASTAPI_PCA, json=payload, timeout=300)

                        if response.status_code == 200:
                            # 디렉토리 생성
                            output_dir.mkdir(parents=True, exist_ok=True)
                            
                            # SVG 파일 저장 (FastAPI와 동일한 위치)
                            with open(mirna_output_svg_pca, "wb") as f_out:
                                f_out.write(response.content)
                            
                            st.success(f"✅ PCA plot generated successfully at: {mirna_output_svg_pca}")
                        else:
                            st.error(f"❌ Server error: {response.text}")

                    except requests.exceptions.Timeout:
                        st.error("⏱️ Request timeout (5 minutes)")
                    except requests.exceptions.RequestException as e:
                        st.error(f"❌ Connection failed: {e}")
        else:
            st.warning("⚠️ Configure 탭에서 분석 방법을 먼저 선택해주세요.")

    # Result
    with result_tab:
        if "mirna_output_svg_pca" in st.session_state:
            mirna_output_svg_pca = st.session_state.mirna_output_svg_pca
            if mirna_output_svg_pca.exists():
                st.markdown(f"### PCA Result: {mirna_output_svg_pca.name}")
                st.image(str(mirna_output_svg_pca), caption="PCA Plot", width=800)
            else:
                st.info("PCA plot을 생성하려면 Run 탭에서 실행해주세요.")
        else:
            st.info("Configure와 Run 탭을 먼저 실행해주세요.")

    # Download
    with download_tab:
        if "mirna_output_svg_pca" in st.session_state:
            mirna_output_svg_pca = st.session_state.mirna_output_svg_pca
            
            if mirna_output_svg_pca.exists():
                with open(mirna_output_svg_pca, "rb") as f:
                    st.download_button(
                        label="⬇️ Download PCA SVG",
                        data=f,
                        file_name=mirna_output_svg_pca.name,
                        mime="image/svg+xml"
                    )
                st.success(f"📁 File location: {mirna_output_svg_pca}")
            else:
                st.warning("⚠️ PCA 파일이 존재하지 않습니다. Run 탭에서 먼저 실행해주세요.")
        else:
            st.info("Configure와 Run 탭을 먼저 실행해주세요.")