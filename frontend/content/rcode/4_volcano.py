import os
import requests
import shutil
import streamlit as st
import plotly.express as px
import numpy as np
from pathlib import Path
from src.common.common import page_setup
from src.common.analysis_parameters import load_parameters
import pandas as pd

# ----------------- 기본 설정 -----------------
params = page_setup()
st.title("Volcano Plot")

FASTAPI_VOLCANO = os.getenv("FASTAPI_VOLCANO", "http://design-pathway-backend:8000/api/volcano/")

VOLCANO_DEFAULTS = {
    "fc_cutoff": 1.0,
    "pval_cutoff": 0.05,
    "color_ns": "#BEBEBE",
    "color_down": "#0000FF",
    "color_up": "#FF0000",
    "point_size": 1.8,
    "point_alpha": 0.7,
    "label_top_n": 0,
    "label_size": 3,
    "base_text_size": 12,
}

# ----------------- 메인 탭 -----------------
main_tabs = st.tabs(["🌋 Volcano Plot", "🗻 Interactive Volcano Plot"])
volcano_tab = main_tabs[0]
interactive_volcano_tab = main_tabs[1]

# ----------------- Volcano Plot -----------------
with volcano_tab:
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
            st.session_state.selected_method_volcano = selected_method

            parameters_path = (
                Path(st.session_state.workspace_analysis)
                / "csv-files" / "output" / selected_method / "volcano" / "parameters.json"
            )
            saved_parameters = load_parameters(parameters_path)
        else:
            st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요.")
            saved_parameters = {}

        fc_cutoff = st.number_input("Fold Change Cutoff ", value=float(saved_parameters.get("fc_cutoff", VOLCANO_DEFAULTS["fc_cutoff"])), step=0.1, min_value=0.0, key=f"volcano_fc_{selected_method}", help="유의미한 발현 차이로 간주할 Fold Change 기준값을 설정합니다.")
        pval_cutoff = st.number_input("P adjusted value Cutoff", value=float(saved_parameters.get("pval_cutoff", VOLCANO_DEFAULTS["pval_cutoff"])), step=0.01, min_value=0.0, max_value=1.0, format="%.3f", key=f"volcano_pval_{selected_method}", help="유의미한 유전자로 간주할 P adjusted value기준값을 설정합니다.")

        volcano_payload = {
            "workspace": str(st.session_state.workspace_analysis),
            "method": selected_method,
            "fc_cutoff": fc_cutoff,
            "pval_cutoff": pval_cutoff,
            "color_ns": "#BEBEBE",
            "color_down": "#0000FF",
            "color_up": "#FF0000",
            "point_size": 1.8,
            "point_alpha": 0.7,
            "label_top_n": 0,
            "label_size": 3,
            "base_text_size": 12,
        }

        # ----------------- 고급 디자인 옵션 추가 -----------------
        st.markdown("##### 🎨 Advanced Design Options (Custom)")
        use_custom_style = st.toggle(
            "Enable Advanced Volcano Customization", 
            value=False,
            key=f"volcano_use_custom_style_{selected_method}",
            help="이 스위치를 활성화하면 플롯의 유의 유전자 색상, 투명도, 포인트 크기, 텍스트 라벨 등의 요소를 커스텀하게 추가 인자로 적용합니다."
        )

        if use_custom_style:
            with st.container(border=True):
                # 1. 색상 지정을 위한 컬러피커 배열
                st.markdown("**Dot Color Palette**")
                c1, c2, c3 = st.columns(3)
                with c1:
                    color_ns = st.color_picker("Non-Signif. Color (color_ns)", value=saved_parameters.get("color_ns", VOLCANO_DEFAULTS["color_ns"]), key=f"volcano_color_ns_{selected_method}", help="통계적 유의성이 없는 일반 데이터 포인트 색상입니다.")
                with c2:
                    color_down = st.color_picker("Down-regulated Color (color_down)", value=saved_parameters.get("color_down", VOLCANO_DEFAULTS["color_down"]), key=f"volcano_color_down_{selected_method}", help="임계값 이하로 유의하게 감소(Down)한 유전자 포인트 색상입니다.")
                with c3:
                    color_up = st.color_picker("Up-regulated Color (color_up)", value=saved_parameters.get("color_up", VOLCANO_DEFAULTS["color_up"]), key=f"volcano_color_up_{selected_method}", help="임계값 이상으로 유의하게 증가(Up)한 유전자 포인트 색상입니다.")

                # 2. 크기 및 투명도 서식 설정
                st.markdown("**Point Style Geometry**")
                col_size, col_alpha = st.columns(2)
                with col_size:
                    point_size = st.number_input("Point Size", value=float(saved_parameters.get("point_size", VOLCANO_DEFAULTS["point_size"])), step=0.1, min_value=0.1, key=f"volcano_point_size_{selected_method}", help="플롯 내부 개별 유전자 점들의 기본 반지름 크기 크기를 결정합니다.")
                with col_alpha:
                    point_alpha = st.number_input("Point Alpha (Opacity)", value=float(saved_parameters.get("point_alpha", VOLCANO_DEFAULTS["point_alpha"])), step=0.05, min_value=0.0, max_value=1.0, key=f"volcano_point_alpha_{selected_method}", help="점들이 겹쳐 보일 때 투과성을 주기 위한 투명도 비율(0~1) 설정입니다.")

                # 3. 텍스트 라벨 서식 설정
                st.markdown("**Label & Text Customization**")
                col_n, col_ls, col_bts = st.columns(3)
                with col_n:
                    label_top_n = st.number_input("Top N Labels", value=int(saved_parameters.get("label_top_n", VOLCANO_DEFAULTS["label_top_n"])), step=1, min_value=0, key=f"volcano_label_top_n_{selected_method}", help="가장 유의성이 높은 유전자 Top N개만 골라 유전자명을 자동 플롯상에 표기합니다.")
                with col_ls:
                    label_size = st.number_input("Label Font Size", value=int(saved_parameters.get("label_size", VOLCANO_DEFAULTS["label_size"])), step=1, min_value=1, key=f"volcano_label_size_{selected_method}", help="표기되는 유전자 텍스트 라벨의 크기를 정의합니다.")
                with col_bts:
                    base_text_size = st.number_input("Base Axis Text Size", value=int(saved_parameters.get("base_text_size", VOLCANO_DEFAULTS["base_text_size"])), step=1, min_value=5, key=f"volcano_base_text_size_{selected_method}", help="축 제목, 눈금선 등 전체 도표 디자인의 기본 디폴트 폰트 스케일을 정의합니다.")

            # 토글 활성화 시 사용자가 변경한 입력 값으로 갱신
            volcano_payload.update({
                "color_ns": color_ns,
                "color_down": color_down,
                "color_up": color_up,
                "point_size": point_size,
                "point_alpha": point_alpha,
                "label_top_n": label_top_n,
                "label_size": label_size,
                "base_text_size": base_text_size
            })

        if st.button("💾 Save Configuration", key="save_volcano_configuration", use_container_width=True):
            st.session_state["volcano_params"] = volcano_payload
            st.success("Configuration saved.")

    # Run
    with run_tab:
        if "selected_method_volcano" in st.session_state and st.session_state.selected_method_volcano:
            selected_method = st.session_state.selected_method_volcano
            display_text = "All groups" if selected_method == "LRT" else (f"Two groups: {selected_method.replace('wald_', '').replace('_', ' ')}" if selected_method.startswith("wald_") else selected_method)
            st.info(f"선택된 분석 방법: **{display_text}**")

            # FastAPI에서 저장하는 위치와 동일한 경로 설정
            output_dir = Path(st.session_state.workspace_analysis) / "csv-files" / "output" / selected_method / "volcano"
            output_filename = f"volcano_{selected_method}.svg"
            output_svg_volcano = output_dir / output_filename

            # session_state에 저장
            st.session_state.output_svg_volcano = output_svg_volcano

            if st.button("🚀 Run Volcano Plot"):
                with st.spinner("Running Volcano Plot analysis..."):
                    try:
                        payload = st.session_state.get("volcano_params", {}).copy()
                        payload["workspace"] = str(st.session_state.workspace_analysis)
                        payload["method"] = selected_method
                        
                        response = requests.post(FASTAPI_VOLCANO, json=payload, timeout=300)

                        if response.status_code == 200:
                            output_dir.mkdir(parents=True, exist_ok=True)
                            archive_path = output_dir / "volcano_result.zip"
                            archive_path.write_bytes(response.content)
                            try:
                                shutil.unpack_archive(str(archive_path), extract_dir=str(output_dir))
                            finally:
                                archive_path.unlink(missing_ok=True)
                            if not output_svg_volcano.is_file() or not (output_dir / "parameters.json").is_file():
                                raise ValueError("Volcano archive did not include the SVG and parameters.json.")
                            st.session_state.output_svg_volcano = output_svg_volcano

                            st.success(f"✅ Volcano Plot generated successfully at: {output_svg_volcano}")
                        else:
                            st.error(f"❌ Server error: {response.text}")

                    except requests.exceptions.Timeout:
                        st.error("⏱️ Request timeout (5 minutes)")
                    except (requests.exceptions.RequestException, ValueError, shutil.ReadError) as e:
                        st.error(f"❌ Connection failed: {e}")
        else:
            st.warning("⚠️ Configure 탭에서 분석 방법을 먼저 선택해주세요.")

    # Result
    with result_tab:
        if "output_svg_volcano" in st.session_state:
            output_svg_volcano = st.session_state.output_svg_volcano
            
            if output_svg_volcano.exists():
                st.markdown(f"### Volcano Plot Result: {output_svg_volcano.name}")
                st.image(str(output_svg_volcano), caption="Volcano Plot", width=800)
            else:
                st.info("Volcano Plot을 생성하려면 Run 탭에서 실행해주세요.")
        else:
            st.info("Configure와 Run 탭을 먼저 실행해주세요.")

    # Download
    with download_tab:
        if "output_svg_volcano" in st.session_state:
            output_svg_volcano = st.session_state.output_svg_volcano
            
            if output_svg_volcano.exists():
                with open(output_svg_volcano, "rb") as f:
                    st.download_button(
                        label="⬇️ Download Volcano SVG",
                        data=f,
                        file_name=output_svg_volcano.name,
                        mime="image/svg+xml"
                    )
                st.success(f"📁 File location: {output_svg_volcano}")
            else:
                st.warning("⚠️ Volcano Plot 파일이 존재하지 않습니다. Run 탭에서 먼저 실행해주세요.")
        else:
            st.info("Configure와 Run 탭을 먼저 실행해주세요.")

with interactive_volcano_tab:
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
           
            selected_method = st.selectbox("분석 방법 선택", method_options, format_func=format_func, key="interactive_volcano_method", help="분석에 사용할 통계적 방법(two groups or more groups)을 선택합니다. 또는 업로드한 csv 파일명을 기준으로 선택합니다.")
            st.session_state.selected_method_volcano_interactive = selected_method

            interactive_parameters = load_parameters(
                Path(st.session_state.workspace_analysis)
                / "csv-files" / "output" / selected_method
                / "volcano" / "parameters.json"
            )
            default_fc_cutoff = 1.0 if selected_method == "comparison" else 2.0
            interactive_pval_cutoff = min(
                1.0,
                max(0.0, float(interactive_parameters.get("pval_cutoff", 0.05))),
            )
            interactive_fc_cutoff = min(
                10.0,
                max(1.0, float(interactive_parameters.get("fc_cutoff", default_fc_cutoff))),
            )

            st.subheader("Interactive Threshold Settings")
            col1, col2 = st.columns(2)

            with col1:
                # p-value 슬라이더
                pval_cutoff = st.slider(
                    "P-value Cutoff",
                    min_value=0.0, max_value=1.0, value=interactive_pval_cutoff,
                    step=0.001, format="%.3f",
                    key=f"interactive_volcano_pval_{selected_method}",
                )

            with col2:
                # Fold Change 슬라이더
                fc_cutoff = st.slider(
                    "Fold Change Cutoff", 
                    min_value=1.0, max_value=10.0, value=interactive_fc_cutoff,
                    step=0.1,
                    key=(
                        f"interactive_volcano_fc_{selected_method}_"
                        f"{interactive_fc_cutoff:g}"
                    ),
                )

            if selected_method:
                # 1. 파일 경로 설정 (백엔드와 동일한 규칙)
                target_csv = Path(st.session_state.workspace_analysis) / "csv-files" / "output" / selected_method / f"merged_results_{selected_method}.csv"

                if target_csv.exists():
                    try:
                        # 2. 데이터 로드
                        df = pd.read_csv(target_csv)
            
                        # 3. 데이터 필터링 (필요 시 NA 제거)
                        df = df.dropna(subset=['log2FoldChange', 'padj'])

                        # 4. 유의성 기준에 따른 그룹화 (R 코드와 동일한 로직)
                        # fc_cutoff는 배수이므로 log2로 변환
                        # log2_fc_cutoff = np.log2(st.session_state.fc_cutoff) if st.session_state.fc_cutoff > 0 else 0
                        # pval_cutoff = st.session_state.pval_cutoff
                        log2_fc_cutoff = np.log2(fc_cutoff) if fc_cutoff > 0 else 0

                        df['Group'] = 'NS'
                        df.loc[(df['padj'] < pval_cutoff) & (df['log2FoldChange'] > log2_fc_cutoff), 'Group'] = 'Up'
                        df.loc[(df['padj'] < pval_cutoff) & (df['log2FoldChange'] < -log2_fc_cutoff), 'Group'] = 'Down'

                        # -log10(padj) 계산
                        df['-log10(padj)'] = -np.log10(df['padj'])

                        cfg = st.session_state.get("volcano_params", {})
                        color_ns = cfg.get("color_ns", "#BDBDBD")
                        color_down = cfg.get("color_down", "#2166AC")
                        color_up = cfg.get("color_up", "#B2182B")
                        point_size = cfg.get("point_size", 1.8)
                        point_alpha = cfg.get("point_alpha", 0.7)

                        fig = px.scatter(
                            df, 
                            x='log2FoldChange', 
                            y='-log10(padj)',
                            color='Group',
                            color_discrete_map={'NS': color_ns, 'Up': color_up, 'Down': color_down},
                            hover_name='ENSEMBL' if 'ENSEMBL' in df.columns else ('TAIR' if 'TAIR' in df.columns else 'SYMBOL'), # 유전자 심볼이 있다면 표시
                            hover_data=['log2FoldChange', 'padj','SYMBOL'] if 'SYMBOL' in df.columns else ['log2FoldChange', 'padj'],
                            title=f"Interactive Volcano Plot ({selected_method})",
                            labels={'log2FoldChange': 'log2 Fold Change', '-log10(padj)': '-log10(adj P-value)'},
                            template='plotly_white'
                        )

                        fig.update_traces(
                            marker=dict(size=point_size * 4, opacity=point_alpha),
                        )

                        fig.update_layout(
                            width=800,
                            height=600
                        )
                        
                        # 가이드라인 추가 (Cutoff 점선)
                        fig.add_vline(x=log2_fc_cutoff, line_dash="dash", line_color="black", opacity=0.5)
                        fig.add_vline(x=-log2_fc_cutoff, line_dash="dash", line_color="black", opacity=0.5)
                        fig.add_hline(y=-np.log10(pval_cutoff), line_dash="dash", line_color="black", opacity=0.5)

                        # 그래프 출력
                        st.plotly_chart(fig, use_container_width=False)

                        # 데이터 테이블 보여주기 (선택 사항)
                        with st.expander("Raw Data 보기"):
                            st.dataframe(df)

                    except Exception as e:
                        st.error(f"그래프를 생성하는 중 오류가 발생했습니다: {e}")
                else:
                    st.info(f"데이터 파일이 없습니다. 먼저 Volcano Plot을 생성(Run)해주세요.\n경로: {target_csv}")
        else:
            st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요.")
