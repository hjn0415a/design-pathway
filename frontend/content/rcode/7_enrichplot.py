import math
import os
import io
import streamlit as st
import pandas as pd
import requests
import shutil
import tempfile
from pathlib import Path
from textwrap import fill

from matplotlib.figure import Figure
import plotly.graph_objects as go

from src.common.analysis_parameters import load_parameters


def enrichment_barplot(
    result_df: pd.DataFrame, top_n: int, bar_color: str = "#355C7D"
) -> tuple[go.Figure | None, int]:
    """Plot the most significant terms in an enrichment result table."""
    if not {"Description", "p.adjust"}.issubset(result_df.columns):
        return None, 0

    terms = result_df[["Description", "p.adjust"]].copy()
    terms["p.adjust"] = pd.to_numeric(terms["p.adjust"], errors="coerce")
    terms = terms.dropna(subset=["Description", "p.adjust"])
    terms = terms[terms["Description"].astype(str).str.strip().ne("")]
    if terms.empty:
        return None, 0

    available_count = len(terms)
    terms = terms.nsmallest(top_n, "p.adjust")
    scores = terms["p.adjust"].clip(lower=1e-300).map(lambda value: -math.log10(value))
    labels = terms["Description"].astype(str).tolist()
    figure = go.Figure(go.Bar(
        x=scores, y=list(range(len(terms))), orientation="h",
        marker_color=bar_color, hovertemplate="%{customdata}<br>−log10(adjusted p-value): %{x:.2f}<extra></extra>",
        customdata=labels,
    ))
    figure.update_layout(
        template="plotly_white",
        paper_bgcolor="white",
        plot_bgcolor="white",
        font=dict(family="Arial", size=13, color="#202020"),
        showlegend=False,
        xaxis_title="−log10(adjusted p-value)",
        xaxis=dict(showgrid=True, gridcolor="#E6E9ED", zeroline=False),
        yaxis=dict(
            tickvals=list(range(len(terms))),
            ticktext=[fill(label, 42) for label in labels],
            autorange="reversed",
            showgrid=False,
            title=None,
        ),
        height=max(400, 50 * len(terms) + 100),
        margin=dict(l=300, r=30, t=35, b=65),
    )
    return figure, available_count


def enrichment_barplot_svg(figure: go.Figure) -> bytes:
    """Export the displayed bars as a white-background vector figure."""
    scores = list(figure.data[0].x)
    labels = [fill(label, 42) for label in figure.data[0].customdata]
    plot = Figure(figsize=(10, max(4, 0.45 * len(scores) + 1.5)), facecolor="white")
    axes = plot.subplots()
    axes.set_facecolor("white")
    axes.barh(range(len(scores)), scores, color=figure.data[0].marker.color, height=0.7)
    axes.set_yticks(range(len(scores)), labels=labels)
    axes.invert_yaxis()
    axes.set_xlabel("−log10(adjusted p-value)")
    axes.grid(axis="x", color="#E6E9ED", linewidth=0.7)
    axes.set_axisbelow(True)
    axes.spines[["top", "right", "left"]].set_visible(False)
    axes.tick_params(axis="y", length=0)
    plot.subplots_adjust(left=0.36, right=0.97, top=0.96, bottom=0.13)
    output = io.BytesIO()
    plot.savefig(output, format="svg", facecolor="white")
    return output.getvalue()

# 기본 설정

def render_enrichplot(params):
    st.title("🧬 ORA (Overrepresentation Analysis)")

    FASTAPI_ENRICH = os.getenv("FASTAPI_ENRICH", "http://design-pathway-backend:8000/api/enrichplot")


    def get_analysis_targets(database):
        if database == "Reactome":
            return [("Reactome", "Reactome", "Reactome")]
        return [
            ("BP", "BP", "GO_BP"),
            ("CC", "CC", "GO_CC"),
            ("MF", "MF", "GO_MF"),
        ]


    def extract_result_archive(response: requests.Response, output_dir: Path) -> None:
        """Extract a backend result ZIP and verify its enrichment artifacts."""
        output_dir.mkdir(parents=True, exist_ok=True)
        archive_path = output_dir / "result.zip"
        archive_path.write_bytes(response.content)
        try:
            shutil.unpack_archive(str(archive_path), extract_dir=str(output_dir))
        finally:
            archive_path.unlink(missing_ok=True)
        if (
            not any(output_dir.rglob("*_enrichResult.rds"))
            or not any(output_dir.glob("*/*/enrichment_analysis/parameters.json"))
        ):
            raise ValueError(
                "Result archive did not include the enrichment results and parameters.json."
            )



    # ----------------- 메인 탭 -----------------
    main_tabs = st.tabs(["🧬 ORA"])
    enrich_tab = main_tabs[0]

    with enrich_tab:
        sub_tabs = st.tabs(["⚙️ Configure", "🧬 Run Analysis", "📊 Result", "⬇️ Download"])
        configure_tab, run_tab, result_tab, download_tab = sub_tabs

        # ----------------- Configure -----------------
        with configure_tab:
            # 분석 방법은 Pathway enrichment 상단에서 공통으로 선택됩니다.
            selected_method = st.session_state.get("pathway_enrichment_method")

            if selected_method:
                parameters_files = list(
                    (
                        Path(st.session_state.workspace_analysis)
                        / "csv-files" / "output" / selected_method / "deg"
                    ).glob("*/*/enrichment_analysis/parameters.json")
                )
                parameters_path = (
                    max(parameters_files, key=lambda path: path.stat().st_mtime_ns)
                    if parameters_files else None
                )
                saved_parameters = (
                    load_parameters(parameters_path) if parameters_path else {}
                )
            else:
                st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요.")
                st.stop()

            st.markdown("#### Overrepresentation Analysis Parameters")
            database_options = ["GO", "Reactome"]
            database = st.selectbox(
                "Database",
                database_options,
                index=database_options.index(saved_parameters.get("database", "GO")) if saved_parameters.get("database", "GO") in database_options else 0,
                key=f"enrich_database_{selected_method}",
                help="Select Gene Ontology or Reactome pathway enrichment.",
            )
            pvalueCutoff = st.number_input("P-value cutoff", value=float(saved_parameters.get("pvalueCutoff", 0.9)), step=0.01, format="%.3f", key=f"enrich_pvalue_{selected_method}", help="유의미한 경로를 결정하기 위한 p-value 컷오프 값을 설정합니다.")
            org_options = (
                ["org.Hs.eg.db", "org.Mm.eg.db"]
                if database == "Reactome"
                else ["org.Hs.eg.db", "org.Mm.eg.db", "org.At.tair.db", "org.Gg.eg.db", "org.Ss.eg.db", "Ppatens", "Ccamphora", "Sthermophilus_ASCC1275", "Paralichthys_olivaceus"]
            )
            org_db = st.selectbox("OrgDb", org_options, index=org_options.index(saved_parameters.get("org_db", "org.Hs.eg.db")) if saved_parameters.get("org_db", "org.Hs.eg.db") in org_options else 0, key=f"enrich_orgdb_{selected_method}", format_func=lambda value: ({"Sthermophilus_ASCC1275": "Streptococcus thermophilus ASCC1275", "Paralichthys_olivaceus": "Olive flounder (Paralichthys olivaceus)"}.get(value, value)), help="분석 대상 생물종의 데이터베이스를 선택합니다. 광어는 NCBI GeneID를 사용합니다.")
            if database == "Reactome":
                st.caption("Reactome analysis is currently available for human and mouse.")
            symbol_options = [True, False]
            Symbol = st.selectbox("GeneID를 SYMBOL로 표기하고 싶을 때 TRUE로 설정해주세요. SYMBOL이 없는 ID의 경우에는 정보가 손실될 수 있습니다", symbol_options, index=symbol_options.index(bool(saved_parameters.get("Symbol", False))), key=f"enrich_symbol_{selected_method}")
            workspace = Path(st.session_state.workspace_analysis)
            enrich_payload = {
                "workspace": str(workspace),
                "method": selected_method,
                "pvalueCutoff": pvalueCutoff,
                "org_db": org_db,
                "database": database,
                "Symbol":Symbol
            }
            if st.button("💾 Save Configuration", key="save_enrichment_configuration", use_container_width=True):
                st.session_state["enrich_params"] = enrich_payload
                st.success("Configuration saved.")

        # ----------------- Run -----------------
        with run_tab:
            saved_enrich_params = st.session_state.get("enrich_params")
            is_stale = saved_enrich_params != enrich_payload
            if saved_enrich_params is None:
                st.warning("아직 설정을 저장하지 않았습니다. Run 전에 'Save Configuration'을 눌러주세요.")
            elif is_stale:
                st.warning("Configure 탭에서 설정이 저장된 값과 달라졌습니다. Run 전에 'Save Configuration'을 다시 눌러주세요.")
            if st.button(f"🚀 Run {database} Analysis", disabled=is_stale):

                with st.spinner(f"Running {database} enrichment via FastAPI..."):
                    try:
                        response = requests.post(FASTAPI_ENRICH, json=saved_enrich_params, stream=False)

                        if response.status_code == 200:
                            deg_dir = workspace / "csv-files" / "output" / selected_method / "deg"
                            if deg_dir.exists():
                                shutil.rmtree(deg_dir)
                            extract_result_archive(response, deg_dir)

                            st.success(f"📦 {database} analysis results downloaded and unzipped successfully!")

                        else:
                            st.error(f"❌ Server error: {response.text}")
                    except (requests.exceptions.RequestException, ValueError, shutil.ReadError) as e:
                        st.error(f"Connection failed: {e}")

        # ----------------- Result -----------------
        chart_downloads = {}
        with result_tab:
            result_method = selected_method
            result_database = database
            deg_dir = workspace / "csv-files" / "output" / result_method / "deg"
            combo_csv = deg_dir / "combo_names.csv"

            if not combo_csv.exists():
                st.info(f"No {result_database} analysis results available.")
            else:
                combos = pd.read_csv(combo_csv)["combo"].tolist()
                targets = get_analysis_targets(result_database)
                result_tabs = st.tabs([target[0] for target in targets])

                for result_tab_item, (label, directory, prefix_suffix) in zip(result_tabs, targets):
                    with result_tab_item:
                        st.subheader(f"Database: {label}")

                        for combo in combos:
                            file_prefix = f"{result_method}_{combo}_{prefix_suffix}"
                            result_file = (
                                deg_dir
                                / combo
                                / directory
                                / f"{file_prefix}_result.csv"
                            )

                            st.markdown(f"### {combo}")
                            if result_file.exists():
                                try:
                                    result_df = pd.read_csv(result_file)
                                    st.markdown(f"**Rows: {len(result_df)}**")
                                    st.dataframe(
                                        result_df,
                                        use_container_width=True,
                                        height=350,
                                    )
                                    figure, available_count = enrichment_barplot(result_df, 10)
                                    if figure is not None:
                                        top_n = st.slider(
                                            "표시할 상위 경로 수",
                                            min_value=1,
                                            max_value=min(20, available_count),
                                            value=min(10, available_count),
                                            key=f"enrich_top_n_{result_method}_{combo}_{directory}",
                                        )
                                        bar_color = st.color_picker(
                                            "막대 색상",
                                            value="#355C7D",
                                            key=f"enrich_bar_color_{result_method}_{combo}_{directory}",
                                        )
                                        if top_n != min(10, available_count) or bar_color != "#355C7D":
                                            figure, _ = enrichment_barplot(result_df, top_n, bar_color)
                                        st.plotly_chart(figure, use_container_width=True)
                                        svg_name = f"{file_prefix}_top{top_n}_barplot.svg"
                                        chart_svg = enrichment_barplot_svg(figure)
                                        chart_downloads[Path(combo) / directory / svg_name] = chart_svg
                                        st.download_button(
                                            "⬇️ Download Bar Plot (SVG)",
                                            data=chart_svg,
                                            file_name=svg_name,
                                            mime="image/svg+xml",
                                            key=f"enrich_barplot_svg_{result_method}_{combo}_{directory}",
                                        )
                                except Exception as e:
                                    st.error(f"Failed to read table for {combo}: {e}")
                            else:
                                st.info(f"No {label} analysis result table available.")


        # ----------------- Download -----------------
        with download_tab:
            download_method = selected_method
            download_database = database
            deg_dir = workspace / "csv-files" / "output" / download_method / "deg"
            combo_csv = deg_dir / "combo_names.csv"

            if combo_csv.exists():
                combos = pd.read_csv(combo_csv)["combo"].tolist()

                if combos:
                    with tempfile.TemporaryDirectory() as tmpdir:
                        tmpdir = Path(tmpdir)
                        files_dir = tmpdir / f"{download_database}_Analysis_Results"
                        files_dir.mkdir(parents=True, exist_ok=True)
                        copied_combo_count = 0

                        for combo in combos:
                            source_dir = deg_dir / combo
                            target_dir = files_dir / combo

                            if source_dir.is_dir():
                                shutil.copytree(source_dir, target_dir)
                                copied_combo_count += 1

                        if copied_combo_count > 0:
                            for relative_path, chart_svg in chart_downloads.items():
                                chart_file = files_dir / relative_path
                                chart_file.parent.mkdir(parents=True, exist_ok=True)
                                chart_file.write_bytes(chart_svg)
                            zip_path = shutil.make_archive(
                                str(tmpdir / f"{download_database}_Enrichment_Results"),
                                "zip",
                                files_dir,
                            )
                            zip_data = Path(zip_path).read_bytes()

                            st.download_button(
                                label=f"⬇️ Download {download_database} Enrichment Results (ZIP)",
                                data=zip_data,
                                file_name=f"{download_database}_Enrichment_Results.zip",
                                mime="application/zip"
                            )
                        else:
                            st.info(
                                "No combo result directories are available for download."
                            )
                else:
                    st.info("No combo results found.")
            else:
                st.info("No enrichment results available for download.")
