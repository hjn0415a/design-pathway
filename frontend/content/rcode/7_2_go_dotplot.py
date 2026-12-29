import os
import shutil
import tempfile
from pathlib import Path

import pandas as pd
import requests
import streamlit as st

from src.common.analysis_parameters import load_parameters



def render_go_dotplot(params):
    st.title("📈 Enrichment Dotplot")

    FASTAPI_ENRICH = os.getenv(
        "FASTAPI_ENRICH",
        "http://design-pathway-backend:8000/api/enrichplot",
    )
    FASTAPI_ENRICH_PLOT = os.getenv(
        "FASTAPI_ENRICH_PLOT",
        f"{FASTAPI_ENRICH.rstrip('/')}/plot",
    )


    def get_analysis_targets(database):
        if database == "Reactome":
            return [("Reactome", "Reactome", "Reactome")]
        return [
            ("BP", "BP", "GO_BP"),
            ("CC", "CC", "GO_CC"),
            ("MF", "MF", "GO_MF"),
        ]


    workspace = Path(st.session_state.workspace_analysis)

    # 분석 방법은 Pathway enrichment 상단에서 공통으로 선택됩니다.
    selected_method = st.session_state.get("pathway_enrichment_method")
    if not selected_method:
        st.warning("분석 방법을 찾을 수 없습니다. DESeq2 분석을 먼저 실행해주세요.")
        st.stop()


    def dotplot_dir(method: str) -> Path:
        """Return the method-level directory shared by all dotplot settings."""
        return workspace / "csv-files" / "output" / method / "deg" / "dotplot"


    def extract_result_archive(response: requests.Response, output_dir: Path) -> None:
        """Extract a backend result ZIP and verify its dotplot artifacts."""
        output_dir.mkdir(parents=True, exist_ok=True)
        archive_path = output_dir / "result.zip"
        archive_path.write_bytes(response.content)
        try:
            shutil.unpack_archive(str(archive_path), extract_dir=str(output_dir))
        finally:
            archive_path.unlink(missing_ok=True)
        if not any(output_dir.rglob("*_dotplot.svg")) or not (output_dir / "dotplot" / "parameters.json").is_file():
            raise ValueError("Result archive did not include the dotplot SVG and parameters.json.")


    configure_tab, run_tab, result_tab, download_tab = st.tabs(
        ["⚙️ Configure", "📈 Generate Plot", "🖼️ Result", "⬇️ Download"]
    )

    with configure_tab:
        saved_parameters = load_parameters(dotplot_dir(selected_method) / "parameters.json")
        database_options = ["GO", "Reactome"]
        database = st.selectbox(
            "Database",
            database_options,
            index=(
                database_options.index(saved_parameters["database"])
                if saved_parameters.get("database") in database_options
                else 0
            ),
            key=f"go_dotplot_database_{selected_method}",
        )
        show_category = st.number_input(
            "Number of categories to show",
            min_value=1,
            value=int(saved_parameters.get("showCategory", 10)),
            step=1,
            key=f"go_dotplot_categories_{selected_method}",
        )
        plot_width = st.number_input(
            "Plot width",
            min_value=0.5,
            value=float(saved_parameters.get("plot_width", 8.0)),
            step=0.5,
            key=f"go_dotplot_width_{selected_method}",
        )
        plot_height = st.number_input(
            "Plot height",
            min_value=0.5,
            value=float(saved_parameters.get("plot_height", 6.0)),
            step=0.5,
            key=f"go_dotplot_height_{selected_method}",
        )

        go_dotplot_payload = {
            "workspace": str(workspace),
            "method": selected_method,
            "showCategory": int(show_category),
            "plot_width": float(plot_width),
            "plot_height": float(plot_height),
            "database": database,
        }
        # Save Configuration을 눌러야 세션에 실행용 설정이 저장됩니다.
        if st.button("💾 Save Configuration", key="save_go_dotplot_configuration", use_container_width=True):
            st.session_state["go_dotplot_params"] = go_dotplot_payload
            st.success("Configuration saved.")

    with run_tab:
        current_dotplot_dir = (
            workspace / "csv-files" / "output" / selected_method / "deg"
            if selected_method else None
        )
        if current_dotplot_dir:
            st.session_state["go_dotplot_output_dir"] = current_dotplot_dir

        saved_go_dotplot_params = st.session_state.get("go_dotplot_params")
        deg_dir = workspace / "csv-files" / "output" / selected_method / "deg"
        targets = get_analysis_targets(database)
        rds_files = []
        for _, directory, prefix_suffix in targets:
            for combo_dir in deg_dir.iterdir() if deg_dir.exists() else []:
                analysis_dir = combo_dir / directory
                if analysis_dir.exists():
                    rds_files.extend(
                        analysis_dir.glob(
                            f"*_{prefix_suffix}_enrichResult.rds"
                        )
                    )

        st.write(f"{database} analysis objects found: {len(rds_files)}")

        is_stale = saved_go_dotplot_params != go_dotplot_payload
        if not rds_files:
            st.warning(
                f"No {database} analysis RDS files were found. "
                f"Run {database} Analysis first."
            )
        elif saved_go_dotplot_params is None:
            st.warning("아직 설정을 저장하지 않았습니다. Run 전에 'Save Configuration'을 눌러주세요.")
        elif is_stale:
            st.warning("Configure 탭에서 설정이 저장된 값과 달라졌습니다. Run 전에 'Save Configuration'을 다시 눌러주세요.")

        if st.button(f"📈 Generate {database} Dotplots", disabled=not rds_files or is_stale):
            with st.spinner(f"Generating dotplots from {database} analysis results..."):
                try:
                    response = requests.post(
                        FASTAPI_ENRICH_PLOT,
                        json=saved_go_dotplot_params,
                        stream=False,
                    )

                    if response.status_code != 200:
                        st.error(f"Server error: {response.text}")
                    else:
                        extract_result_archive(response, deg_dir)

                        st.success(f"{database} dotplots generated successfully.")
                except (requests.exceptions.RequestException, ValueError, shutil.ReadError) as exc:
                    st.error(f"Connection failed: {exc}")

    with result_tab:
        result_method = selected_method
        result_database = database
        deg_dir = st.session_state.get("go_dotplot_output_dir")
        if not deg_dir:
            st.info("Select an analysis method first.")
            st.stop()
        combo_csv = deg_dir / "combo_names.csv"

        if not combo_csv.exists():
            st.info(f"No {result_database} dotplot results are available.")
        else:
            combos = pd.read_csv(combo_csv)["combo"].tolist()
            targets = get_analysis_targets(result_database)
            analysis_tabs = st.tabs([target[0] for target in targets])

            for analysis_tab, (_, directory, prefix_suffix) in zip(
                analysis_tabs,
                targets,
            ):
                with analysis_tab:
                    plot_items = []
                    for combo in combos:
                        file_prefix = f"{result_method}_{combo}_{prefix_suffix}"
                        plot_file = (
                            deg_dir
                            / combo
                            / directory
                            / f"{file_prefix}_dotplot.svg"
                        )
                        plot_items.append((combo, plot_file))

                    for index in range(0, len(plot_items), 2):
                        columns = st.columns(2, gap="large")
                        row_items = plot_items[index:index + 2]

                        for column, (combo, plot_file) in zip(columns, row_items):
                            with column:
                                st.markdown(f"### {combo}")
                                if plot_file.exists():
                                    st.image(str(plot_file), width=680)
                                else:
                                    st.info("No dotplot available.")

    with download_tab:
        download_method = selected_method
        download_database = database
        deg_dir = st.session_state.get("go_dotplot_output_dir")
        if not deg_dir:
            st.info("Select an analysis method first.")
            st.stop()
        targets = get_analysis_targets(download_database)
        plot_files = []
        for _, directory, prefix_suffix in targets:
            for combo_dir in deg_dir.iterdir() if deg_dir.exists() else []:
                analysis_dir = combo_dir / directory
                if analysis_dir.exists():
                    plot_files.extend(
                        analysis_dir.glob(f"*_{prefix_suffix}_dotplot.svg")
                    )

        if not plot_files:
            st.info(f"No {download_database} dotplots are available for download.")
        else:
            with tempfile.TemporaryDirectory() as tmpdir:
                tmpdir_path = Path(tmpdir)
                files_dir = tmpdir_path / f"{download_database}_Dotplots"

                for plot_file in plot_files:
                    relative_path = plot_file.relative_to(deg_dir)
                    target_file = files_dir / relative_path
                    target_file.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(plot_file, target_file)

                archive_path = shutil.make_archive(
                    str(tmpdir_path / f"{download_database}_Dotplots"),
                    "zip",
                    files_dir,
                )

                with open(archive_path, "rb") as archive:
                    st.download_button(
                        label=f"⬇️ Download {download_database} Dotplots (ZIP)",
                        data=archive,
                        file_name=f"{download_database}_Dotplots.zip",
                        mime="application/zip",
                    )
