import io
import os
import shutil
import zipfile
from pathlib import Path

import pandas as pd
import requests
import streamlit as st

from src.common.analysis_parameters import load_parameters



def render_deg_venn(params):
    st.title("🔵 DEG Venn Diagram")

    FASTAPI_VENN = os.getenv(
        "FASTAPI_VENN",
        "http://design-pathway-backend:8000/api/venn/",
    )

    if "workspace" not in st.session_state:
        st.warning("⚠️ Workspace not initialized. Please go to Upload tab first.")
        st.stop()


    def discover_deg_sets(output_root):
        """Return registered DEG filter results whose source CSV still exists."""
        discovered = []
        analysis_info = output_root / "analysis_info.csv"
        if not analysis_info.exists():
            return discovered

        try:
            info = pd.read_csv(analysis_info)
        except (pd.errors.EmptyDataError, pd.errors.ParserError):
            return discovered

        required = {"record_type", "deg_method", "deg_filter", "deg_path"}
        if not required.issubset(info.columns):
            return discovered

        records = info[info["record_type"].fillna("").astype(str) == "deg_filter"]
        for _, row in records.iterrows():
            method = str(row["deg_method"])
            deg_filter = str(row["deg_filter"])
            relative_path = str(row["deg_path"])
            source_file = output_root / relative_path
            if source_file.is_file():
                discovered.append(
                    {
                        "method": method,
                        "filter": deg_filter,
                        "path": relative_path,
                    }
                )
        return discovered


    def conflicts_with_existing_analysis(output_root, method_name, data_type):
        """Return True when the name belongs to a non-matching existing analysis."""
        analysis_info = output_root / "analysis_info.csv"
        if not method_name or not analysis_info.exists():
            return False
        try:
            info = pd.read_csv(analysis_info)
        except (pd.errors.EmptyDataError, pd.errors.ParserError):
            return False
        if "analysis_type" not in info.columns:
            return False

        matches = info[
            info["analysis_type"].fillna("").astype(str).str.casefold()
            == method_name.casefold()
        ]
        if matches.empty:
            return False

        record_types = matches.get("record_type", pd.Series(index=matches.index, dtype="object"))
        data_types = matches.get("data_type", pd.Series(index=matches.index, dtype="object"))
        return not (
            record_types.fillna("").astype(str).eq("venn").all()
            and data_types.fillna("").astype(str).eq(data_type).all()
        )


    def zip_directory(directory):
        buffer = io.BytesIO()
        with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
            for file in directory.rglob("*"):
                if file.is_file():
                    archive.write(file, file.relative_to(directory))
        return buffer.getvalue()


    def extract_result_archive(
        response: requests.Response,
        output_dir: Path,
        method_name: str,
    ) -> Path:
        """Extract a backend result ZIP and verify its Venn artifacts."""
        output_dir.mkdir(parents=True, exist_ok=True)
        archive_path = output_dir / "result.zip"
        archive_path.write_bytes(response.content)
        try:
            shutil.unpack_archive(str(archive_path), extract_dir=str(output_dir))
        finally:
            archive_path.unlink(missing_ok=True)

        result_dir = output_dir / method_name
        if (
            not any((result_dir / "plots").glob("venn_*.png"))
            or not (result_dir / "parameters.json").is_file()
        ):
            raise ValueError(
                "Result archive did not include the Venn plot and parameters.json."
            )
        return result_dir


    st.caption(
        "Freely compare any 2–4 DEG filtering results registered in analysis_info.csv. "
        "Venn regions are saved as reusable Pathway gene sets."
    )
    venn_configure, venn_run, venn_result, venn_download = st.tabs(
        ["⚙️ Configure", "🚀 Run", "📊 Result", "⬇️ Download"]
    )

    workspace = Path(st.session_state.workspace_analysis)
    output_root = workspace / "csv-files" / "output"
    available_sets = discover_deg_sets(output_root)

    with venn_configure:
        venn_name = st.text_input(
            "Venn analysis name",
            value="comparison",
            key="venn_name",
            help="This becomes the method and output folder name.",
        )
        parameters_path = output_root / venn_name.strip() / "parameters.json"
        saved_parameters = load_parameters(parameters_path)
        saved_sources = {
            (str(source.get("method", "")), str(source.get("combo", "")))
            for source in saved_parameters.get("sources", [])
            if isinstance(source, dict)
        }
        saved_indexes = [
            index
            for index, available_set in enumerate(available_sets)
            if (available_set["method"], available_set["filter"]) in saved_sources
        ]

        if len(available_sets) < 2:
            st.info(
                "Run DEG Filtering until at least two filtered DEG results are "
                "registered in analysis_info.csv."
            )
            selected_sets = []
        else:
            selected_indexes = st.multiselect(
                "Filtered DEG results (2–4)",
                options=list(range(len(available_sets))),
                default=saved_indexes,
                max_selections=4,
                key=f"venn_selected_indexes_{venn_name}",
                format_func=lambda index: (
                    f"{available_sets[index]['method']} | "
                    f"{available_sets[index]['filter']}"
                ),
                help="Any registered DEG filtering results can be compared.",
            )
            selected_sets = [available_sets[index] for index in selected_indexes]
            st.write(f"Selected sets: **{len(selected_sets)} / 4**")

        direction_options = ["all", "up", "down"]
        direction = st.selectbox(
            "Direction",
            direction_options,
            index=(direction_options.index(saved_parameters["direction"])
                   if saved_parameters.get("direction") in direction_options else 0),
            key=f"venn_direction_{venn_name}",
            help="Choose all DEGs or filter by the sign of log2FoldChange.",
        )
        region_type_options = ["only", "and"]
        region_type = st.selectbox(
            "Venn region type",
            region_type_options,
            index=(region_type_options.index(saved_parameters["region_type"])
                   if saved_parameters.get("region_type") in region_type_options else 0),
            key=f"venn_region_type_{venn_name}",
            help="ONLY exports singleton-specific regions; AND exports exact intersections.",
        )
        id_column = st.text_input(
            "Gene ID column",
            value=saved_parameters.get("id_column", "ENTREZID"),
            key=f"venn_id_column_{venn_name}",
            help="This column and log2FoldChange must exist in every selected file.",
        )

        venn_payload = {
            "sets": selected_sets,
            "name": venn_name,
            "direction": direction,
            "region_type": region_type,
            "id_column": id_column,
        }
        if st.button("💾 Save Configuration", key="save_venn_configuration", use_container_width=True):
            st.session_state["venn_config"] = venn_payload
            st.success("Configuration saved.")

    with venn_run:
        config = st.session_state.get("venn_config")
        is_stale = config != venn_payload
        selected_sets = (config or {}).get("sets", [])
        if len(selected_sets) < 2:
            st.info("Configure 탭에서 DEG 결과를 2개 이상 선택해주세요.")
        else:
            for selected_set in selected_sets:
                st.write(
                    f"- {selected_set['method']} | {selected_set['filter']}"
                )

            requested_name = str(config.get("name", "comparison")).strip()
            source_names = {
                selected_set["method"].casefold() for selected_set in selected_sets
            }
            name_conflict = (
                requested_name.casefold() in source_names
                or conflicts_with_existing_analysis(output_root, requested_name, "deg")
            )
            if name_conflict:
                st.error(
                    "The Venn analysis name is already used by a source or another "
                    "analysis. Enter a different name."
                )
            if is_stale:
                st.warning("Configure 탭에서 설정이 저장된 값과 달라졌습니다. Run 전에 'Save Configuration'을 다시 눌러주세요.")

            if st.button(
                "🚀 Run DEG Venn Diagram",
                use_container_width=True,
                disabled=name_conflict or not requested_name or is_stale,
            ):
                sources = []
                for selected_set in selected_sets:
                    method = selected_set["method"]
                    combo = selected_set["filter"]
                    sources.append(
                        {
                            "method": method,
                            "combo": combo,
                        }
                    )

                payload = {
                    "workspace": str(workspace),
                    "name": requested_name,
                    "sources": sources,
                    "direction": config.get("direction", "all"),
                    "region_type": config.get("region_type", "only"),
                    "id_column": config.get("id_column", "ENTREZID"),
                }
                with st.spinner(
                    f"Generating {payload['direction'].title()} / "
                    f"{payload['region_type'].upper()} Venn results..."
                ):
                    try:
                        response = requests.post(FASTAPI_VENN, json=payload, timeout=600)
                        if response.status_code != 200:
                            st.error(f"Server error: {response.text}")
                        else:
                            method_name = response.headers.get("X-Venn-Method")
                            if not method_name:
                                st.error("The backend did not return a Venn method name.")
                            else:
                                result_dir = output_root / method_name
                                if result_dir.exists():
                                    shutil.rmtree(result_dir)
                                extract_result_archive(response, output_root, method_name)

                                st.session_state["selected_venn_method"] = method_name
                                st.success(
                                    f"Venn analysis completed and registered as '{method_name}'."
                                )
                    except requests.exceptions.Timeout:
                        st.error("Venn analysis timed out after 10 minutes.")
                    except (
                        requests.exceptions.RequestException,
                        ValueError,
                        shutil.ReadError,
                    ) as error:
                        st.error(f"Connection failed: {error}")

    with venn_result:
        venn_methods = []
        analysis_info_path = output_root / "analysis_info.csv"
        if analysis_info_path.exists():
            try:
                info = pd.read_csv(analysis_info_path)
                required = {"analysis_type", "record_type", "data_type"}
                if required.issubset(info.columns):
                    records = info[
                        info["record_type"].fillna("").astype(str).eq("venn")
                        & info["data_type"].fillna("").astype(str).eq("deg")
                    ]
                    venn_methods = (
                        records["analysis_type"].dropna().astype(str).unique().tolist()
                    )
            except (KeyError, pd.errors.EmptyDataError, pd.errors.ParserError):
                venn_methods = []

        if not venn_methods:
            st.info("No Venn results are available yet.")
        else:
            default_method = st.session_state.get("selected_venn_method")
            default_index = (
                venn_methods.index(default_method) if default_method in venn_methods else 0
            )
            result_method = st.selectbox(
                "Venn result",
                venn_methods,
                index=default_index,
                key="venn_result_method",
            )
            result_dir = output_root / result_method
            available_directions = [
                direction
                for direction in ["all", "up", "down"]
                if (result_dir / "plots" / f"venn_{direction}.png").exists()
            ]
            if not available_directions:
                st.info("No Venn plot was found for this result.")
            else:
                direction_tabs = st.tabs(
                    [direction.title() for direction in available_directions]
                )
                for direction, direction_tab in zip(
                    available_directions, direction_tabs
                ):
                    with direction_tab:
                        plot_file = result_dir / "plots" / f"venn_{direction}.png"
                        st.image(str(plot_file), caption=f"{direction.title()} DEG Venn")

                        sizes_file = result_dir / "region_sizes.csv"
                        if sizes_file.exists():
                            sizes = pd.read_csv(sizes_file)
                            sizes = sizes[sizes["direction"] == direction.upper()]
                            st.dataframe(sizes, use_container_width=True, hide_index=True)

            combo_file = result_dir / "deg" / "combo_names.csv"
            if combo_file.exists():
                combos = pd.read_csv(combo_file)["combo"].dropna().tolist()
                if combos:
                    selected_region = st.selectbox(
                        "Venn region gene list", combos, key="venn_region_result"
                    )
                    genes_file = (
                        result_dir / "deg" / selected_region / "filtered_gene_list.csv"
                    )
                    if genes_file.exists():
                        genes = pd.read_csv(genes_file)
                        st.write(f"Genes: **{len(genes)}**")
                        st.dataframe(genes, use_container_width=True)

    with venn_download:
        selected_method = st.session_state.get("venn_result_method")
        if selected_method and (output_root / selected_method).is_dir():
            selected_dir = output_root / selected_method
            st.download_button(
                "⬇️ Download Venn Results (ZIP)",
                data=zip_directory(selected_dir),
                file_name=f"{selected_method}.zip",
                mime="application/zip",
                use_container_width=True,
            )
        else:
            st.info("Select or generate a Venn result first.")
