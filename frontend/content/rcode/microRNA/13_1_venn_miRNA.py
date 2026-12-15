import io
import os
import shutil
import zipfile
from pathlib import Path

import pandas as pd
import requests
import streamlit as st

from src.common.common import page_setup


page_setup()
st.title("🔵 miRNA DEG Venn Diagram")

FASTAPI_VENN = os.getenv(
    "FASTAPI_VENN",
    "http://design-pathway-backend:8000/api/venn/",
)

if "workspace" not in st.session_state:
    st.warning("⚠️ Workspace not initialized. Please go to Upload tab first.")
    st.stop()


def discover_mirna_deg_sets(output_root: Path) -> list[dict]:
    """Find registered miRNA DEG sets, including pre-registration results."""
    discovered = []
    seen = set()
    analysis_info_path = output_root / "analysis_info.csv"

    if analysis_info_path.exists():
        try:
            info = pd.read_csv(analysis_info_path)
            required = {
                "record_type",
                "mirna_deg_method",
                "mirna_filter",
                "mirna_path",
            }
            if required.issubset(info.columns):
                records = info[
                    info["record_type"].fillna("").astype(str)
                    == "mirna_deg_filter"
                ]
                for _, row in records.iterrows():
                    relative_path = Path(str(row["mirna_path"]))
                    if len(relative_path.parts) < 4 or relative_path.parts[-3] != "deg-miRNA":
                        continue
                    source_file = output_root / relative_path
                    key = (
                        str(row["mirna_deg_method"]),
                        str(row["mirna_filter"]),
                    )
                    if source_file.is_file() and key not in seen:
                        discovered.append(
                            {
                                "method": key[0],
                                "filter": key[1],
                                "path": str(row["mirna_path"]),
                            }
                        )
                        seen.add(key)
        except (pd.errors.EmptyDataError, pd.errors.ParserError):
            pass

    for combo_file in output_root.glob("*/deg-miRNA/combo_names.csv"):
        method = combo_file.parents[1].name
        try:
            combos = pd.read_csv(combo_file)["combo"].dropna().astype(str)
        except (KeyError, pd.errors.EmptyDataError, pd.errors.ParserError):
            continue

        for combo in combos:
            source_file = combo_file.parent / combo / "filtered_miRNA_list.csv"
            key = (method, combo)
            if source_file.is_file() and key not in seen:
                discovered.append(
                    {
                        "method": method,
                        "filter": combo,
                        "path": source_file.relative_to(output_root).as_posix(),
                    }
                )
                seen.add(key)

    return discovered


def conflicts_with_existing_analysis(
    output_root: Path,
    method_name: str,
    data_type: str,
) -> bool:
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


def zip_directory(directory: Path) -> bytes:
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        for file in directory.rglob("*"):
            if file.is_file():
                archive.write(file, file.relative_to(directory))
    return buffer.getvalue()

st.caption(
    "Freely compare any 2–4 miRNA DEG filtering results. "
    "Venn regions are registered as reusable Target Analysis inputs."
)
venn_configure, venn_run, venn_result, venn_download = st.tabs(
    ["⚙️ Configure", "🚀 Run", "📊 Result", "⬇️ Download"]
)

workspace = Path(st.session_state.workspace_analysis)
output_root = workspace / "csv-files" / "output"
available_sets = discover_mirna_deg_sets(output_root)

with venn_configure:
    if len(available_sets) < 2:
        st.info(
            "Run miRNA DEG Filtering until at least two filtered results "
            "are available."
        )
        selected_sets = []
        venn_name = "mirna_comparison"
    else:
        selected_indexes = st.multiselect(
            "Filtered miRNA DEG results (2–4)",
            options=list(range(len(available_sets))),
            max_selections=4,
            format_func=lambda index: (
                f"{available_sets[index]['method']} | "
                f"{available_sets[index]['filter']}"
            ),
            help="Any completed miRNA DEG filtering results can be compared.",
            key="mirna_venn_source_indexes",
        )
        selected_sets = [available_sets[index] for index in selected_indexes]
        venn_name = st.text_input(
            "Venn analysis name",
            value="mirna_comparison",
            help="The result is registered as a new analysis method.",
            key="mirna_venn_name",
        )
        st.write(f"Selected sets: **{len(selected_sets)} / 4**")

    direction = st.selectbox(
        "Direction",
        ["all", "up", "down"],
        help="Choose all miRNAs or filter by the sign of log2FoldChange.",
        key="mirna_venn_direction",
    )
    region_type = st.selectbox(
        "Venn region type",
        ["only", "and"],
        help="ONLY exports singleton-specific regions; AND exports exact intersections.",
        key="mirna_venn_region_type",
    )
    id_column = st.text_input(
        "miRNA ID column",
        value="miRNA",
        help=(
            "IDs in this column are used to identify miRNAs shared across the selected files. "
            "This column and log2FoldChange must exist in every selected file."
        ),
        key="mirna_venn_id_column",
    )

    st.session_state["mirna_venn_config"] = {
        "sets": selected_sets,
        "name": venn_name,
        "direction": direction,
        "region_type": region_type,
        "id_column": id_column,
    }

with venn_run:
    config = st.session_state.get("mirna_venn_config", {})
    selected_sets = config.get("sets", [])

    if len(selected_sets) < 2:
        st.info("Select at least two filtered miRNA DEG results in Configure.")
    else:
        for selected_set in selected_sets:
            st.write(
                f"- {selected_set['method']} | "
                f"{selected_set['filter']}"
            )

        requested_name = str(config.get("name", "mirna_comparison")).strip()
        source_names = {
            selected_set["method"].casefold() for selected_set in selected_sets
        }
        name_conflict = (
            requested_name.casefold() in source_names
            or conflicts_with_existing_analysis(output_root, requested_name, "mirna")
        )
        if name_conflict:
            st.error(
                "The Venn analysis name is already used by a source or another "
                "analysis. Enter a different name."
            )

        if st.button(
            "🚀 Run miRNA DEG Venn Diagram",
            use_container_width=True,
            key="run_mirna_venn",
            disabled=name_conflict or not requested_name,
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
                "data_type": "mirna",
                "sources": sources,
                "direction": config.get("direction", "all"),
                "region_type": config.get("region_type", "only"),
                "id_column": config.get("id_column", "miRNA"),
            }

            with st.spinner(
                f"Generating {payload['direction'].title()} / "
                f"{payload['region_type'].upper()} miRNA Venn results..."
            ):
                try:
                    response = requests.post(
                        FASTAPI_VENN,
                        json=payload,
                        timeout=600,
                    )
                    if response.status_code != 200:
                        st.error(f"Server error: {response.text}")
                    else:
                        method_name = response.headers.get("X-Venn-Method")
                        if not method_name:
                            st.error(
                                "The backend did not return a Venn method name."
                            )
                        else:
                            result_dir = output_root / method_name
                            if result_dir.exists():
                                shutil.rmtree(result_dir)
                            result_dir.mkdir(parents=True, exist_ok=True)

                            archive_path = output_root / f"{method_name}.zip"
                            archive_path.write_bytes(response.content)
                            shutil.unpack_archive(
                                str(archive_path),
                                extract_dir=str(output_root),
                            )
                            archive_path.unlink()

                            st.session_state[
                                "selected_mirna_venn_method"
                            ] = method_name
                            st.success(
                                "miRNA Venn analysis completed and registered "
                                f"as '{method_name}'."
                            )
                except requests.exceptions.Timeout:
                    st.error("Venn analysis timed out after 10 minutes.")
                except requests.exceptions.RequestException as error:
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
                    & info["data_type"].fillna("").astype(str).eq("mirna")
                ]
                venn_methods = (
                    records["analysis_type"].dropna().astype(str).unique().tolist()
                )
        except (KeyError, pd.errors.EmptyDataError, pd.errors.ParserError):
            venn_methods = []

    if not venn_methods:
        st.info("No miRNA Venn results are available yet.")
    else:
        default_method = st.session_state.get("selected_mirna_venn_method")
        default_index = (
            venn_methods.index(default_method)
            if default_method in venn_methods
            else 0
        )
        result_method = st.selectbox(
            "miRNA Venn result",
            venn_methods,
            index=default_index,
            key="mirna_venn_result_method",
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
                available_directions,
                direction_tabs,
            ):
                with direction_tab:
                    plot_file = result_dir / "plots" / f"venn_{direction}.png"
                    st.image(
                        str(plot_file),
                        caption=f"{direction.title()} miRNA DEG Venn",
                    )

                    sizes_file = result_dir / "region_sizes.csv"
                    if sizes_file.exists():
                        sizes = pd.read_csv(sizes_file)
                        sizes = sizes[sizes["direction"] == direction.upper()]
                        st.dataframe(
                            sizes,
                            use_container_width=True,
                            hide_index=True,
                        )

        combo_file = result_dir / "deg-miRNA" / "combo_names.csv"
        if combo_file.exists():
            combos = pd.read_csv(combo_file)["combo"].dropna().tolist()
            if combos:
                selected_region = st.selectbox(
                    "Venn region miRNA list",
                    combos,
                    key="mirna_venn_region_result",
                )
                mirna_file = (
                    result_dir
                    / "deg-miRNA"
                    / selected_region
                    / "filtered_miRNA_list.csv"
                )
                if mirna_file.exists():
                    mirnas = pd.read_csv(mirna_file)
                    st.write(f"miRNAs: **{len(mirnas)}**")
                    st.dataframe(mirnas, use_container_width=True)

with venn_download:
    selected_method = st.session_state.get("mirna_venn_result_method")
    if selected_method and (output_root / selected_method).is_dir():
        selected_dir = output_root / selected_method
        st.download_button(
            "⬇️ Download miRNA Venn Results (ZIP)",
            data=zip_directory(selected_dir),
            file_name=f"{selected_method}.zip",
            mime="application/zip",
            use_container_width=True,
        )
    else:
        st.info("Select or generate a miRNA Venn result first.")
