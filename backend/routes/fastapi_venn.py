from pathlib import Path
import csv
import re
import shutil
import subprocess
import tempfile
import zipfile

from fastapi import APIRouter, BackgroundTasks, HTTPException
from fastapi.responses import FileResponse
from pydantic import BaseModel

from routes.analysis_parameters import save_parameters


router = APIRouter(prefix="/venn", tags=["Venn"])


class VennSource(BaseModel):
    method: str
    combo: str


class VennRequest(BaseModel):
    workspace: str
    name: str
    sources: list[VennSource]
    data_type: str = "deg"
    direction: str = "all"
    region_type: str = "only"
    id_column: str = "ENTREZID"


def _valid_method_name(value: str) -> bool:
    """Accept a folder name as entered without rewriting it."""
    return bool(
        value
        and value not in {".", ".."}
        and re.fullmatch(r"[\w .-]+", value)
    )


def _name_conflicts(
    output_root: Path,
    method_name: str,
    data_type: str,
    source_methods: list[str],
) -> bool:
    """Protect source and non-Venn analysis folders from replacement."""
    if method_name.casefold() in {method.casefold() for method in source_methods}:
        return True

    info_path = output_root / "analysis_info.csv"
    matches = []
    if info_path.is_file():
        with info_path.open("r", newline="", encoding="utf-8-sig") as handle:
            matches = [
                row
                for row in csv.DictReader(handle)
                if row.get("analysis_type", "").casefold() == method_name.casefold()
            ]

    if matches:
        return not all(
            row.get("record_type") == "venn"
            and row.get("data_type") == data_type
            for row in matches
        )

    existing_dir = output_root / method_name
    if not existing_dir.exists():
        return False
    venn_info = existing_dir / "venn_info.csv"
    if not venn_info.is_file():
        return True
    with venn_info.open("r", newline="", encoding="utf-8-sig") as handle:
        first_row = next(csv.DictReader(handle), {})
    return first_row.get("data_type") != data_type


def _register_venn_method(
    output_root: Path,
    method_name: str,
    data_type: str,
    result_dir: Path,
) -> None:
    """Register a Venn result and its reusable region gene sets."""
    info_path = output_root / "analysis_info.csv"
    rows = []
    fieldnames = ["analysis_type"]
    if info_path.is_file():
        with info_path.open("r", newline="", encoding="utf-8-sig") as handle:
            reader = csv.DictReader(handle)
            fieldnames = reader.fieldnames or fieldnames
            rows = list(reader)

    if data_type == "mirna":
        fieldnames = [
            field
            for field in fieldnames
            if field not in {"deg_method", "deg_filter", "deg_path"}
        ]
    else:
        fieldnames = [
            field
            for field in fieldnames
            if field not in {"mirna_deg_method", "mirna_filter", "mirna_path"}
        ]

    registry_fields = ["analysis_type", "record_type", "data_type"]
    if data_type == "mirna":
        registry_fields.extend(["mirna_deg_method", "mirna_filter", "mirna_path"])
    else:
        registry_fields.extend(["deg_method", "deg_filter", "deg_path"])
    fieldnames = list(dict.fromkeys([*fieldnames, *registry_fields]))
    rows = [
        row
        for row in rows
        if not (
            row.get("analysis_type", "").casefold() == method_name.casefold()
            or (
                row.get("record_type") == "venn"
                and (
                    row.get("deg_method") == method_name
                    or row.get("mirna_deg_method") == method_name
                )
            )
        )
    ]
    rows.append(
        {
            "analysis_type": method_name,
            "record_type": "venn",
            "data_type": data_type,
        }
    )

    result_relative_dir = "deg-miRNA" if data_type == "mirna" else "deg"
    result_file_name = (
        "filtered_miRNA_list.csv" if data_type == "mirna" else "filtered_gene_list.csv"
    )
    combo_path = result_dir / result_relative_dir / "combo_names.csv"
    combos = []
    if combo_path.is_file():
        with combo_path.open("r", newline="", encoding="utf-8-sig") as handle:
            combos = [
                row.get("combo", "")
                for row in csv.DictReader(handle)
                if row.get("combo")
            ]
    if not combos:
        result_root = result_dir / result_relative_dir
        combos = [
            path.parent.name
            for path in sorted(result_root.glob(f"*/{result_file_name}"))
        ]

    for combo in combos:
        result_file = result_dir / result_relative_dir / combo / result_file_name
        if not result_file.is_file():
            continue
        if data_type == "mirna":
            rows.append(
                {
                    "analysis_type": "",
                    "record_type": "venn",
                    "mirna_deg_method": method_name,
                    "mirna_filter": combo,
                    "mirna_path": result_file.relative_to(output_root).as_posix(),
                    "data_type": data_type,
                }
            )
        else:
            rows.append(
                {
                    "analysis_type": "",
                    "record_type": "venn",
                    "deg_method": method_name,
                    "deg_filter": combo,
                    "deg_path": result_file.relative_to(output_root).as_posix(),
                    "data_type": data_type,
                }
            )

    with info_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(
            {field: row.get(field, "") for field in fieldnames}
            for row in rows
        )


@router.post("/")
def run_venn(background_tasks: BackgroundTasks, request: VennRequest):
    if not 2 <= len(request.sources) <= 4:
        raise HTTPException(status_code=400, detail="Select between 2 and 4 DEG sets.")
    if request.data_type not in {"deg", "mirna"}:
        raise HTTPException(status_code=400, detail="data_type must be 'deg' or 'mirna'.")
    if request.direction not in {"all", "up", "down"}:
        raise HTTPException(status_code=400, detail="direction must be 'all', 'up', or 'down'.")
    if request.region_type not in {"only", "and"}:
        raise HTTPException(status_code=400, detail="region_type must be 'only' or 'and'.")
    if not request.id_column.strip():
        raise HTTPException(status_code=400, detail="id_column is required.")

    method_name = request.name.strip()
    if not _valid_method_name(method_name):
        raise HTTPException(status_code=400, detail="A valid Venn analysis name is required.")

    workspace = Path(request.workspace).resolve()
    output_root = workspace / "csv-files" / "output"
    if _name_conflicts(
        output_root,
        method_name,
        request.data_type,
        [source.method for source in request.sources],
    ):
        raise HTTPException(
            status_code=409,
            detail="The Venn analysis name is already used by a source or another analysis.",
        )

    source_args: list[str] = []
    for source in request.sources:
        source_args.extend([source.method, source.combo])

    r_script = Path(__file__).resolve().parent.parent / "rcode" / "run_venn_deg.R"
    command = [
        "Rscript",
        str(r_script),
        request.workspace,
        method_name,
        request.data_type,
        request.direction,
        request.region_type,
        request.id_column.strip(),
        *source_args,
    ]
    result = subprocess.run(
        command,
        capture_output=True,
        text=True,
    )
    if result.returncode != 0:
        raise HTTPException(
            status_code=500,
            detail=f"Venn analysis failed:\n{result.stderr}",
        )

    result_prefix = "VENN_RESULT_DIR="
    result_lines = [
        line.removeprefix(result_prefix)
        for line in result.stdout.splitlines()
        if line.startswith(result_prefix)
    ]
    if len(result_lines) != 1:
        raise HTTPException(status_code=500, detail="R did not return a result path.")

    result_dir = Path(result_lines[0]).resolve()
    try:
        relative_result = result_dir.relative_to(workspace)
    except ValueError as error:
        raise HTTPException(status_code=500, detail="Invalid Venn result path.") from error
    if relative_result != Path("csv-files", "output", method_name):
        raise HTTPException(status_code=500, detail="Invalid Venn result path.")
    if not result_dir.is_dir():
        raise HTTPException(status_code=500, detail="Venn result directory was not created.")
    if not any((result_dir / "plots").glob("venn_*.png")):
        raise HTTPException(status_code=500, detail="Venn analysis did not produce a plot image.")

    _register_venn_method(output_root, method_name, request.data_type, result_dir)

    if workspace.name.casefold() == "mrna":
        save_parameters(
            result_dir,
            "venn",
            request.model_dump(exclude={"workspace"}),
        )

    temp_dir = Path(tempfile.mkdtemp(prefix="venn_result_"))
    zip_path = temp_dir / f"{method_name}.zip"
    analysis_info = output_root / "analysis_info.csv"
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as archive:
        for file in result_dir.rglob("*"):
            if file.is_file():
                archive.write(file, file.relative_to(output_root))
        if analysis_info.is_file():
            archive.write(analysis_info, analysis_info.relative_to(output_root))

    background_tasks.add_task(shutil.rmtree, temp_dir, True)
    return FileResponse(
        zip_path,
        media_type="application/zip",
        filename=f"{method_name}.zip",
        headers={"X-Venn-Method": method_name},
    )
