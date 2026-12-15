import subprocess
import tempfile
import zipfile
import csv
import shutil
from pathlib import Path
from typing import Literal

from fastapi import APIRouter, BackgroundTasks, HTTPException
from fastapi.responses import FileResponse
from pydantic import BaseModel


router = APIRouter(prefix="/deg-miRNA", tags=["DEG-miRNA"])


def _validate_mirna_method(output_root: Path, method: str) -> None:
    merged_path = output_root / method / f"merged_results_{method}.csv"
    if not merged_path.is_file():
        raise HTTPException(
            status_code=400,
            detail=f"merged result file not found for method: {method}",
        )

    with merged_path.open("r", newline="", encoding="utf-8-sig") as handle:
        try:
            header = next(csv.reader(handle))
        except StopIteration as error:
            raise HTTPException(
                status_code=400,
                detail=f"merged result file is empty for method: {method}",
            ) from error

    if "mirna" not in {column.strip().casefold() for column in header}:
        raise HTTPException(
            status_code=400,
            detail="Please select a miRNA statistical analysis method.",
        )


def _register_mirna_deg_filters(output_root: Path, method: str, result_dir: Path) -> None:
    """Replace this method's miRNA DEG-filter records while preserving analysis rows."""
    info_path = output_root / "analysis_info.csv"
    rows = []
    fieldnames = ["analysis_type"]
    if info_path.is_file():
        with info_path.open("r", newline="", encoding="utf-8-sig") as handle:
            reader = csv.DictReader(handle)
            fieldnames = reader.fieldnames or fieldnames
            rows = list(reader)

    registry_fields = [
        "analysis_type",
        "record_type",
        "mirna_deg_method",
        "mirna_filter",
        "mirna_path",
    ]
    fieldnames = list(dict.fromkeys([*fieldnames, *registry_fields]))
    rows = [
        row
        for row in rows
        if not (
            row.get("record_type") == "mirna_deg_filter"
            and row.get("mirna_deg_method") == method
        )
    ]

    combo_path = result_dir / "combo_names.csv"
    if combo_path.is_file():
        with combo_path.open("r", newline="", encoding="utf-8-sig") as handle:
            combos = [
                row.get("combo", "")
                for row in csv.DictReader(handle)
                if row.get("combo")
            ]
        for combo in combos:
            mirna_file = result_dir / combo / "filtered_miRNA_list.csv"
            if mirna_file.is_file():
                rows.append(
                    {
                        "analysis_type": "",
                        "record_type": "mirna_deg_filter",
                        "mirna_deg_method": method,
                        "mirna_filter": combo,
                        "mirna_path": mirna_file.relative_to(output_root).as_posix(),
                    }
                )

    with info_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


class DegRequest(BaseModel):
    workspace: str
    method: str
    fc_input: str
    pval_input: str
    direction: Literal["all", "up", "down"] = "all"
    pvalue_column: Literal["padj", "pvalue"] = "padj"


@router.post("/")
async def run_deg(request: DegRequest, background_tasks: BackgroundTasks):
    output_root = Path(request.workspace) / "csv-files" / "output"
    _validate_mirna_method(output_root, request.method)

    deg_root = (
        Path(request.workspace)
        / "csv-files"
        / "output"
        / request.method
        / "deg-miRNA"
    )
    if deg_root.exists():
        shutil.rmtree(deg_root)
    deg_root.mkdir(parents=True, exist_ok=True)

    r_script = Path(__file__).resolve().parent.parent / "rcode" / "run_deg_miRNA.R"
    command = [
        "Rscript",
        str(r_script),
        request.workspace,
        request.method,
        request.fc_input,
        request.pval_input,
        request.direction,
        request.pvalue_column,
    ]

    try:
        result = subprocess.run(command, text=True, capture_output=True)
        if result.stdout:
            print(result.stdout)
        if result.returncode != 0:
            raise HTTPException(
                status_code=500,
                detail=f"Rscript execution failed:\n{result.stderr}",
            )

        _register_mirna_deg_filters(
            Path(request.workspace) / "csv-files" / "output",
            request.method,
            deg_root,
        )

        analysis_info = output_root / "analysis_info.csv"
        # Keep the response archive outside results shared with the frontend.
        with tempfile.NamedTemporaryFile(prefix="deg_", suffix=".zip", delete=False) as archive_file:
            zip_path = Path(archive_file.name)
        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as archive:
            combo_file = deg_root / "combo_names.csv"
            if combo_file.exists():
                archive.write(combo_file, combo_file.relative_to(output_root))
            for path in deg_root.glob("background_*.csv"):
                archive.write(path, path.relative_to(output_root))
            for path in deg_root.glob("*/filtered_miRNA_list.csv"):
                archive.write(path, path.relative_to(output_root))
            if analysis_info.is_file():
                archive.write(analysis_info, analysis_info.relative_to(output_root))

        background_tasks.add_task(zip_path.unlink, missing_ok=True)
        return FileResponse(zip_path, media_type="application/zip", filename="deg.zip")
    except HTTPException:
        raise
    except Exception as error:
        raise HTTPException(status_code=500, detail=str(error)) from error
