import logging
import subprocess
import zipfile
from pathlib import Path

from fastapi import APIRouter, HTTPException
from fastapi.responses import FileResponse
from pydantic import BaseModel


logger = logging.getLogger(__name__)
router = APIRouter(prefix="/targetanalysis-miRNA", tags=["miRNA Target Analysis"])


class TargetAnalysisRequest(BaseModel):
    workspace: str
    method: str
    species: str = "hsa"


@router.post("/")
def run_target_analysis(request: TargetAnalysisRequest):
    if request.species not in {"hsa", "mmu", "rno"}:
        raise HTTPException(400, "species must be hsa, mmu, or rno")

    input_root = (
        Path(request.workspace)
        / "csv-files"
        / "output"
        / request.method
        / "deg-miRNA"
    )
    combo_file = input_root / "combo_names.csv"
    if not combo_file.is_file():
        raise HTTPException(400, f"combo_names.csv not found: {combo_file}")

    script = Path(__file__).parent.parent / "rcode" / "IDconversion_miRNA.R"
    if not script.is_file():
        raise HTTPException(500, "Target R script was not found")

    result = subprocess.run(
        ["Rscript", str(script), request.workspace, request.method, request.species],
        capture_output=True,
        text=True,
        shell=False,
    )
    if result.stdout:
        logger.info(result.stdout)
    if result.returncode:
        logger.error(result.stderr)
        raise HTTPException(500, f"R script failed:\n{result.stderr}")

    target_files = [
        path
        for target_dir in input_root.glob("*/target")
        for path in (
            target_dir / "miRNA_target_validated_only.csv",
            target_dir / "search_strategy_names.csv",
        )
        if path.is_file()
    ]
    if not any(path.name == "miRNA_target_validated_only.csv" for path in target_files):
        raise HTTPException(500, "R completed but no validated target CSV was created")

    zip_path = input_root / "miRNA_target_results.zip"
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as archive:
        for path in target_files:
            archive.write(path, path.relative_to(input_root))

    return FileResponse(
        zip_path,
        filename=f"miRNA_target_mirtarbase_{request.method}.zip",
        media_type="application/zip",
    )
