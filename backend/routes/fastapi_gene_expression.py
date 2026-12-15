from pathlib import Path
import re
import subprocess
import shutil
import tempfile
import zipfile

from fastapi import APIRouter, BackgroundTasks, HTTPException
from fastapi.responses import FileResponse
from pydantic import BaseModel

from routes.analysis_parameters import save_parameters


router = APIRouter(prefix="/gene-expression", tags=["Gene Expression"])


class GeneExpressionRequest(BaseModel):
    workspace: str
    method: str
    gene_id: str
    width: float = 6.5
    height: float = 5.5
    base_text_size: int = 12


@router.post("/point")
async def run_gene_expression_point(request: GeneExpressionRequest, background_tasks: BackgroundTasks):
    workspace = Path(request.workspace)
    safe_gene_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", request.gene_id)
    output_dir = (
        workspace
        / "csv-files"
        / "output"
        / request.method
        / "gene_expression"
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    output_file = output_dir / f"point_{safe_gene_id}.svg"
    r_script = (
        Path(__file__).resolve().parent.parent
        / "rcode"
        / "run_gene_expression_point.R"
    )
    command = [
        "Rscript",
        str(r_script),
        str(workspace),
        request.method,
        request.gene_id,
        str(request.width),
        str(request.height),
        str(request.base_text_size),
    ]

    try:
        result = subprocess.run(command, capture_output=True, text=True, timeout=300)
        if result.returncode != 0:
            raise HTTPException(
                status_code=500,
                detail=f"Gene expression point plot failed:\n{result.stderr}",
            )
        if not output_file.is_file():
            raise HTTPException(
                status_code=500,
                detail=f"SVG file not generated at {output_file}",
            )
        if workspace.name.casefold() == "mrna":
            save_parameters(output_dir, "gene_expression", request.model_dump(exclude={"workspace"}))
            archive_dir = Path(tempfile.mkdtemp(prefix="gene_expression_result_"))
            archive_path = archive_dir / "gene_expression_result.zip"
            with zipfile.ZipFile(archive_path, "w", zipfile.ZIP_DEFLATED) as archive:
                archive.write(output_file, output_file.name)
                archive.write(output_dir / "parameters.json", "parameters.json")
            background_tasks.add_task(shutil.rmtree, archive_dir)
            return FileResponse(archive_path, media_type="application/zip", filename=archive_path.name)
        return FileResponse(
            output_file,
            media_type="image/svg+xml",
            filename=output_file.name,
        )
    except subprocess.TimeoutExpired:
        raise HTTPException(status_code=500, detail="Rscript execution timeout.")
