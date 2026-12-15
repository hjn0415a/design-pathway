import os
import subprocess
from fastapi import APIRouter, HTTPException, BackgroundTasks
from pydantic import BaseModel
from fastapi.responses import FileResponse
from pathlib import Path
import zipfile

router = APIRouter(
    prefix="/pathway_gene",
    tags=["PathwayGene"]
)

class PathwayGeneRequest(BaseModel):
    csv_path: str
    edox_dir: str
    output_dir: str
    top_pathways: int = 5
    top_genes_per_pathway: int = 20
    width: float = 12.0
    height: float = 6.0
    max_setsize: int = 50

@router.post("/")
def run_pathway_heatplot(request: PathwayGeneRequest, background_tasks: BackgroundTasks):
    csv_path = Path(request.csv_path).resolve()
    edox_dir = Path(request.edox_dir).resolve()
    output_dir = Path(request.output_dir).resolve()
    top_pathways = request.top_pathways
    top_genes = request.top_genes_per_pathway
    width = request.width
    height = request.height
    max_setsize = request.max_setsize

    if not csv_path.exists():
        raise HTTPException(status_code=400, detail=f"CSV file not found: {csv_path}")
    edox_dir.mkdir(parents=True, exist_ok=True)
    output_dir.mkdir(parents=True, exist_ok=True)

    r_script_path = Path(__file__).resolve().parent.parent / "rcode" / "run_pathway_gene.R"
    if not r_script_path.exists():
        raise HTTPException(status_code=500, detail=f"R script not found: {r_script_path}")

    cmd = [
        "Rscript",
        str(r_script_path),
        str(csv_path),
        str(edox_dir),
        str(output_dir),
        str(top_pathways),
        str(top_genes),
        str(width),
        str(height),
        str(max_setsize)
    ]

    try:
        # R 실행 로그 캡처
        result = subprocess.run(cmd, capture_output=True, text=True)
        if result.returncode != 0:
            raise HTTPException(status_code=500, detail=f"Rscript failed:\n{result.stderr}")

        # SVG를 ZIP으로
        zip_path = output_dir / "heatplot_results.zip"
        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zipf:
            for file in output_dir.rglob("*.svg"):
                zipf.write(file, arcname=file.relative_to(output_dir))

        background_tasks.add_task(zip_path.unlink)

        return FileResponse(
            path=zip_path,
            media_type="application/zip",
            filename="heatplot_results.zip"
        )

    except subprocess.SubprocessError as e:
        raise HTTPException(status_code=500, detail=f"Subprocess error: {e}")