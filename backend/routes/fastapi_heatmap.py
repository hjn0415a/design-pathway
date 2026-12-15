from fastapi import APIRouter, BackgroundTasks, HTTPException
from fastapi.responses import FileResponse
from pydantic import BaseModel
from pathlib import Path
import subprocess
import shutil
import tempfile
import zipfile

from routes.analysis_parameters import save_parameters

router = APIRouter(prefix="/heatmap", tags=["heatmap"])

class HeatmapRequest(BaseModel):
    workspace: str
    method: str
    width: float
    height: float
    top_n_genes: int
    color_low: str
    color_high: str
    fontsize_row: int
    fontsize_col: int
    clustering_method: str


class SampleCorrelationRequest(BaseModel):
    workspace: str
    method: str
    width: float
    height: float
    correlation_method: str
    color_low: str
    color_high: str
    fontsize: int

@router.post("/")
async def run_heatmap(req: HeatmapRequest, background_tasks: BackgroundTasks):
    # 출력 파일 경로 설정
    workspace_path = Path(req.workspace)
    output_dir = workspace_path / "csv-files" / "output" / req.method / "heatmap"
    output_dir.mkdir(parents=True, exist_ok=True)
    output_filename = f"heatmap_{req.method}_top{req.top_n_genes}.svg"
    output_path = output_dir / output_filename

    # Rscript 경로
    r_script_path = Path(__file__).resolve().parent.parent / "rcode" / "run_heatmap.R"

    cmd = [
        "Rscript",
        str(r_script_path),
        str(workspace_path),
        req.method,
        str(req.width),
        str(req.height),
        str(int(req.top_n_genes)),
        req.color_low,
        req.color_high,
        str(req.fontsize_row),
        str(req.fontsize_col),
        req.clustering_method
    ]

    try:
        result = subprocess.run(cmd, text=True, capture_output=True, timeout=300)

        if result.returncode != 0:
            print("❌ Rscript stderr:", result.stderr)
            raise HTTPException(
                status_code=500,
                detail=f"Rscript execution failed:\n{result.stderr}"
            )

        if result.stdout:
            print("✅ Rscript output:", result.stdout)

        if not output_path.exists():
            raise HTTPException(
                status_code=500,
                detail=f"SVG file not generated at {output_path}"
            )

        if workspace_path.name.casefold() == "mrna":
            save_parameters(output_dir, "heatmap", req.model_dump(exclude={"workspace"}))
            archive_dir = Path(tempfile.mkdtemp(prefix="heatmap_result_"))
            archive_path = archive_dir / "heatmap_result.zip"
            with zipfile.ZipFile(archive_path, "w", zipfile.ZIP_DEFLATED) as archive:
                archive.write(output_path, output_path.name)
                archive.write(output_dir / "parameters.json", "parameters.json")
            background_tasks.add_task(shutil.rmtree, archive_dir)
            return FileResponse(archive_path, media_type="application/zip", filename=archive_path.name)

        return FileResponse(
            path=str(output_path),
            media_type="image/svg+xml",
            filename=output_filename
        )

    except subprocess.TimeoutExpired:
        raise HTTPException(status_code=500, detail="Rscript execution timeout.")
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))


@router.post("/sample-correlation")
async def run_sample_correlation(req: SampleCorrelationRequest, background_tasks: BackgroundTasks):
    workspace_path = Path(req.workspace)
    output_dir = (
        workspace_path
        / "csv-files"
        / "output"
        / req.method
        / "sample_correlation"
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    output_filename = (
        f"sample_correlation_{req.method}_{req.correlation_method}.svg"
    )
    output_path = output_dir / output_filename
    r_script_path = (
        Path(__file__).resolve().parent.parent
        / "rcode"
        / "run_sample_correlation_heatmap.R"
    )

    command = [
        "Rscript",
        str(r_script_path),
        str(workspace_path),
        req.method,
        str(req.width),
        str(req.height),
        req.correlation_method,
        req.color_low,
        req.color_high,
        str(req.fontsize),
    ]

    try:
        result = subprocess.run(command, text=True, capture_output=True, timeout=300)
        if result.returncode != 0:
            raise HTTPException(
                status_code=500,
                detail=f"Sample correlation heatmap failed:\n{result.stderr}",
            )
        if not output_path.is_file():
            raise HTTPException(
                status_code=500,
                detail=f"SVG file not generated at {output_path}",
            )
        if workspace_path.name.casefold() == "mrna":
            save_parameters(output_dir, "sample_correlation", req.model_dump(exclude={"workspace"}))
            archive_dir = Path(tempfile.mkdtemp(prefix="sample_correlation_result_"))
            archive_path = archive_dir / "sample_correlation_result.zip"
            with zipfile.ZipFile(archive_path, "w", zipfile.ZIP_DEFLATED) as archive:
                archive.write(output_path, output_path.name)
                archive.write(output_dir / "parameters.json", "parameters.json")
            background_tasks.add_task(shutil.rmtree, archive_dir)
            return FileResponse(archive_path, media_type="application/zip", filename=archive_path.name)
        return FileResponse(
            path=str(output_path),
            media_type="image/svg+xml",
            filename=output_filename,
        )
    except subprocess.TimeoutExpired:
        raise HTTPException(status_code=500, detail="Rscript execution timeout.")
