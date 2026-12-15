from fastapi import APIRouter, BackgroundTasks, Form, HTTPException
from fastapi.responses import FileResponse
from pydantic import BaseModel
from pathlib import Path
import subprocess
import shutil
import tempfile
import zipfile

from routes.analysis_parameters import save_parameters

router = APIRouter(prefix="/pca", tags=["PCA"])

class PCARequest(BaseModel):
    workspace: str
    method: str
    width: float
    height: float
    top_n_genes: int
    point_shape: int
    point_size: int
    label_size: int
    show_sample_label: bool
    # show_ellipse: bool

@router.post("/")
async def run_pca(req: PCARequest, background_tasks: BackgroundTasks):
    # 출력 파일 경로 설정
    workspace_path = Path(req.workspace)
    output_dir = workspace_path / "csv-files" / "output" / req.method / "pca"
    output_dir.mkdir(parents=True, exist_ok=True)
    output_filename = f"pca_{req.method}_top{req.top_n_genes}.svg"
    output_path = output_dir / output_filename

    # Rscript 경로
    r_script_path = Path(__file__).resolve().parent.parent / "rcode" / "run_pca.R"

    cmd = [
        "Rscript",
        str(r_script_path),
        str(workspace_path),
        req.method,
        str(req.width),
        str(req.height),
        str(req.top_n_genes),
        str(req.point_shape),
        str(req.point_size),
        str(req.label_size),
        str(req.show_sample_label),
        # str(req.show_ellipse)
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
            save_parameters(output_dir, "pca", req.model_dump(exclude={"workspace"}))
            archive_dir = Path(tempfile.mkdtemp(prefix="pca_result_"))
            archive_path = archive_dir / "pca_result.zip"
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
