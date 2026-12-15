import subprocess
import shutil
import tempfile
import zipfile
from fastapi import APIRouter, BackgroundTasks, HTTPException
from fastapi.responses import FileResponse
from pathlib import Path
from pydantic import BaseModel

from routes.analysis_parameters import save_parameters

router = APIRouter(prefix="/volcano", tags=["Volcano"])

class VolcanoRequest(BaseModel):
    workspace: str
    method: str
    fc_cutoff: float
    pval_cutoff: float
    color_ns: str
    color_down: str
    color_up: str
    point_size: float
    point_alpha: float
    label_top_n: int
    label_size: int
    base_text_size: int

@router.post("/")
async def run_volcano(req: VolcanoRequest, background_tasks: BackgroundTasks):
    # 출력 파일 경로 설정
    workspace_path = Path(req.workspace)
    method_dir = workspace_path / "csv-files" / "output" / req.method
    output_filename = f"volcano_{req.method}.svg"
    generated_path = method_dir / output_filename

    # Rscript 경로
    r_script_path = Path(__file__).resolve().parent.parent / "rcode" / "run_volcano.R"

    cmd = [
        "Rscript",
        str(r_script_path),
        str(workspace_path),
        req.method,
        str(req.fc_cutoff),
        str(req.pval_cutoff),
        str(req.color_ns),
        str(req.color_down),
        str(req.color_up),
        str(req.point_size),
        str(req.point_alpha),
        str(req.label_top_n),
        str(req.label_size),
        str(req.base_text_size),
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

        if not generated_path.exists():
            raise HTTPException(
                status_code=500,
                detail=f"SVG file not generated at {generated_path}"
            )

        output_dir = method_dir / "volcano"
        output_dir.mkdir(parents=True, exist_ok=True)
        output_path = output_dir / output_filename
        generated_path.replace(output_path)

        if workspace_path.name.casefold() == "mrna":
            save_parameters(
                output_dir,
                "volcano",
                req.model_dump(exclude={"workspace"}),
            )
            archive_dir = Path(tempfile.mkdtemp(prefix="volcano_result_"))
            archive_path = archive_dir / "volcano_result.zip"
            with zipfile.ZipFile(archive_path, "w", zipfile.ZIP_DEFLATED) as archive:
                archive.write(output_path, output_path.name)
                archive.write(output_dir / "parameters.json", "parameters.json")
            background_tasks.add_task(shutil.rmtree, archive_dir)
            return FileResponse(
                archive_path,
                media_type="application/zip",
                filename=archive_path.name,
            )

        return FileResponse(
            path=str(output_path),
            media_type="image/svg+xml",
            filename=output_filename
        )

    except subprocess.TimeoutExpired:
        raise HTTPException(status_code=500, detail="Rscript execution timeout.")
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))
