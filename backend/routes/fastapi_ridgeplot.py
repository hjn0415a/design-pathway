from fastapi import APIRouter, HTTPException, BackgroundTasks
from fastapi.responses import FileResponse
from pydantic import BaseModel
import subprocess
import zipfile
import shutil
import os
from pathlib import Path

from routes.analysis_parameters import save_parameters

router = APIRouter(prefix="/ridgeplot", tags=["Ridgeplot"])

class RidgeplotRequest(BaseModel):
    workspace: str
    method: str
    width: float
    height: float
    label_form: int
    color_low: str
    color_high: str
    fill_by: str

@router.post("/")
async def run_ridgeplot(req: RidgeplotRequest, background_tasks: BackgroundTasks):
    try:
        output_path = Path(req.workspace) / "csv-files" / "output" / req.method / "gsego" / "ridgeplot"
        if output_path.exists():
            shutil.rmtree(output_path)
        output_path.mkdir(parents=True, exist_ok=True)

        # R 스크립트 경로
        r_script_path = Path(__file__).resolve().parent.parent / "rcode" / "run_ridgeplot.R"
        if not r_script_path.exists():
            raise HTTPException(status_code=400, detail=f"R script not found: {r_script_path}")

        # Rscript 명령어 구성
        cmd = [
            "Rscript",
            str(r_script_path),
            str(req.workspace),
            str(req.method),
            str(req.width),
            str(req.height),
            str(req.label_form),
            str(req.color_low),
            str(req.color_high),
            str(req.fill_by)
        ]

        result = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        if result.returncode != 0:
            print("❌ Rscript stderr:")
            print(result.stderr)
            raise HTTPException(status_code=500, detail=f"Rscript execution failed:\n{result.stderr}")

        if not any(output_path.glob("*.svg")):
            raise HTTPException(status_code=500, detail="Ridgeplot did not produce an SVG file.")

        if Path(req.workspace).name.casefold() == "mrna":
            save_parameters(output_path, "ridgeplot", req.model_dump(exclude={"workspace"}))

        # 결과 압축
        zip_path = output_path / "ridgeplot_results.zip"
        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zipf:
            for file in output_path.rglob("*"):
                if file.is_file() and file != zip_path:
                    arcname = file.relative_to(output_path)
                    zipf.write(file, arcname)

        # 응답 후 zip 파일 삭제
        background_tasks.add_task(zip_path.unlink)

        return FileResponse(
            zip_path,
            media_type="application/zip",
            filename="ridgeplot_results.zip"
        )

    except subprocess.SubprocessError as e:
        raise HTTPException(status_code=500, detail=f"Subprocess error: {e}")
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))
