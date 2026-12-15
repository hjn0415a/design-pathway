from fastapi import APIRouter, Form, HTTPException, BackgroundTasks
from fastapi.responses import FileResponse
from pydantic import BaseModel
from pathlib import Path
import subprocess
import zipfile
import shutil
import os
import re

from routes.analysis_parameters import save_parameters

router = APIRouter(prefix="/gseaplot", tags=["GSEA Plot"])

class GseaTotalRequest(BaseModel):
    workspace: str
    method: str
    topN: int
    width: float
    height: float
    base_size: int
    ES_geom: str

class GseaTermRequest(BaseModel):
    workspace: str
    method: str
    ont: str
    pathway_id: str
    width: float
    height: float
    plot_color: str
    base_size: int
    ES_geom: str

# ----------------- Total gseaplot2 -----------------
@router.post("/total")
async def run_gseaplot_total(
    req: GseaTotalRequest,
    background_tasks: BackgroundTasks,
):
    input_path = Path(req.workspace) / "csv-files" / "output" / req.method / "gsego"
    # 결과 디렉토리 (DEG 방식으로)
    result_dir = input_path/ "gseaplot_total"
    if result_dir.exists():
        shutil.rmtree(result_dir)
    result_dir.mkdir(parents=True, exist_ok=True)

    # R 스크립트 경로
    r_script_path = Path(__file__).resolve().parent.parent / "rcode" / "run_gseaplot_total.R"
    if not r_script_path.exists():
        raise HTTPException(status_code=400, detail=f"R script not found: {r_script_path}")

    # 명령어 구성
    cmd = [
        "Rscript",
        str(r_script_path),
        str(req.workspace),
        str(req.method),
        str(req.topN),
        str(req.width),
        str(req.height),
        str(req.base_size),
        str(req.ES_geom)
    ]

    try:
        result = subprocess.run(cmd, text=True, capture_output=True)
        if result.returncode != 0:
            print("❌ Rscript stderr:")
            print(result.stderr)
            raise HTTPException(status_code=500, detail=f"Rscript execution failed:\n{result.stderr}")

        if not any(result_dir.glob("*.png")):
            raise HTTPException(status_code=500, detail="GSEA total plot did not produce any image files.")

        if Path(req.workspace).name.casefold() == "mrna":
            save_parameters(result_dir, "gseaplot_total", req.model_dump(exclude={"workspace"}))

        # 결과 압축
        zip_path = result_dir.parent / "gseaplot_total.zip"
        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zipf:
            for file in result_dir.rglob("*"):
                if file.is_file() and file != zip_path:
                    arcname = file.relative_to(result_dir)
                    zipf.write(file, arcname)

        # ✅ 응답 후 zip 파일 삭제
        background_tasks.add_task(zip_path.unlink)

        return FileResponse(
            zip_path,
            media_type="application/zip",
            filename="gseaplot_total.zip"
        )

    except subprocess.SubprocessError as e:
        raise HTTPException(status_code=500, detail=f"Subprocess error: {e}")
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))


# ----------------- GSEA Term Plot -----------------
@router.post("/term")
async def run_gseaplot_term(
    req: GseaTermRequest,
    background_tasks: BackgroundTasks,
):
    input_path_term = Path(req.workspace) / "csv-files" / "output" / req.method / "gsego"
    # 결과 디렉토리 (DEG 방식으로)
    result_dir = input_path_term / "gseaplot_term"
    if not result_dir.exists():
        result_dir.mkdir(parents=True, exist_ok=True)

    # R 스크립트 경로
    r_script_path = Path(__file__).resolve().parent.parent / "rcode" / "run_gseaplot_term.R"
    if not r_script_path.exists():
        raise HTTPException(status_code=400, detail=f"R script not found: {r_script_path}")
    # 명령어 구성
    cmd = [
        "Rscript",
        str(r_script_path),
        str(req.workspace),
        str(req.method),
        str(req.width),
        str(req.height),
        str(req.ont),
        str(req.pathway_id),
        str(req.plot_color),
        str(req.base_size),
        str(req.ES_geom)
    ]

    try:
        result = subprocess.run(cmd, text=True, capture_output=True)
        if result.returncode != 0:
            print("❌ Rscript stderr:")
            print(result.stderr)
            raise HTTPException(status_code=500, detail=f"Rscript execution failed:\n{result.stderr}")

        clean_pathway_id = re.sub(r"[:/\\\\]+", "_", req.pathway_id)
        expected_plot = result_dir / f"gseaplot_{req.ont}_{clean_pathway_id}.svg"
        if not expected_plot.is_file():
            raise HTTPException(status_code=500, detail="GSEA term plot was not generated.")

        if Path(req.workspace).name.casefold() == "mrna":
            save_parameters(result_dir, "gseaplot_term", req.model_dump(exclude={"workspace"}))

        # 결과 압축
        zip_path = result_dir / f"gseaplot_term_{req.ont}.zip"
        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zipf:
            for file in result_dir.rglob("*"):
                if file.is_file() and file != zip_path:
                    arcname = file.relative_to(result_dir)
                    zipf.write(file, arcname)

        # ✅ 응답 후 zip 파일 삭제
        background_tasks.add_task(zip_path.unlink)

        return FileResponse(
            zip_path,
            media_type="application/zip",
            filename=f"gseaplot_term_{req.ont}.zip"
        )

    except subprocess.SubprocessError as e:
        raise HTTPException(status_code=500, detail=f"Subprocess error: {e}")
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))
