from fastapi import APIRouter, HTTPException, BackgroundTasks
from fastapi.responses import FileResponse
from pydantic import BaseModel
import subprocess
import os
import shutil
import zipfile
from pathlib import Path

from routes.analysis_parameters import save_parameters

router = APIRouter(prefix="/gsego", tags=["Gsego"])
PPATENS_ORGDB = "Ppatens"

class GSEAParams(BaseModel):
    workspace: str
    method: str
    orgdb: str
    min_gs_size: int
    max_gs_size: int
    pvalue_cutoff: float


@router.post("/")
def run_gsego(req: GSEAParams, background_tasks: BackgroundTasks):
    """Run GSEA analysis using an external R script and return ZIP file."""

    # ✅ 출력 디렉토리 준비
    method_dir = Path(req.workspace) / "csv-files" / "output" / req.method
    out_dir = method_dir / "gsego"

    if out_dir.exists():
        shutil.rmtree(out_dir)

    # ✅ R 스크립트 경로
    script_name = "run_Ppatens_GSEA.R" if req.orgdb in {PPATENS_ORGDB, "Ccamphora", "Sthermophilus_ASCC1275", "Paralichthys_olivaceus"} else "run_gsego.R"
    r_script_path = Path(__file__).resolve().parent.parent / "rcode" / script_name
    if not r_script_path.exists():
        raise HTTPException(status_code=500, detail=f"R script not found at {r_script_path}")

    # ✅ Rscript 실행 명령어
    cmd = [
        "Rscript",
        str(r_script_path),
        str(req.workspace),
        str(req.method),
        str(req.orgdb),
        str(req.min_gs_size),
        str(req.max_gs_size),
        str(req.pvalue_cutoff),
    ]

    print("Running command:", " ".join(cmd))

    try:
        result = subprocess.run(cmd, text=True, capture_output=True)

        if result.returncode != 0:
            print("❌ Rscript stderr:")
            print(result.stderr)
            raise HTTPException(
                status_code=500,
                detail=f"GSEA execution failed:\n{result.stderr}"
            )

        if not any(out_dir.glob("*_gse_*.rds")):
            raise HTTPException(status_code=500, detail="GSEA did not produce any result files.")

        if Path(req.workspace).name.casefold() == "mrna":
            save_parameters(out_dir, "gsego", req.model_dump(exclude={"workspace"}))

        # ✅ 결과 ZIP으로 패키징
        zip_path = method_dir / "gsego_results.zip"
        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zipf:
            for file in out_dir.rglob("*"):
                if file.is_file() and file != zip_path:
                    arcname = file.relative_to(out_dir)
                    zipf.write(file, arcname)

        # ✅ ZIP 파일 응답 후 자동 삭제
        background_tasks.add_task(zip_path.unlink)

        return FileResponse(
            zip_path,
            media_type="application/zip",
            filename="gsego_results.zip",
        )

    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))
