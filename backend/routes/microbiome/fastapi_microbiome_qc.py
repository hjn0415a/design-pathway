from fastapi import APIRouter, HTTPException
from fastapi.responses import JSONResponse
from pydantic import BaseModel
from pathlib import Path
import base64
import logging
import subprocess

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

router = APIRouter(prefix="/microbiome-qc", tags=["Microbiome QC"])


class MicrobiomeQCRequest(BaseModel):
    workspace: str
    group_col: str


def encode_file(path: Path) -> str:
    return base64.b64encode(path.read_bytes()).decode("utf-8")


@router.post("/")
async def run_microbiome_qc(request: MicrobiomeQCRequest):
    logger.info("🚀 microbiome QC R script 실행 시작")
    try:
        workspace = Path(request.workspace)
        script_path = Path(__file__).resolve().parents[2] / "rcode" / "microbiome" / "run_qc.R"
        output_dir = workspace / "asv" / "QC"

        if not script_path.exists():
            raise HTTPException(status_code=500, detail=f"R script를 찾을 수 없습니다: {script_path}")

        result = subprocess.run(
            ["Rscript", str(script_path), str(workspace), request.group_col],
            capture_output=True,
            text=True,
            check=False,
        )

        if result.returncode != 0:
            logger.error(result.stderr)
            raise HTTPException(status_code=500, detail=result.stderr or "microbiome QC R script 실행 실패")

        files = {
            "sample_read_count": "sample_read_count.png",
            "group_read_count_boxplot": "group_read_count_boxplot.png",
        }

        missing_files = [filename for filename in files.values() if not (output_dir / filename).exists()]
        if missing_files:
            raise HTTPException(status_code=500, detail=f"QC 결과 파일이 생성되지 않았습니다: {', '.join(missing_files)}")

        return JSONResponse(
            status_code=200,
            content={
                "status": "success",
                "message": "microbiome QC 결과가 생성되었습니다.",
                "output_dir": str(output_dir),
                "files": files,
                "file_contents": {
                    name: encode_file(output_dir / filename)
                    for name, filename in files.items()
                },
                "stdout": result.stdout,
            },
        )

    except HTTPException as he:
        raise he
    except Exception as e:
        logger.error(f"❌ microbiome QC 오류 발생: {str(e)}")
        raise HTTPException(status_code=500, detail=f"서버 내부 오류: {str(e)}")
