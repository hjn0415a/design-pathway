from fastapi import APIRouter, HTTPException
from fastapi.responses import JSONResponse
from pydantic import BaseModel
from pathlib import Path
import base64
import logging
import subprocess

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

router = APIRouter(prefix="/microbiome-filtering", tags=["Microbiome Filtering"])


class MicrobiomeFilteringRequest(BaseModel):
    workspace: str
    min_total_count: float
    min_prevalence: float
    asv_filename: str | None = None


def encode_file(path: Path) -> str:
    return base64.b64encode(path.read_bytes()).decode("utf-8")


@router.post("/")
async def run_microbiome_filtering(request: MicrobiomeFilteringRequest):
    logger.info("🚀 microbiome filtering R script 실행 시작")
    try:
        workspace = Path(request.workspace)
        script_path = Path(__file__).resolve().parents[2] / "rcode" / "microbiome" / "run_filtering.R"

        command = [
            "Rscript",
            str(script_path),
            str(workspace),
            str(request.min_total_count),
            str(request.min_prevalence),
        ]
        if request.asv_filename:
            command.append(request.asv_filename)

        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
            check=False,
        )

        if result.returncode != 0:
            logger.error(result.stderr)
            raise HTTPException(status_code=500, detail=result.stderr or "microbiome filtering R script 실행 실패")

        output_path = Path(result.stdout.strip().splitlines()[-1].strip())
        if not output_path.exists():
            raise HTTPException(status_code=500, detail=f"filtered 파일이 생성되지 않았습니다: {output_path}")

        return JSONResponse(
            status_code=200,
            content={
                "status": "success",
                "message": "microbiome filtering 결과가 생성되었습니다.",
                "filename": output_path.name,
                "output_path": str(output_path),
                "file_content": encode_file(output_path),
            },
        )

    except HTTPException as he:
        raise he
    except Exception as e:
        logger.error(f"❌ microbiome filtering 오류 발생: {str(e)}")
        raise HTTPException(status_code=500, detail=f"서버 내부 오류: {str(e)}")
