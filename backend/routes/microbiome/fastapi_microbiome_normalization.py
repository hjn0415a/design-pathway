from fastapi import APIRouter, HTTPException
from fastapi.responses import JSONResponse
from pydantic import BaseModel
from pathlib import Path
import base64
import logging
import subprocess

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

router = APIRouter(prefix="/microbiome-normalization", tags=["Microbiome Normalization"])


class MicrobiomeNormalizationRequest(BaseModel):
    workspace: str
    clr_method: str


def encode_file(path: Path) -> str:
    return base64.b64encode(path.read_bytes()).decode("utf-8")


@router.post("/")
async def run_microbiome_normalization(request: MicrobiomeNormalizationRequest):
    logger.info("🚀 microbiome normalization R script 실행 시작")
    try:
        if request.clr_method not in {"relative", "asv_count"}:
            raise HTTPException(status_code=400, detail="clr_method는 'relative' 또는 'asv_count'만 허용됩니다.")

        workspace = Path(request.workspace)
        script_path = Path(__file__).resolve().parents[2] / "rcode" / "microbiome" / "run_normalization.R"

        result = subprocess.run(
            ["Rscript", str(script_path), str(workspace), request.clr_method],
            capture_output=True,
            text=True,
            check=False,
        )

        if result.returncode != 0:
            logger.error(result.stderr)
            raise HTTPException(status_code=500, detail=result.stderr or "microbiome normalization R script 실행 실패")

        output_paths = [
            Path(line.strip())
            for line in result.stdout.strip().splitlines()[-2:]
        ]
        missing_files = [str(path) for path in output_paths if not path.exists()]
        if missing_files:
            raise HTTPException(status_code=500, detail=f"normalization 파일이 생성되지 않았습니다: {', '.join(missing_files)}")

        files = {path.stem.split("_", 1)[0]: path.name for path in output_paths}

        return JSONResponse(
            status_code=200,
            content={
                "status": "success",
                "message": "microbiome normalization 결과가 생성되었습니다.",
                "output_dir": str(output_paths[0].parent),
                "files": files,
                "file_contents": {
                    key: encode_file(output_paths[idx])
                    for idx, key in enumerate(files.keys())
                },
            },
        )

    except HTTPException as he:
        raise he
    except Exception as e:
        logger.error(f"❌ microbiome normalization 오류 발생: {str(e)}")
        raise HTTPException(status_code=500, detail=f"서버 내부 오류: {str(e)}")
