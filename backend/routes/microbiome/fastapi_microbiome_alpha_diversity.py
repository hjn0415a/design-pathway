from fastapi import APIRouter, HTTPException
from fastapi.responses import JSONResponse
from pydantic import BaseModel, Field
from pathlib import Path
from typing import List
import base64
import csv
import logging
import subprocess

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

router = APIRouter(prefix="/microbiome-alpha-diversity", tags=["Microbiome Alpha Diversity"])


class MicrobiomeAlphaDiversityRequest(BaseModel):
    workspace: str
    group_col: str
    adjust_covariates: bool = False
    covariates: List[str] = Field(default_factory=list)


def encode_file(path: Path) -> str:
    return base64.b64encode(path.read_bytes()).decode("utf-8")


@router.post("/")
async def run_microbiome_alpha_diversity(request: MicrobiomeAlphaDiversityRequest):
    logger.info("🚀 microbiome alpha diversity R script 실행 시작")
    try:
        workspace = Path(request.workspace)
        script_path = Path(__file__).resolve().parents[2] / "rcode" / "microbiome" / "run_alpha_diversity.R"
        covariates = request.covariates if request.adjust_covariates else []
        if request.adjust_covariates and not covariates:
            raise HTTPException(status_code=400, detail="공변수를 하나 이상 선택해주세요.")
        if request.group_col in covariates:
            raise HTTPException(status_code=400, detail="비교 그룹으로 선택한 열은 공변수로 사용할 수 없습니다.")
        if len(covariates) != len(set(covariates)):
            raise HTTPException(status_code=400, detail="공변수 열을 중복해서 선택할 수 없습니다.")
        if "SampleID" in [request.group_col, *covariates]:
            raise HTTPException(status_code=400, detail="SampleID는 비교 그룹이나 공변수로 사용할 수 없습니다.")

        metadata_files = sorted((workspace / "metadata").glob("*.csv"))
        if not metadata_files:
            raise HTTPException(status_code=400, detail="metadata 파일이 없습니다.")
        with metadata_files[0].open(encoding="utf-8-sig", newline="") as metadata_file:
            columns = next(csv.reader(metadata_file), [])
        if columns and "SampleID" not in columns:
            columns[0] = "SampleID"
        missing_columns = [col for col in [request.group_col, *covariates] if col not in columns]
        if missing_columns:
            raise HTTPException(status_code=400, detail=f"metadata 열이 없습니다: {', '.join(missing_columns)}")

        result = subprocess.run(
            ["Rscript", str(script_path), str(workspace), request.group_col, *covariates],
            capture_output=True,
            text=True,
            check=False,
        )

        if result.returncode != 0:
            logger.error(result.stderr)
            raise HTTPException(status_code=500, detail=result.stderr or "microbiome alpha diversity R script 실행 실패")

        output_paths = [
            Path(line.strip())
            for line in result.stdout.strip().splitlines()[-4:]
        ]
        if len(output_paths) != 4:
            raise HTTPException(status_code=500, detail="alpha diversity 결과 파일 경로가 올바르지 않습니다.")
        missing_files = [str(path) for path in output_paths if not path.exists()]
        if missing_files:
            raise HTTPException(status_code=500, detail=f"alpha diversity 파일이 생성되지 않았습니다: {', '.join(missing_files)}")

        files = {
            "alpha_diversity_csv": output_paths[0].name,
            "alpha_diversity_plot": output_paths[1].name,
            "alpha_diversity_global_stats": output_paths[2].name,
            "alpha_diversity_pairwise_stats": output_paths[3].name,
        }

        return JSONResponse(
            status_code=200,
            content={
                "status": "success",
                "message": "microbiome alpha diversity 결과가 생성되었습니다.",
                "output_dir": str(output_paths[0].parent),
                "files": files,
                "file_contents": {
                    "alpha_diversity_csv": encode_file(output_paths[0]),
                    "alpha_diversity_plot": encode_file(output_paths[1]),
                    "alpha_diversity_global_stats": encode_file(output_paths[2]),
                    "alpha_diversity_pairwise_stats": encode_file(output_paths[3]),
                },
            },
        )

    except HTTPException as he:
        raise he
    except Exception as e:
        logger.error(f"❌ microbiome alpha diversity 오류 발생: {str(e)}")
        raise HTTPException(status_code=500, detail=f"서버 내부 오류: {str(e)}")
