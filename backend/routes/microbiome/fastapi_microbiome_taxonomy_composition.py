from fastapi import APIRouter, HTTPException
from fastapi.responses import JSONResponse
from pydantic import BaseModel, Field
from pathlib import Path
from typing import List, Optional
import base64
import csv
import json
import logging
import subprocess

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

router = APIRouter(prefix="/microbiome-taxonomy-composition", tags=["Microbiome Taxonomy Composition"])


class TaxonomyCompositionRequest(BaseModel):
    workspace: str
    rank: str
    group_col: str
    top_n: int = Field(ge=1, le=50)
    run_da: bool = False
    adjust_covariates: bool = False
    covariates: List[str] = Field(default_factory=list)
    reference_group: Optional[str] = None
    min_prevalence: float = Field(default=0.1, ge=0, lt=1)
    min_abundance: float = Field(default=0.0, ge=0, le=1)
    fdr_threshold: float = Field(default=0.05, gt=0, le=1)


def encode_file(path: Path) -> str:
    return base64.b64encode(path.read_bytes()).decode("utf-8")


@router.post("/")
async def run_taxonomy_composition(request: TaxonomyCompositionRequest):
    logger.info("🚀 microbiome taxonomy composition R script 실행 시작")
    try:
        if request.rank not in {"Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"}:
            raise HTTPException(status_code=400, detail="지원하지 않는 taxonomy rank입니다.")

        workspace = Path(request.workspace)
        script_path = Path(__file__).resolve().parents[2] / "rcode" / "microbiome" / "run_taxonomy_composition.R"
        covariates = request.covariates if request.run_da and request.adjust_covariates else []
        if request.run_da and request.adjust_covariates and not covariates:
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
            reader = csv.reader(metadata_file)
            columns = next(reader, [])
            if columns and "SampleID" not in columns:
                columns[0] = "SampleID"
            missing = [column for column in [request.group_col, *covariates] if column not in columns]
            if missing:
                raise HTTPException(status_code=400, detail=f"metadata 열이 없습니다: {', '.join(missing)}")
            if request.run_da:
                group_index = columns.index(request.group_col)
                groups = {row[group_index] for row in reader
                          if len(row) > group_index and row[group_index].strip()}
                if len(groups) < 2:
                    raise HTTPException(status_code=400, detail="MaAsLin2 분석에는 두 개 이상의 그룹이 필요합니다.")
                if request.reference_group is not None and request.reference_group not in groups:
                    raise HTTPException(status_code=400, detail="기준 그룹이 metadata에 없습니다.")

        options = {
            "run_da": request.run_da,
            "covariates": covariates,
            "reference_group": request.reference_group,
            "min_prevalence": request.min_prevalence,
            "min_abundance": request.min_abundance,
            "fdr_threshold": request.fdr_threshold,
        }

        result = subprocess.run(
            ["Rscript", str(script_path), str(workspace), request.rank, request.group_col,
             str(request.top_n), json.dumps(options, ensure_ascii=False)],
            capture_output=True,
            text=True,
            check=False,
        )

        if result.returncode != 0:
            logger.error(result.stderr)
            raise HTTPException(status_code=500, detail=result.stderr or "microbiome taxonomy composition R script 실행 실패")

        file_keys = ["sample_csv", "group_csv", "sample_plot", "group_plot"]
        if request.run_da:
            file_keys.extend(["da_group_csv", "da_all_csv", "da_settings_csv", "da_plot", "da_log"])
        output_paths = [Path(line.strip()) for line in result.stdout.strip().splitlines()[-len(file_keys):]]
        if len(output_paths) != len(file_keys):
            raise HTTPException(status_code=500, detail="taxonomy composition 결과 파일 경로가 올바르지 않습니다.")
        missing_files = [str(path) for path in output_paths if not path.is_file()]
        if missing_files:
            raise HTTPException(status_code=500, detail=f"taxonomy composition 파일이 생성되지 않았습니다: {', '.join(missing_files)}")

        files = {key: path.name for key, path in zip(file_keys, output_paths)}

        return JSONResponse(
            status_code=200,
            content={
                "status": "success",
                "message": "microbiome taxonomy composition 결과가 생성되었습니다.",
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
        logger.error(f"❌ taxonomy composition 오류 발생: {str(e)}")
        raise HTTPException(status_code=500, detail=f"서버 내부 오류: {str(e)}")
