from fastapi import APIRouter, Form, HTTPException, BackgroundTasks, UploadFile, File
from fastapi.responses import JSONResponse,FileResponse
from pathlib import Path
import io
import pandas as pd
import zipfile
from typing import Optional
import logging
import numpy as np

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

router = APIRouter(prefix="/file-upload", tags=["File Upload"])


def _derive_method_name(filename: str) -> str:
    """파일 이름을 method 이름으로 변환 (공백/확장자 제거)."""
    stem = Path(filename).stem
    return stem.replace(" ", "_")


def _ensure_required_columns(df: pd.DataFrame) -> pd.DataFrame:
    """
    필수 컬럼 검증:
    - log2FoldChange
    - padj
    """
    if df.empty:
        raise HTTPException(status_code=400, detail="파일에 데이터가 없습니다.")

    required = {"log2FoldChange", "padj"}
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise HTTPException(status_code=400, detail=f"필수 컬럼이 없습니다: {', '.join(missing)}")

    return df


@router.post("/")
async def upload_csv(
    background_tasks: BackgroundTasks,
    file: UploadFile = File(...),
    target_dir: str = Form(...),
    perform_analysis: str = Form(...)
):
    """
    perform_analysis == "Yes":
      - log2FoldChange, padj가 포함된 CSV를 받아
      - output/<method>/merged_results_<method>.csv 와 output/analysis_info.csv 생성 (R 실행 없이)
    perform_analysis == "No":
      - 파일만 csv-files에 저장
    """
    logger.info("Starting upload_csv")
    try:
        target_path = Path(target_dir)
        target_path.mkdir(parents=True, exist_ok=True)
        logger.info("try")
        ext = Path(file.filename).suffix.lower()
        if ext != ".csv":
            raise HTTPException(status_code=400, detail="CSV 파일만 허용됩니다.")

        method_name = _derive_method_name(file.filename)

        # 파일 내용 읽기 (한 번만)
        contents = await file.read()

        # 원본 파일 저장
        file_path = target_path / file.filename
        with open(file_path, "wb") as f:
            f.write(contents)
        logger.info("abc")
        # perform_analysis == "no" 인 경우: 저장만
        if perform_analysis.lower() == "no":
            return JSONResponse(
                status_code=200,
                content={"message": f"File '{file.filename}' saved successfully in '{target_dir}'."}
            )

        # perform_analysis == "yes" 인 경우: output 구조 생성
        output_dir = target_path / "output"
        method_dir = target_path / "output" / method_name
        method_dir.mkdir(parents=True, exist_ok=True)
        logger.info("abc1")
        # 파일을 output/method_name 폴더에 저장

        # 저장된 파일을 df로 읽기
        df = pd.read_csv(file_path)
        df = _ensure_required_columns(df)

        # stat 열 계산: sign(log2FoldChange) * -log10(padj)
        df['stat'] = np.sign(df['log2FoldChange']) * -np.log10(df['padj'])
        logger.info("abc2")
        merged_path = method_dir / f"merged_results_{method_name}.csv"
        df.to_csv(merged_path, index=False)
        logger.info("abc3")
        # analysis_info.csv 작성 (단일 method)
        analysis_info_path = target_path / "output" / "analysis_info.csv"
        analysis_info_path.parent.mkdir(parents=True, exist_ok=True)
        analysis_info_df = pd.DataFrame({"analysis_type": [method_name]})
        analysis_info_df.to_csv(analysis_info_path, index=False)
        logger.info("abc4")
        # ZIP 구성: 결과만 포함
        # zip_path = output_dir / f"{method_name}.zip"
        # with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zipf:
        #     for file_in_dir in output_dir.rglob("*"):
        #         if file_in_dir.is_file():
        #             arcname = file_in_dir.relative_to(output_dir)
        #             zipf.write(file_in_dir, arcname)
        #     # analysis_info도 포함 (상위 경로 보존 없이)
        #     if analysis_info_path.exists():
        #         zipf.write(analysis_info_path, analysis_info_path.name)
        # logger.info("abc5")
        # return JSONResponse(
        #     status_code=200,
        #     content={
        #         "message": f"File '{file.filename}' processed with method '{method_name}'.",
        #         "merged_results": str(merged_path),
        #         "analysis_info": str(analysis_info_path),
        #         "zip": str(zip_path),
        #     },
        # )
    
        
        zip_path = output_dir / f"{method_name}.zip"
        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zipf:
            for file in output_dir.rglob("*"):
                if file.is_file() and file != zip_path:
                    arcname = file.relative_to(output_dir)
                    zipf.write(file, arcname)

        # ✅ 응답 후 zip 파일 자동 삭제
        background_tasks.add_task(zip_path.unlink)

        return FileResponse(
            zip_path,
            media_type="application/zip",
            filename=f"{method_name}.zip"
        )

    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))