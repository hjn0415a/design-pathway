from fastapi import APIRouter, Form, HTTPException, BackgroundTasks, UploadFile, File
from fastapi.responses import JSONResponse,FileResponse
from pathlib import Path
import io
import pandas as pd
import zipfile
from typing import Optional
import logging
import numpy as np
import shutil

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

router = APIRouter(prefix="/file-upload", tags=["File Upload"])


@router.post("/")
async def upload_csv(
    background_tasks: BackgroundTasks,
    file: UploadFile = File(...),
    target_dir: str = Form(...)
):
    logger.info("🚀 파일 업로드 프로세스 시작")
    try:
        # 1. 저장 경로 설정
        target_path = Path(target_dir)
        
        target_path.mkdir(parents=True, exist_ok=True)
        
        # 2. 확장자 검사
        ext = Path(file.filename).suffix.lower()
        if ext != ".csv":
            raise HTTPException(status_code=400, detail="CSV 파일만 허용됩니다.")

        # 3. 파일 내용 읽기 및 저장
        contents = await file.read()
        file_path = target_path / file.filename
        
        with open(file_path, "wb") as f:
            f.write(contents)
        
        logger.info(f"✅ 파일 저장 완료: {file_path}")

        # 4. 프론트엔드(Streamlit)로 성공 신호만 반환
        return JSONResponse(
            status_code=200,
            content={
                "status": "success",
                "message": f"'{file.filename}'이 서버에 성공적으로 업로드 및 저장되었습니다.",
                "filename": file.filename
            }
        )

    except HTTPException as he:
        raise he
    except Exception as e:
        logger.error(f"❌ 오류 발생: {str(e)}")
        raise HTTPException(status_code=500, detail=f"서버 내부 오류: {str(e)}")
