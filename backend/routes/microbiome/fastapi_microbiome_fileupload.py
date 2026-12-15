from fastapi import APIRouter, Form, HTTPException, UploadFile, File
from fastapi.responses import JSONResponse
from pathlib import Path
import logging

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

router = APIRouter(prefix="/microbiome-file-upload", tags=["Microbiome File Upload"])


async def save_csv_file(file: UploadFile, target_path: Path) -> str:
    ext = Path(file.filename).suffix.lower()
    if ext != ".csv":
        raise HTTPException(status_code=400, detail="CSV 파일만 허용됩니다.")

    target_path.mkdir(parents=True, exist_ok=True)
    file_path = target_path / Path(file.filename).name

    contents = await file.read()
    with open(file_path, "wb") as f:
        f.write(contents)

    logger.info(f"✅ microbiome 파일 저장 완료: {file_path}")
    return file_path.name


@router.post("/")
async def upload_microbiome_csv(
    taxonomy: UploadFile = File(...),
    asv_count: UploadFile = File(...),
    metadata: UploadFile = File(...),
    workspace: str = Form(...),
):
    logger.info("🚀 microbiome 파일 업로드 프로세스 시작")
    try:
        workspace_path = Path(workspace)

        saved_files = {
            "taxonomy": await save_csv_file(taxonomy, workspace_path / "taxonomy"),
            "asv_count": await save_csv_file(asv_count, workspace_path / "asv"),
            "metadata": await save_csv_file(metadata, workspace_path / "metadata"),
        }

        return JSONResponse(
            status_code=200,
            content={
                "status": "success",
                "message": "microbiome 파일이 서버에 성공적으로 업로드 및 저장되었습니다.",
                "files": saved_files,
            },
        )

    except HTTPException as he:
        raise he
    except Exception as e:
        logger.error(f"❌ microbiome 업로드 오류 발생: {str(e)}")
        raise HTTPException(status_code=500, detail=f"서버 내부 오류: {str(e)}")
