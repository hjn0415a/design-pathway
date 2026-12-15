from fastapi import APIRouter, Form, HTTPException, BackgroundTasks
from fastapi.responses import FileResponse
from pathlib import Path
import subprocess
import pandas as pd
import logging
import shutil
import tempfile
import zipfile

from routes.analysis_parameters import save_parameters

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

router = APIRouter(prefix="/idconversion", tags=["ID Conversion"])


@router.post("/")
async def run_id_conversion(
    background_tasks: BackgroundTasks,
    csv_path: str = Form(...),
    from_type: str = Form(...),
    Species: str = Form(...),
    to_types: str = Form(...)
):
    """
    ID 변환 분석 실행
    - csv_path: CSV 파일 경로
    - from_type: 입력 ID 타입 (ENSEMBL, ENTREZID 등)
    - Species: 종 관련 패키지 (org.Hs.eg.db, org.Mm.eg.db 등)
    - to_types: 변환 대상 ID 타입 (쉼표로 구분)
    """
    try:
        file_path = Path(csv_path)
        
        # 입력 파일 확인
        if not file_path.exists():
            raise HTTPException(status_code=400, detail=f"File not found: {csv_path}")
        
        # CSV 읽기
        df = pd.read_csv(csv_path)
        
        r_script_path = Path(__file__).parent.parent / "rcode" / "IDconversion.R"

        cmd = [
            "Rscript",
            str(r_script_path),
            str(csv_path),
            str(Species),
            str(from_type),
            str(to_types)
        ]
        
        # R 스크립트 실행
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            shell=False
        )
        
        if result.returncode != 0:
            logger.error(f"Rscript stderr:\n{result.stderr}")
            raise HTTPException(
                status_code=500,
                detail=f"R script execution failed:\n{result.stderr}"
            )
        

        
        output_dir = file_path.parent / "id_conversion"
        output_dir.mkdir(parents=True, exist_ok=True)
        result_path = output_dir / file_path.name
        shutil.copy2(file_path, result_path)
        parameters_file = save_parameters(
            output_dir,
            "id_conversion",
            {
                "csv_filename": file_path.name,
                "from_type": from_type,
                "Species": Species,
                "to_types": [value for value in to_types.split(",") if value],
            },
        )
        archive_dir = Path(tempfile.mkdtemp(prefix="id_conversion_result_"))
        zip_path = archive_dir / "id_conversion_result.zip"
        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as archive:
            archive.write(result_path, result_path.name)
            archive.write(parameters_file, parameters_file.name)
        background_tasks.add_task(shutil.rmtree, archive_dir)

        return FileResponse(
                    path=str(zip_path),
                    filename=zip_path.name,
                    media_type="application/zip"
                )
    
    except HTTPException:
        raise
    except Exception as e:
        logger.error(f"Error in ID conversion: {str(e)}")
        raise HTTPException(status_code=500, detail=str(e))
