import subprocess
from pathlib import Path
from fastapi import APIRouter, HTTPException, BackgroundTasks
from fastapi.responses import FileResponse
from pydantic import BaseModel
import tempfile
import zipfile
import shutil
from typing import Literal

from routes.analysis_parameters import save_parameters

router = APIRouter(prefix="/pathway_heatmap", tags=["Pathway Heatmap"])

class PathwayHeatmapRequest(BaseModel):
    workspace: str
    method: str
    combo_name: str
    database: Literal["GO", "Reactome"] = "GO"
    ontology: str
    pathway_id: str
    width: float
    height: float
    pathway_geneid_type: str
    color_low: str
    color_high: str
    fontsize_row: int
    fontsize_col: int

@router.post("/")
async def pathway_heatmap(req: PathwayHeatmapRequest, background_tasks: BackgroundTasks):
    """
    This endpoint runs the run_pathway_heatmap.R script to generate a heatmap for a specific pathway.
    It takes the analysis parameters, executes the R script, zips the resulting SVG output,
    and returns it as a downloadable file.
    """
    r_script_path = Path(__file__).resolve().parent.parent / "rcode" / "run_pathway_heatmap.R"
    if not r_script_path.exists():
        print(f"ERROR: R script not found at {r_script_path}")
        raise HTTPException(
            status_code=500,
            detail=f"R script not found at {r_script_path}",
        )

    # Construct the command to run the R script
    args = [
        "Rscript",
        str(r_script_path),
        str(req.workspace), # Use the sanitized, absolute path
        str(req.method),
        str(req.combo_name),
        str(req.ontology),
        str(req.pathway_id),
        str(req.width),
        str(req.height),
        str(req.pathway_geneid_type),
        str(req.color_low),
        str(req.color_high),
        str(req.fontsize_row),
        str(req.fontsize_col),
        req.database,
    ]

    analysis_dir = "Reactome" if req.database == "Reactome" else req.ontology
    output_dir = Path(req.workspace) / "csv-files" / "output" / req.method / "deg" / req.combo_name / analysis_dir / "heatmap"
    if output_dir.exists():
        shutil.rmtree(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    print(f"Running R script with command: {' '.join(args)}")

    try:
        # Execute the R script
        process = subprocess.run(
            args,
            capture_output=True,
            text=True,
        )
        print(f"R script stdout:\n{process.stdout}")
        if process.stderr:
            print(f"R script stderr:\n{process.stderr}")
        
        if process.returncode != 0:
            raise HTTPException(
                status_code=500,
                detail=f"R script failed with error:\n{process.stderr or process.stdout}"
            )

        if not any(output_dir.glob("*.svg")):
            raise HTTPException(status_code=500, detail="Pathway heatmap did not produce an SVG file.")
        if Path(req.workspace).name.casefold() == "mrna":
            save_parameters(
                output_dir,
                "pathway_heatmap",
                req.model_dump(exclude={"workspace"}),
            )
        output_path = output_dir

        # 임시 디렉토리에서 ZIP 생성
        tmp_dir = tempfile.mkdtemp()
        zip_path = Path(tmp_dir) / "pathway_heatmap.zip"

        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zipf:
            for file in output_path.rglob("*"):
                if file.is_file():
                    arcname = file.relative_to(output_path)
                    zipf.write(file, arcname)

        # ZIP 파일 응답 후 삭제
        background_tasks.add_task(shutil.rmtree, tmp_dir)

        return FileResponse(
            zip_path,
            media_type="application/zip",
            filename="pathway_heatmap.zip"
        )

    except subprocess.SubprocessError as e:
        raise HTTPException(status_code=500, detail=f"Subprocess error: {e}")
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))



