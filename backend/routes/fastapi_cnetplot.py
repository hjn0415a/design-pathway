
from fastapi import APIRouter, HTTPException, BackgroundTasks
from fastapi.responses import FileResponse
from pydantic import BaseModel
import subprocess
from pathlib import Path
import zipfile
from typing import Literal

from routes.analysis_parameters import save_parameters

router = APIRouter(prefix="/cnetplot", tags=["Cnetplot"])

class CnetRequest(BaseModel):
    workspace: str       # DEG 결과 폴더
    method: str          # DEG 결과 폴더 combo_names.csv 위치
    combo: str
    showCategory: int
    database: Literal["GO", "Reactome"] = "GO"
    plot_width: float
    plot_height: float
    layout_type: str
    # circular_plot: bool
    color_edge: str
    size_edge: float
    color_category: str
    size_category: float
    color_item: str
    size_item: float

@router.post("/")
def run_cnetplot(req: CnetRequest, background_tasks: BackgroundTasks):
    """Generate Cnet plots for selected combos and return ZIP file."""
    workspace_root = (Path(req.workspace) / "csv-files" / "output").resolve()
    output_root = (workspace_root / req.method / "deg").resolve()
    if not output_root.is_relative_to(workspace_root):
        raise HTTPException(status_code=400, detail="Invalid method path")
    combo_dir = (output_root / req.combo).resolve()
    if combo_dir.parent != output_root or not req.combo or "," in req.combo:
        raise HTTPException(status_code=400, detail="Invalid comparison result path")
    if not (combo_dir / "filtered_gene_list.csv").is_file():
        raise HTTPException(status_code=404, detail="DEG / comparison result not found")

    # ✅ R 스크립트 경로
    r_script_path = Path(__file__).resolve().parent.parent / "rcode" / "run_cnetplot.R"
    if not r_script_path.exists():
        raise HTTPException(status_code=500, detail=f"R script not found at {r_script_path}")

    # ✅ Rscript 실행 (6개 인자 정확히 전달)
    cmd = [
        "Rscript",
        str(r_script_path),
        str(req.workspace),
        str(req.method),
        req.combo,
        str(req.showCategory),
        str(req.plot_width),
        str(req.plot_height),
        str(req.layout_type),
        # str(req.circular_plot),
        str(req.color_edge),
        str(req.size_edge),
        str(req.color_category),
        str(req.size_category),
        str(req.color_item),
        str(req.size_item),
        req.database,
    ]

    print("Running command:", " ".join(cmd))

    try:
        # Rscript 실행
        result = subprocess.run(cmd, text=True, capture_output=True)

        if result.returncode != 0:
            print("❌ Rscript stderr:")
            print(result.stderr)
            raise HTTPException(
                status_code=500,
                detail=f"Rscript execution failed:\n{result.stderr}"
            )

        # 결과를 ZIP으로 패키징
        output_dir = combo_dir / "cnetplot"
        database_marker = "_Reactome_" if req.database == "Reactome" else "_GO_"
        result_files = [
            file for file in output_dir.rglob("*_cnetplot.svg")
            if database_marker in file.name
        ]
        if not result_files:
            raise HTTPException(status_code=500, detail="Cnetplot did not produce any SVG files.")
        if Path(req.workspace).name.casefold() == "mrna":
            save_parameters(output_dir, "cnetplot", req.model_dump(exclude={"workspace"}))
        zip_path = combo_dir / "cnetplot.zip"
        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zipf:
            for file in result_files:
                zipf.write(file, file.relative_to(output_dir))
            parameters_path = output_dir / "parameters.json"
            if parameters_path.is_file():
                zipf.write(parameters_path, parameters_path.name)

        # ZIP 파일 응답 후 자동 삭제
        background_tasks.add_task(zip_path.unlink)

        return FileResponse(
            zip_path,
            media_type="application/zip",
            filename="cnetplot.zip"
        )

    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))
