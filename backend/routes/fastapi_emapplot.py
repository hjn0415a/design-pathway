import subprocess
from pathlib import Path
from fastapi import APIRouter, HTTPException, BackgroundTasks
from fastapi.responses import FileResponse
from pydantic import BaseModel
import zipfile
from typing import Literal

from routes.analysis_parameters import save_parameters

router = APIRouter(prefix="/emapplot", tags=["Emapplot"])

class EmapRequest(BaseModel):
    workspace: str       # DEG 결과 폴더
    method: str
    combo: str
    showCategory: int
    database: Literal["GO", "Reactome"] = "GO"
    plot_width: float
    plot_height: float
    layout_type: str
    node_color_by: str
    node_color_low: str
    node_color_high: str
    size_category: float
    color_edge: str
    node_label_size: int
    size_edge: float
    label_format: int

@router.post("/")
def run_emapplot(req: EmapRequest, background_tasks: BackgroundTasks):
    """Generate Emap plots for one selected DEG/comparison result."""
    try:
        workspace_root = (Path(req.workspace) / "csv-files" / "output").resolve()
        output_root = (workspace_root / req.method / "deg").resolve()
        if not output_root.is_relative_to(workspace_root):
            raise HTTPException(status_code=400, detail="Invalid method path")
        combo_dir = (output_root / req.combo).resolve()
        if combo_dir.parent != output_root or not req.combo or "," in req.combo:
            raise HTTPException(status_code=400, detail="Invalid combo")
        if not (combo_dir / "filtered_gene_list.csv").is_file():
            raise HTTPException(status_code=404, detail="Selected DEG/comparison result not found")

        # ⑥ Rscript 실행 경로
        r_script_path = Path(__file__).resolve().parent.parent / "rcode" / "run_emapplot.R"
        if not r_script_path.exists():
            raise HTTPException(status_code=500, detail=f"R script not found at {r_script_path}")

        # ⑦ Rscript 실행
        cmd = [
            "Rscript",
            str(r_script_path),
            str(req.workspace),
            str(req.method),
            req.combo,
            str(int(req.showCategory)),
            str(req.plot_width),
            str(req.plot_height),
            str(req.layout_type),
            str(req.node_color_by),
            str(req.node_color_low),
            str(req.node_color_high),
            str(req.size_category),
            str(req.color_edge),
            str(req.size_edge),
            str(req.node_label_size),
            str(req.label_format),
            req.database,
        ]

        result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
        if result.returncode != 0:
            raise HTTPException(status_code=500, detail=f"Rscript execution failed:\n{result.stderr}")

        # ⑧ ZIP 변환
        output_dir = combo_dir / "emapplot"
        database_marker = "_Reactome_" if req.database == "Reactome" else "_GO_"
        result_files = [
            file for file in output_dir.rglob("*_emapplot.svg")
            if database_marker in file.name
        ]
        if not result_files:
            raise HTTPException(status_code=500, detail="Emapplot did not produce any SVG files.")
        if Path(req.workspace).name.casefold() == "mrna":
            save_parameters(
                output_dir,
                "emapplot",
                req.model_dump(exclude={"workspace"}),
            )
        zip_path = output_root / "emapplot.zip"
        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zipf:
            for file in result_files:
                zipf.write(file, file.relative_to(output_dir))
            parameters_path = output_dir / "parameters.json"
            if parameters_path.is_file():
                zipf.write(parameters_path, parameters_path.name)

        # ZIP 삭제 예약
        background_tasks.add_task(zip_path.unlink)

        return FileResponse(
            zip_path,
            media_type="application/zip",
            filename="emapplot.zip"
        )

    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))
