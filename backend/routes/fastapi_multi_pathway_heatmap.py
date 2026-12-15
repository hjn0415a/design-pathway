"""Multi pathway heatmaps, kept separate from the Single endpoint."""

import shutil
import subprocess
import tempfile
import zipfile
from pathlib import Path
from typing import Literal

from fastapi import APIRouter, BackgroundTasks, HTTPException
from fastapi.responses import FileResponse
from pydantic import BaseModel, Field, model_validator

from routes.analysis_parameters import save_parameters

router = APIRouter(prefix="/multi_pathway_heatmap", tags=["Multi Pathway Heatmap"])
OUTPUT_FILES = (
    "multi_pathway_heatmap.svg", "pathway_gene_membership.csv",
    "heatmap_zscore.csv", "heatmap_rows.csv",
)


class MultiPathwayHeatmapRequest(BaseModel):
    workspace: str = Field(min_length=1)
    method: str = Field(min_length=1)
    combo_name: str = Field(min_length=1)
    ontology: str
    database: Literal["GO", "Reactome"]
    pathway_ids: list[str] = Field(min_length=2)
    pathway_geneid_type: str = Field(min_length=1)

    @model_validator(mode="after")
    def validate_selection(self):
        for value in (self.method, self.combo_name):
            if value in (".", "..") or any(c in value for c in ("/", "\\", "\x00")):
                raise ValueError("Method and combination must be directory names.")
        if self.database == "GO" and self.ontology not in ("BP", "CC", "MF"):
            raise ValueError("GO ontology must be BP, CC or MF.")
        if self.database == "Reactome":
            self.ontology = "Reactome"
        self.pathway_ids = list(dict.fromkeys(p.strip() for p in self.pathway_ids))
        if len(self.pathway_ids) < 2 or any(
            not p or "," in p or "\x00" in p for p in self.pathway_ids
        ):
            raise ValueError("Select at least two distinct, nonempty pathway IDs without commas.")
        return self


@router.post("/")
def multi_pathway_heatmap(req: MultiPathwayHeatmapRequest, background_tasks: BackgroundTasks):
    analysis = req.ontology if req.database == "GO" else "Reactome"
    suffix = f"GO_{analysis}" if req.database == "GO" else "Reactome"
    method_path = Path("csv-files") / "output" / req.method
    combo_path = method_path / "deg" / req.combo_name
    analysis_path = combo_path / analysis
    prefix = f"{req.method}_{req.combo_name}_{suffix}"
    inputs = (
        method_path / f"rld_{req.method}.rds",
        combo_path / "filtered_gene_list.csv",
        analysis_path / f"{prefix}_enrichResult.rds",
    )
    workspace = Path(req.workspace).resolve()
    for relative in inputs:
        if not (workspace / relative).is_file():
            raise HTTPException(404, f"Required input file not found: {relative}")

    # Isolate outputs per request, so concurrent runs cannot mix or return stale files.
    # Input symlinks avoid copying potentially large RLD files.
    temp_dir = Path(tempfile.mkdtemp(prefix="multi-pathway-"))
    try:
        for relative in inputs:
            target = temp_dir / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            target.symlink_to((workspace / relative).resolve())
        script = Path(__file__).resolve().parent.parent / "rcode" / "run_multi_pathway_heatmap.R"
        args = [
            "Rscript", str(script), str(temp_dir), req.method, req.combo_name,
            req.ontology, req.database, ",".join(req.pathway_ids), req.pathway_geneid_type,
        ]
        result = subprocess.run(args, capture_output=True, text=True, timeout=600)
        if result.returncode:
            raise HTTPException(500, f"Multi heatmap failed: {result.stderr or result.stdout}")
        output_dir = temp_dir / analysis_path / "multi_heatmap"
        if any(not (output_dir / name).is_file() for name in OUTPUT_FILES):
            raise HTTPException(500, "Multi heatmap did not produce all expected output files.")
        result_dir = output_dir
        if workspace.name.casefold() == "mrna":
            result_dir = workspace / analysis_path / "multi_heatmap"
            if result_dir.exists():
                shutil.rmtree(result_dir)
            shutil.copytree(output_dir, result_dir)
            save_parameters(
                result_dir,
                "multi_pathway_heatmap",
                req.model_dump(exclude={"workspace"}),
            )

        archive = temp_dir / "multi_pathway_heatmap.zip"
        with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as zipf:
            for name in OUTPUT_FILES:
                zipf.write(result_dir / name, name)
            parameters_path = result_dir / "parameters.json"
            if parameters_path.is_file():
                zipf.write(parameters_path, parameters_path.name)
        background_tasks.add_task(shutil.rmtree, temp_dir)
        return FileResponse(archive, media_type="application/zip", filename=archive.name)
    except subprocess.TimeoutExpired as exc:
        shutil.rmtree(temp_dir, ignore_errors=True)
        raise HTTPException(504, "Multi heatmap generation exceeded 10 minutes.") from exc
    except Exception:
        shutil.rmtree(temp_dir, ignore_errors=True)
        raise
