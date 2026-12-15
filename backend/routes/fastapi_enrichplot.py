import shutil
import csv
import subprocess
import tempfile
import zipfile
from pathlib import Path
from typing import Literal

from fastapi import APIRouter, BackgroundTasks, Body, HTTPException
from fastapi.responses import FileResponse
import pandas as pd
from pydantic import BaseModel, Field

from routes.analysis_parameters import save_parameters


router = APIRouter(prefix="/enrichplot", tags=["Enrichplot"])


class GoAnalysisParams(BaseModel):
    workspace: str
    method: str
    org_db: str
    pvalueCutoff: float
    Symbol: bool
    database: Literal["GO", "Reactome"] = "GO"


class GoPlotParams(BaseModel):
    workspace: str
    method: str
    showCategory: int
    plot_width: float
    plot_height: float
    database: Literal["GO", "Reactome"] = "GO"


class CompareSource(BaseModel):
    label: str = Field(min_length=1)
    path: str = Field(min_length=1)


class CompareParams(BaseModel):
    workspace: str
    sources: list[CompareSource] = Field(min_length=2)
    org_db: Literal["org.Hs.eg.db", "org.Mm.eg.db", "org.Ss.eg.db", "org.At.tair.db", "org.Gg.eg.db"]
    database: Literal["GO", "Reactome"] = "GO"
    pvalueCutoff: float = Field(default=0.05, gt=0, le=1)
    showCategory: int = Field(default=10, ge=1)
    plot_width: float = Field(default=10, gt=0)
    plot_height: float = Field(default=8, gt=0)
    readable: bool = True


@router.post("/compare")
def run_enrichment_compare(params: CompareParams, background_tasks: BackgroundTasks):
    workspace = Path(params.workspace).resolve()
    output_root = (workspace / "csv-files" / "output").resolve()
    sources = []
    source_roots = {}
    seen_paths = set()
    for source in params.sources:
        relative = source.path
        if relative in seen_paths:
            continue
        seen_paths.add(relative)
        path = (output_root / relative).resolve()
        source_root = output_root
        source_group = ""
        if not path.is_relative_to(output_root) or not path.is_file():
            path = (workspace / relative).resolve()
            if not path.is_relative_to(workspace) or not path.is_file():
                raise HTTPException(status_code=400, detail=f"DEG source not found: {relative}")
            parts = path.relative_to(workspace).parts
            if len(parts) < 5 or parts[0] not in {"mrna", "microrna"} or parts[1:3] != ("csv-files", "output"):
                raise HTTPException(status_code=400, detail=f"DEG source not found: {relative}")
            source_group = parts[0]
            source_root = (workspace / parts[0] / "csv-files" / "output").resolve()

        if not path.is_relative_to(source_root) or not path.is_file():
            raise HTTPException(status_code=400, detail=f"DEG source not found: {relative}")
        parts = path.relative_to(source_root).parts
        if len(parts) == 4 and parts[1] == "deg" and parts[3] == "filtered_gene_list.csv":
            if source_group and not relative.startswith("mrna/"):
                raise HTTPException(status_code=400, detail=f"Invalid mRNA source path: {relative}")
        elif (len(parts) == 5 and parts[1] == "deg-miRNA" and parts[3] == "target"
              and parts[4].startswith("miRNA_target_") and path.suffix == ".csv"
              and (path.parent.parent / "filtered_miRNA_list.csv").is_file()):
            pass
        else:
            raise HTTPException(status_code=400, detail=f"Select a DEG or miRNA target result: {relative}")
        sources.append({"label": source.label, "path": str(path)})
        source_roots[str(path)] = (source_root, source_group)
    if len({source["path"] for source in sources}) < 2:
        raise HTTPException(status_code=400, detail="Select at least two different gene sets.")
    if params.database == "Reactome" and params.org_db not in {"org.Hs.eg.db", "org.Mm.eg.db"}:
        raise HTTPException(status_code=400, detail="Reactome supports human and mouse.")
    mrna_sources = [source for source in sources if source["label"].startswith("mRNA | ")]
    mirna_sources = [source for source in sources if source["label"].startswith("miRNA targets | ")]
    if len(mrna_sources) != 1 or len(mirna_sources) != 1:
        raise HTTPException(status_code=400, detail="Select exactly one mRNA DEG set and one miRNA target gene set.")

    result_dir = Path(params.workspace) / "mrna-micro" / "enrichment_compare" / params.database
    with tempfile.TemporaryDirectory() as tmpdir:
        manifest = Path(tmpdir) / "sources.csv"
        with manifest.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=["label", "path"])
            writer.writeheader()
            writer.writerows(sources)
        staged = Path(tmpdir) / "results"
        _run_rscript([
            "Rscript", str(Path(__file__).resolve().parent.parent / "rcode" / "run_enrichment_compare.R"),
            str(manifest), str(staged), params.org_db, str(params.pvalueCutoff),
            str(params.showCategory), str(params.plot_width), str(params.plot_height), params.database,
            str(params.readable).lower(),
        ])
        for source in sources:
            path = Path(source["path"])
            source_root, source_group = source_roots[str(path)]
            files = [path]
            if path.relative_to(source_root).parts[1] == "deg-miRNA":
                files.append(path.parent.parent / "filtered_miRNA_list.csv")
            for file in files:
                parts = file.relative_to(source_root).parts
                if parts[1] == "deg":
                    relative_file = Path("mrna", parts[0], parts[2], parts[3])
                else:
                    relative_file = Path("microrna", parts[0], parts[2], *parts[3:])
                destination = staged / "inputs" / relative_file
                destination.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(file, destination)
        source_parameters = {}
        for source in sources:
            path = Path(source["path"])
            source_root, _ = source_roots[str(path)]
            parts = path.relative_to(source_root).parts
            if parts[1] == "deg":
                source_parameters.update({
                    "mrna_method": parts[0],
                    "mrna_combo": parts[2],
                    "mrna_input": Path("inputs", "mrna", parts[0], parts[2], parts[3]).as_posix(),
                })
            else:
                source_parameters.update({
                    "mirna_method": parts[0],
                    "mirna_combo": parts[2],
                    "target_file": parts[4],
                    "mirna_input": Path("inputs", "microrna", parts[0], parts[2], "filtered_miRNA_list.csv").as_posix(),
                    "target_input": Path("inputs", "microrna", parts[0], parts[2], "target", parts[4]).as_posix(),
                })
        parameters_file = staged / "parameters.csv"
        parameter_frame = pd.read_csv(parameters_file, dtype=str) if parameters_file.is_file() else pd.DataFrame([{}])
        for key, value in source_parameters.items():
            parameter_frame[key] = value
        parameter_frame.to_csv(parameters_file, index=False)
        if result_dir.exists():
            shutil.rmtree(result_dir)
        shutil.copytree(staged, result_dir)
    return _zip_matching_files(result_dir, (".csv", ".rds", ".svg"), f"{params.database}_Compare.zip", background_tasks)


def _run_rscript(cmd: list[str]) -> None:
    result = subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        encoding="utf-8",
        shell=False,
    )
    print("Running command:", " ".join(cmd))
    if result.stdout:
        print(result.stdout)
    if result.returncode != 0:
        print("Rscript stderr:", result.stderr)
        raise HTTPException(
            status_code=500,
            detail=f"Rscript execution failed:\n{result.stderr}",
        )


def _zip_matching_files(
    output_root: Path,
    suffixes: tuple[str, ...],
    archive_name: str,
    background_tasks: BackgroundTasks,
    extra_files: tuple[Path, ...] = (),
) -> FileResponse:
    if not output_root.exists():
        raise HTTPException(
            status_code=500,
            detail=f"Output directory not found: {output_root}",
        )

    tmp_dir = Path(tempfile.mkdtemp())
    zip_path = tmp_dir / archive_name

    matched_files = [
        file for file in output_root.rglob("*")
        if file.is_file() and file.name.endswith(suffixes)
    ]
    if not matched_files:
        shutil.rmtree(tmp_dir)
        raise HTTPException(
            status_code=500,
            detail=f"No result files matching {', '.join(suffixes)} were created.",
        )

    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zipf:
        for file in matched_files:
            zipf.write(file, file.relative_to(output_root))
        for file in extra_files:
            if file.is_file():
                zipf.write(file, file.relative_to(output_root))

    background_tasks.add_task(shutil.rmtree, tmp_dir)
    return FileResponse(
        zip_path,
        media_type="application/zip",
        filename=archive_name,
    )


@router.post("/")
def run_go_analysis(
    background_tasks: BackgroundTasks,
    params: GoAnalysisParams = Body(...),
):
    """Run GO or Reactome enrichment and return its analysis artifacts."""
    try:
        if (
            params.database == "Reactome"
            and params.org_db not in {"org.Hs.eg.db", "org.Mm.eg.db"}
        ):
            raise HTTPException(
                status_code=400,
                detail="Reactome analysis is currently available for human and mouse.",
            )

        script_name = (
            "run_Ppatens_enrichplot.R"
            if params.org_db in {"Ppatens", "Ccamphora", "Sthermophilus_ASCC1275", "Paralichthys_olivaceus"}
            else "run_enrichplot.R"
        )
        r_script_path = (
            Path(__file__).resolve().parent.parent / "rcode" / script_name
        )
        if not r_script_path.exists():
            raise HTTPException(
                status_code=500,
                detail=f"R script not found at {r_script_path}",
            )

        cmd = [
            "Rscript",
            str(r_script_path),
            params.workspace,
            params.method,
            params.org_db,
            str(params.pvalueCutoff),
            "TRUE" if params.Symbol else "FALSE",
            params.database,
        ]
        _run_rscript(cmd)

        output_root = (
            Path(params.workspace)
            / "csv-files"
            / "output"
            / params.method
            / "deg"
        )
        if not any(output_root.rglob("*_enrichResult.rds")):
            raise HTTPException(status_code=500, detail="Enrichment analysis did not produce any result files.")
        if Path(params.workspace).name.casefold() == "mrna":
            for combo_dir in output_root.iterdir():
                if not combo_dir.is_dir():
                    continue
                result_names = ("BP", "CC", "MF") if params.database == "GO" else ("Reactome",)
                if not any((combo_dir / result_name).is_dir() for result_name in result_names):
                    continue
                parameters_dir = (
                    combo_dir
                    / ("GO" if params.database == "GO" else "Reactome")
                    / "enrichment_analysis"
                )
                save_parameters(
                    parameters_dir,
                    "enrichment_analysis",
                    params.model_dump(exclude={"workspace"}),
                )
        return _zip_matching_files(
            output_root,
            (
                "combo_names.csv",
                "filtered_gene_list.csv",
                "_result.csv",
                "_enrichResult.rds",
                "parameters.json",
            ),
            f"{params.database}_Analysis_Results.zip",
            background_tasks,
        )
    except HTTPException:
        raise
    except subprocess.SubprocessError as exc:
        raise HTTPException(status_code=500, detail=f"Subprocess error: {exc}")
    except Exception as exc:
        raise HTTPException(status_code=500, detail=str(exc))


@router.post("/plot")
def run_go_dotplot(
    background_tasks: BackgroundTasks,
    params: GoPlotParams = Body(...),
):
    """Create dotplots from existing GO or Reactome enrichment results."""
    try:
        r_script_path = (
            Path(__file__).resolve().parent.parent
            / "rcode"
            / "run_go_dotplot.R"
        )
        if not r_script_path.exists():
            raise HTTPException(
                status_code=500,
                detail=f"R script not found at {r_script_path}",
            )

        cmd = [
            "Rscript",
            str(r_script_path),
            params.workspace,
            params.method,
            str(params.showCategory),
            str(params.plot_width),
            str(params.plot_height),
            params.database,
        ]
        _run_rscript(cmd)

        output_root = (
            Path(params.workspace)
            / "csv-files"
            / "output"
            / params.method
            / "deg"
        )
        if not any(output_root.rglob("*_dotplot.svg")):
            raise HTTPException(status_code=500, detail="Dotplot analysis did not produce any SVG files.")
        parameters_file = output_root / "dotplot" / "parameters.json"
        if Path(params.workspace).name.casefold() == "mrna":
            save_parameters(
                parameters_file.parent,
                "enrichment_dotplot",
                params.model_dump(exclude={"workspace"}),
            )
        return _zip_matching_files(
            output_root,
            ("_dotplot.svg",),
            f"{params.database}_Dotplots.zip",
            background_tasks,
            extra_files=(parameters_file,),
        )
    except HTTPException:
        raise
    except subprocess.SubprocessError as exc:
        raise HTTPException(status_code=500, detail=f"Subprocess error: {exc}")
    except Exception as exc:
        raise HTTPException(status_code=500, detail=str(exc))
