from pathlib import Path
import subprocess

from fastapi import APIRouter, BackgroundTasks, Form, HTTPException
from fastapi.responses import FileResponse
import shutil
import tempfile
import zipfile

from routes.analysis_parameters import save_parameters


router = APIRouter(prefix="/expression-filter", tags=["Expression Filtering"])

@router.post("/")
async def filter_expression_data(
    background_tasks: BackgroundTasks,
    selected_csv_path: str = Form(...),
    min_samples: int = Form(...),
    min_count: float = Form(...),
):
    try:
        source_path = Path(selected_csv_path)
        if not source_path.is_file() or source_path.suffix.lower() != ".csv":
            raise HTTPException(status_code=400, detail="A valid CSV file is required.")

        r_script_path = (
            Path(__file__).resolve().parent.parent
            / "rcode"
            / "run_expression_filter.R"
        )
        command = [
            "Rscript",
            str(r_script_path),
            str(source_path),
            str(min_samples),
            str(min_count),
        ]

        result = subprocess.run(
            command,
            text=True,
            capture_output=True,
            timeout=300,
        )

        if result.returncode != 0:
            error_message = result.stderr.strip() or "R expression filtering failed."
            if result.returncode == 2:
                error_message = error_message.replace("VALIDATION_ERROR: ", "", 1)
                raise HTTPException(status_code=400, detail=error_message)
            raise HTTPException(status_code=500, detail=error_message)

        metrics = {}
        for line in result.stdout.splitlines():
            key, separator, value = line.partition("=")
            if separator:
                metrics[key.strip()] = value.strip()

        required_metrics = {
            "SAMPLE_COUNT",
            "SOURCE_GENE_COUNT",
            "FILTERED_GENE_COUNT",
            "REMOVED_GENE_COUNT",
            "OUTPUT_PATH",
        }
        if not required_metrics.issubset(metrics):
            raise HTTPException(
                status_code=500,
                detail="R expression filtering did not return the expected summary.",
            )

        output_path = Path(metrics["OUTPUT_PATH"])
        if not output_path.is_file():
            raise HTTPException(
                status_code=500,
                detail=f"Filtered CSV was not generated at {output_path}",
            )

        result_dir = source_path.parent / "expression_filter"
        result_dir.mkdir(parents=True, exist_ok=True)
        result_path = result_dir / output_path.name
        shutil.copy2(output_path, result_path)
        parameters_file = save_parameters(
            result_dir,
            "expression_filter",
            {
                "source_filename": source_path.name,
                "output_filename": output_path.name,
                "min_expression": min_count,
                "min_samples": min_samples,
                "sample_count": int(metrics["SAMPLE_COUNT"]),
                "source_gene_count": int(metrics["SOURCE_GENE_COUNT"]),
                "filtered_gene_count": int(metrics["FILTERED_GENE_COUNT"]),
                "removed_gene_count": int(metrics["REMOVED_GENE_COUNT"]),
            },
        )
        archive_dir = Path(tempfile.mkdtemp(prefix="expression_filter_result_"))
        zip_path = archive_dir / "expression_filter_result.zip"
        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as archive:
            archive.write(result_path, result_path.name)
            archive.write(parameters_file, parameters_file.name)
        background_tasks.add_task(shutil.rmtree, archive_dir)
        return FileResponse(
            path=str(zip_path),
            filename=zip_path.name,
            media_type="application/zip",
        )
    except HTTPException:
        raise
    except subprocess.TimeoutExpired as exc:
        raise HTTPException(status_code=500, detail="Rscript execution timeout.") from exc
    except OSError as exc:
        raise HTTPException(status_code=500, detail=str(exc)) from exc
    except Exception as exc:
        raise HTTPException(status_code=500, detail=str(exc)) from exc
