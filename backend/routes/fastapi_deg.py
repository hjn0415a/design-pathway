from fastapi import APIRouter, Form, HTTPException, BackgroundTasks
from fastapi.responses import FileResponse
from pathlib import Path
from typing import Literal
import csv
import subprocess
import tempfile
import zipfile
import os
import shutil

from routes.analysis_parameters import save_parameters

router = APIRouter(prefix="/deg", tags=["DEG"])


def _register_deg_filters(output_root: Path, method: str, result_dir: Path) -> None:
    """Replace this method's DEG-filter records while preserving analysis rows."""
    info_path = output_root / "analysis_info.csv"
    rows = []
    fieldnames = ["analysis_type"]
    if info_path.is_file():
        with info_path.open("r", newline="", encoding="utf-8-sig") as handle:
            reader = csv.DictReader(handle)
            fieldnames = reader.fieldnames or fieldnames
            rows = list(reader)

    registry_fields = [
        "analysis_type",
        "record_type",
        "deg_method",
        "deg_filter",
        "deg_path",
    ]
    fieldnames = list(dict.fromkeys([*fieldnames, *registry_fields]))
    rows = [
        row
        for row in rows
        if not (
            row.get("record_type") == "deg_filter"
            and row.get("deg_method") == method
        )
    ]

    combo_path = result_dir / "combo_names.csv"
    if combo_path.is_file():
        with combo_path.open("r", newline="", encoding="utf-8-sig") as handle:
            combos = [
                row.get("combo", "")
                for row in csv.DictReader(handle)
                if row.get("combo")
            ]
        for combo in combos:
            gene_file = result_dir / combo / "filtered_gene_list.csv"
            if gene_file.is_file():
                rows.append(
                    {
                        "analysis_type": "",
                        "record_type": "deg_filter",
                        "deg_method": method,
                        "deg_filter": combo,
                        "deg_path": gene_file.relative_to(output_root).as_posix(),
                    }
                )

    with info_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

@router.post("/")
async def run_deg(
    background_tasks: BackgroundTasks,
    workspace: str = Form(...),
    method: str = Form(...),
    fc_input: str = Form(...),
    pval_input: str = Form(...),
    direction: Literal["all", "up", "down"] = Form("all"),
    pvalue_column: Literal["padj", "pvalue"] = Form("padj")
):

    # 결과 디렉토리 설정
    workspace_path = Path(workspace)
    result_dir = workspace_path / "csv-files" / "output" / method/"deg"
    if result_dir.exists():
        shutil.rmtree(result_dir)
    result_dir.mkdir(parents=True, exist_ok=True)
    print(f"pval_input: {pval_input}, fc_input: {fc_input}")

    # R 스크립트 경로 지정
    r_script_path = Path(__file__).resolve().parent.parent / "rcode" / "run_deg.R"

    # R 스크립트 실행 명령어 구성
    cmd = [
        "Rscript",
        str(r_script_path),
        str(workspace_path),
        str(method),
        str(fc_input),
        str(pval_input),
        direction,
        pvalue_column
    ]

    try:
        result = subprocess.run(cmd, text=True, capture_output=True)

        if result.stdout:
            print("--- R Output ---")
            print(result.stdout)

        if result.returncode != 0:
            print("❌ Rscript stderr:")
            print(result.stderr)
            raise HTTPException(
                status_code=500,
                detail=f"Rscript execution failed:\n{result.stderr}"
            )

        _register_deg_filters(
            workspace_path / "csv-files" / "output", method, result_dir
        )

        if not (result_dir / "combo_names.csv").is_file():
            raise HTTPException(status_code=500, detail="DEG analysis did not produce combo_names.csv.")

        if workspace_path.name.casefold() == "mrna":
            save_parameters(
                result_dir,
                "deg",
                {
                    "method": method,
                    "fc_input": fc_input,
                    "pval_input": pval_input,
                    "pvalue_column": pvalue_column,
                    "direction": direction,
                },
            )
        
        output_root = workspace_path / "csv-files" / "output"
        analysis_info = output_root / "analysis_info.csv"
        # Keep the response archive outside results shared with the frontend.
        with tempfile.NamedTemporaryFile(prefix="deg_", suffix=".zip", delete=False) as archive_file:
            zip_path = Path(archive_file.name)
        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zipf:
            for file in result_dir.rglob("*"):
                if file.is_file() and file != zip_path:
                    arcname = file.relative_to(output_root)
                    zipf.write(file, arcname)
            if analysis_info.is_file():
                zipf.write(analysis_info, analysis_info.relative_to(output_root))

        # ✅ 응답 후 zip 파일 자동 삭제
        background_tasks.add_task(zip_path.unlink, missing_ok=True)

        return FileResponse(
            zip_path,
            media_type="application/zip",
            filename="deg.zip"
        )

    except subprocess.SubprocessError as e:
        raise HTTPException(status_code=500, detail=f"Subprocess error: {e}")
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))
