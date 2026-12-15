# fastapi_upload.py
from fastapi import APIRouter, UploadFile, File, Form, BackgroundTasks, HTTPException
from fastapi.responses import FileResponse
from pathlib import Path
import asyncio
import zipfile
import shutil
import pandas as pd
import numpy as np
import re
import tempfile

from routes.analysis_parameters import save_parameters

router = APIRouter(prefix="/statistical-analysis", tags=["statistical analysis"])


async def _run_rscript(command: list[str]) -> tuple[int, str, str]:
    """Run R without blocking the FastAPI event loop.

    Each request owns its own subprocess, so independent statistical analyses
    can run concurrently while lightweight endpoints remain responsive.
    """
    process = await asyncio.create_subprocess_exec(
        *command,
        stdout=asyncio.subprocess.PIPE,
        stderr=asyncio.subprocess.PIPE,
    )
    stdout, stderr = await process.communicate()
    return (
        process.returncode,
        stdout.decode("utf-8", errors="replace"),
        stderr.decode("utf-8", errors="replace"),
    )


def _derive_method_name(filename: str) -> str:
    """파일 이름을 method 이름으로 변환 (공백/확장자 제거)."""
    stem = Path(filename).stem
    return stem.replace(" ", "_")


def _ensure_required_columns(df: pd.DataFrame) -> pd.DataFrame:
    """
    필수 컬럼 검증:
    - log2FoldChange
    - padj
    """
    if df.empty:
        raise HTTPException(status_code=400, detail="파일에 데이터가 없습니다.")

    required = {"log2FoldChange", "padj"}
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise HTTPException(status_code=400, detail=f"필수 컬럼이 없습니다: {', '.join(missing)}")

    return df




@router.post("/")
async def run_statistical_analysis(
    background_tasks: BackgroundTasks,
    do_analysis: str = Form(...),
    selected_csv_path: str = Form(...),
    control_group: str = Form(...),
    data_type: str = Form(...),
    log_transform: str = Form(...),
    method_prefix: str = Form(""),
    overwrite: bool = Form(False),
    batch_effect: str = Form("False"),
    independent_filtering: bool = Form(True),
    alpha: float = Form(0.1, gt=0, lt=1),
    metadata_file: UploadFile | None = File(None)
):
    method_prefix = method_prefix.strip()
    if method_prefix and not re.fullmatch(r"[\w-]+", method_prefix):
        raise HTTPException(status_code=400, detail="Prefix에는 문자, 숫자, 밑줄, 하이픈만 사용할 수 있습니다.")
    staging = tempfile.TemporaryDirectory()
    try:
        source_path = Path(selected_csv_path)
        output_path = source_path.parent / "output"
        file_path = Path(staging.name) / source_path.name
        shutil.copy2(source_path, file_path)
        target_path = file_path.parent / "output"
        target_path.mkdir(parents=True, exist_ok=True)

        # 결과가 저장될 부모 디렉토리
        print("do_analysis:", do_analysis)
        print("selected_csv_path:", selected_csv_path)
        print("control_group:", control_group)
        if do_analysis == "False":
            method_name = _derive_method_name(file_path.name)
            if method_prefix:
                method_name = f"{method_prefix}_{method_name}"
            method_dir = target_path / method_name
            method_dir.mkdir(parents=True, exist_ok=True)
            df = pd.read_csv(file_path)
            df = _ensure_required_columns(df)

            # stat 열 계산: sign(log2FoldChange) * -log10(padj)
            if 'stat' not in df.columns:
                df['stat'] = np.sign(df['log2FoldChange']) * -np.log10(df['padj'])
            merged_path = method_dir / f"merged_results_{method_name}.csv"
            df.to_csv(merged_path, index=False)            # analysis_info.csv 작성 (단일 method)
            analysis_info_path = target_path /"analysis_info.csv"
            analysis_info_path.parent.mkdir(parents=True, exist_ok=True)
            analysis_info_df = pd.DataFrame({"analysis_type": [method_name]})
            analysis_info_df.to_csv(analysis_info_path, index=False)


        else:
        # R 스크립트 실행 (control_group, case_group 인자 추가)
            if data_type=="DESeq2 (Count Data)":
                r_script_path = Path(__file__).parent.parent / "rcode" / "DESeq2_copy.R"
                metadata_name = ""
                if batch_effect == "True":
                    if not metadata_file:
                        raise HTTPException(status_code=400, detail="Batch metadata is required.")
                    metadata_name = Path(metadata_file.filename or "metadata.csv").name
                    metadata_dir = file_path.parent / "metadata"
                    metadata_dir.mkdir(exist_ok=True)
                    (metadata_dir / metadata_name).write_bytes(await metadata_file.read())
                returncode, _stdout, stderr = await _run_rscript(
                    [
                        "Rscript", str(r_script_path), str(file_path), control_group, method_prefix, metadata_name, str(independent_filtering), str(alpha)
                    ],
                )
                    
                if returncode != 0:
                    print("❌ Rscript stderr:")
                    print(stderr)
                    raise HTTPException(status_code=500, detail=f"Rscript execution failed:\n{stderr}")
                
            elif data_type=="edgeR (Count Data)":
                r_script_path = Path(__file__).parent.parent / "rcode" / "edgeR_2rep.R"
                returncode, _stdout, stderr = await _run_rscript(
                    ["Rscript", str(r_script_path), str(file_path), control_group, method_prefix]
                )

                if returncode != 0:
                    print("❌ Rscript stderr:")
                    print(stderr)
                    raise HTTPException(status_code=500, detail=f"Rscript execution failed:\n{stderr}")

            else:
                r_script_path = Path(__file__).parent.parent / "rcode" / "limma_all.R"

                # Map UI selection to limma_trend flag for the R script
                # UI options: "DESeq2 (Count Data)", "limma", "limma-trend"
                if data_type == "limma-trend":
                    limma_trend_str = "True"
                else:
                    # default (including when data_type == "limma") -> no trend
                    limma_trend_str = "False"

                # Note: limma_all.R currently reads limma_trend from the 3rd arg
                # and log_transform from the 4th arg, so pass in that order.
                returncode, _stdout, stderr = await _run_rscript(
                    [
                        "Rscript", str(r_script_path), str(file_path), control_group, limma_trend_str, log_transform, method_prefix
                    ]
                )
                    
                if returncode != 0:
                    print("❌ Rscript stderr:")
                    print(stderr)
                    raise HTTPException(status_code=500, detail=f"Rscript execution failed:\n{stderr}")
        
        # R에서 생성한 method를 그대로 저장하고 기존 결과는 보존합니다.
        info_path = target_path / "analysis_info.csv"
        info = pd.read_csv(info_path)
        methods = info["analysis_type"].dropna().tolist()
        conflicts = [name for name in methods if (output_path / name).exists()]
        if conflicts and not overwrite:
            raise HTTPException(status_code=409, detail=f"이미 존재하는 method입니다: {', '.join(conflicts)}. Prefix를 변경하거나 덮어쓰기를 선택해주세요.")
        existing_info = output_path / "analysis_info.csv"
        if existing_info.exists():
            previous = pd.read_csv(existing_info)
            replaced = pd.Series(False, index=previous.index)
            for column in ("analysis_type", "deg_method", "mirna_deg_method"):
                if column in previous:
                    replaced |= previous[column].isin(methods)
            info = pd.concat([previous[~replaced], info], ignore_index=True)
        info.to_csv(info_path, index=False)

        request_parameters = {
            "do_analysis": do_analysis == "True",
            "file_name": source_path.name,
            "control_group": control_group,
            "data_type": data_type,
            "log_transform": log_transform == "True",
            "method_prefix": method_prefix,
            "overwrite": overwrite,
            "batch_effect": batch_effect == "True",
            "independent_filtering": independent_filtering,
            "alpha": alpha,
            "metadata_name": Path(metadata_file.filename).name if metadata_file and metadata_file.filename else "",
        }
        for name in methods:
            save_parameters(
                target_path / name,
                "statistical_analysis",
                request_parameters,
            )

        # ZIP에는 이번 결과와 병합된 registry만 포함합니다.
        output_path.mkdir(parents=True, exist_ok=True)
        zip_path = output_path / "Deseq2_total.zip"
        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zipf:
            for file in target_path.rglob("*"):  # target_path로 수정
                if file.is_file() and file != zip_path:
                    arcname = file.relative_to(target_path)  # target_path로 수정
                    zipf.write(file, arcname)

        for name in methods:
            destination = output_path / name
            if destination.exists():
                shutil.rmtree(destination)
            shutil.move(str(target_path / name), destination)
        shutil.copy2(info_path, existing_info)

        # ZIP 파일 응답
        return FileResponse(
            path=str(zip_path),
            filename="Deseq2_total.zip",
            media_type="application/zip"
        )

    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))
    finally:
        staging.cleanup()
