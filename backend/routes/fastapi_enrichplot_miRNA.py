import subprocess
import shutil
import tempfile
import zipfile
from pathlib import Path
from typing import Optional

from fastapi import APIRouter, HTTPException, BackgroundTasks, Body
from fastapi.responses import FileResponse
from pydantic import BaseModel


router = APIRouter(
    prefix="/enrichplot-miRNA",
    tags=["Enrichplot"],
)


class EnrichplotMiRNAParams(BaseModel):
    workspace: str
    method: str
    combo_select: str
    search_strategy: str
    showCategory: int
    org_db: str
    pvalueCutoff: float
    plot_width: float
    plot_height: float

    # "target"  : target/miRNA_target_*.csv 기반 GO enrichment
    # "network" : target/miRNA_target_*_share_{threshold}.csv 기반 GO enrichment
    source_mode: str = "target"

    # network mode에서 사용할 share threshold
    # 예: 2 → miRNA_target_validated_only_share_2.csv
    share_threshold: Optional[int] = 2

    # 기존 프론트 호환용 필드입니다.
    # 새 구조에서는 사용하지 않습니다.
    network_folder_name: Optional[str] = None


def get_strategy_folder_name(search_strategy: str) -> str:
    strategy_name = search_strategy

    if strategy_name == "validated_only":
        strategy_name = "validated"
    elif strategy_name == "predicted_only":
        strategy_name = "predicted"

    return strategy_name


@router.post("/")
def run_enrichplot_mirna(
    background_tasks: BackgroundTasks,
    params: EnrichplotMiRNAParams = Body(...),
):
    """Run miRNA target/network-shared GO enrichment analysis and return results as a ZIP file."""
    try:
        print("Received parameters for miRNA OrgDb:", params.org_db)

        # =========================
        # 1. R script path
        # =========================
        if params.org_db == "Ppatens":
            raise HTTPException(
                status_code=400,
                detail="P. patens miRNA enrichment is not currently supported.",
            )

        r_script_path = (
            Path(__file__).resolve().parent.parent
            / "rcode"
            / "run_enrichplot_miRNA.R"
        )

        if not r_script_path.exists():
            raise HTTPException(
                status_code=500,
                detail=f"R script not found at {r_script_path}",
            )

        # =========================
        # 2. Validate source mode
        # =========================
        source_mode = (params.source_mode or "target").strip().lower()

        if source_mode not in ["target", "network"]:
            raise HTTPException(
                status_code=400,
                detail="source_mode는 'target' 또는 'network'만 가능합니다.",
            )

        share_threshold = int(params.share_threshold or 2)

        # =========================
        # 3. Path matching R script output_root
        # =========================
        base_dir = (
            Path(params.workspace)
            / "csv-files"
            / "output"
            / params.method
            / "deg-miRNA"
            / params.combo_select
        )

        target_dir = base_dir / "target"

        strategy_folder = get_strategy_folder_name(params.search_strategy)

        if source_mode == "network":
            output_root = (
                target_dir
                / f"{strategy_folder}_share_{share_threshold}"
            )
        else:
            output_root = (
                target_dir
                / strategy_folder
            )

        # =========================
        # 4. R script command
        # R args:
        # 1 workspace
        # 2 method
        # 3 combo_select
        # 4 search_strategy
        # 5 showCategory
        # 6 org_db
        # 7 p_cut
        # 8 width
        # 9 height
        # 10 source_mode
        # 11 share_threshold
        # =========================
        cmd = [
            "Rscript",
            str(r_script_path),
            params.workspace,
            params.method,
            params.combo_select,
            params.search_strategy,
            str(params.showCategory),
            params.org_db,
            str(params.pvalueCutoff),
            str(params.plot_width),
            str(params.plot_height),
            source_mode,
            str(share_threshold),
        ]

        print("Running command:", " ".join(cmd))

        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            encoding="utf-8",
        )

        if result.stdout:
            print("✅ Rscript stdout:", result.stdout)

        if result.returncode != 0:
            print("❌ Rscript stderr:", result.stderr)
            raise HTTPException(
                status_code=500,
                detail=f"Rscript execution failed:\n{result.stderr}",
            )

        # =========================
        # 5. Check output directory
        # =========================
        if not output_root.exists():
            raise HTTPException(
                status_code=500,
                detail=(
                    "Output directory not found. "
                    "R script might have failed or target/share file is missing. "
                    f"Checked path: {output_root}"
                ),
            )

        # =========================
        # 6. Create ZIP
        # ZIP 내부에는 BP/CC/MF 폴더가 바로 보이도록 압축
        # =========================
        tmp_dir = tempfile.mkdtemp()
        zip_path = Path(tmp_dir) / "enrich_results.zip"

        with zipfile.ZipFile(
            zip_path,
            "w",
            zipfile.ZIP_DEFLATED,
        ) as zipf:
            for file in output_root.rglob("*"):
                if file.is_file():
                    arcname = file.relative_to(output_root)
                    zipf.write(
                        file,
                        arcname,
                    )

        background_tasks.add_task(
            shutil.rmtree,
            tmp_dir,
        )

        return FileResponse(
            zip_path,
            media_type="application/zip",
            filename=(
                f"enrich_{source_mode}_"
                f"{params.combo_select}_"
                f"{params.search_strategy}_"
                f"share_{share_threshold if source_mode == 'network' else 'all'}.zip"
            ),
        )

    except subprocess.SubprocessError as e:
        raise HTTPException(
            status_code=500,
            detail=f"Subprocess error: {e}",
        )

    except HTTPException:
        raise

    except Exception as e:
        raise HTTPException(
            status_code=500,
            detail=str(e),
        )
