import subprocess
import tempfile
import shutil
import zipfile
from pathlib import Path

from fastapi import APIRouter, HTTPException, BackgroundTasks
from fastapi.responses import FileResponse
from pydantic import BaseModel


router = APIRouter(
    prefix="/emapplot-miRNA",
    tags=["Emapplot miRNA"],
)


class EmapRequest(BaseModel):
    workspace: str
    method: str
    combo_select: str
    search_strategy: str

    # "target"  : target/validated 또는 target/predicted 결과 기반
    # "network" : target/validated_share_2 또는 target/predicted_share_2 결과 기반
    source_mode: str = "target"

    # source_mode == "network"일 때 사용
    share_threshold: int = 2

    show_n: int
    width: float
    height: float
    layout_type: str
    node_color_by: str
    node_color_low: str
    node_color_high: str
    size_category: float
    color_edge: str
    size_edge: float
    node_label_size: int
    label_format: int
    min_edge: float


def get_strategy_folder_name(search_strategy: str) -> str:
    strategy_name = search_strategy

    if strategy_name == "validated_only":
        strategy_name = "validated"
    elif strategy_name == "predicted_only":
        strategy_name = "predicted"

    return strategy_name


def get_enrich_root(req: EmapRequest) -> Path:
    workspace_path = Path(req.workspace)

    target_dir = (
        workspace_path
        / "csv-files"
        / "output"
        / req.method
        / "deg-miRNA"
        / req.combo_select
        / "target"
    )

    strategy_folder = get_strategy_folder_name(req.search_strategy)
    source_mode = (req.source_mode or "target").strip().lower()

    if source_mode == "network":
        return target_dir / f"{strategy_folder}_share_{req.share_threshold}"

    return target_dir / strategy_folder


@router.post("/")
def run_emapplot(
    req: EmapRequest,
    background_tasks: BackgroundTasks,
):
    """Generate Emap plots for miRNA GO enrichment results and return ZIP file."""

    try:
        source_mode = (req.source_mode or "target").strip().lower()

        if source_mode not in ["target", "network"]:
            raise HTTPException(
                status_code=400,
                detail="source_mode는 'target' 또는 'network'만 가능합니다.",
            )

        # =========================
        # Enrichment result path
        # =========================
        result_root = get_enrich_root(req)
        output_dir = result_root / "emapplot"

        if not result_root.exists():
            raise HTTPException(
                status_code=404,
                detail=(
                    "GO Enrichment 결과 폴더를 찾지 못했습니다. "
                    f"먼저 GO Enrichment를 실행해주세요: {result_root}"
                ),
            )

        # =========================
        # R script path
        # =========================
        r_script_path = (
            Path(__file__).resolve().parent.parent
            / "rcode"
            / "run_emapplot_miRNA.R"
        )

        if not r_script_path.exists():
            raise HTTPException(
                status_code=500,
                detail=f"R script not found at {r_script_path}",
            )

        cmd = [
            "Rscript",
            str(r_script_path),
            str(req.workspace),
            str(req.method),
            str(req.combo_select),
            str(req.search_strategy),
            source_mode,
            str(req.share_threshold),
            str(req.show_n),
            str(req.width),
            str(req.height),
            str(req.layout_type),
            str(req.node_color_by),
            str(req.node_color_low),
            str(req.node_color_high),
            str(req.size_category),
            str(req.color_edge),
            str(req.size_edge),
            str(req.node_label_size),
            str(req.label_format),
            str(req.min_edge),
        ]

        print("Running Command:", " ".join(cmd))

        # =========================
        # Run R script
        # =========================
        result = subprocess.run(
            cmd,
            text=True,
            capture_output=True,
            check=False,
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
        # Check output directory
        # =========================
        if not output_dir.exists():
            raise HTTPException(
                status_code=404,
                detail=(
                    "Output emapplot directory was not created by R script: "
                    f"{output_dir}"
                ),
            )

        # =========================
        # Create ZIP
        # =========================
        tmp_dir = tempfile.mkdtemp()

        if source_mode == "network":
            zip_name = (
                f"emapplot_{req.combo_select}_"
                f"{req.search_strategy}_share_{req.share_threshold}.zip"
            )
        else:
            zip_name = (
                f"emapplot_{req.combo_select}_"
                f"{req.search_strategy}.zip"
            )

        zip_path = Path(tmp_dir) / zip_name

        has_files = False

        with zipfile.ZipFile(
            zip_path,
            "w",
            zipfile.ZIP_DEFLATED,
        ) as zipf:
            for file in output_dir.rglob("*"):
                if file.is_file():
                    arcname = file.relative_to(output_dir)
                    zipf.write(
                        file,
                        arcname,
                    )
                    has_files = True

        if not has_files:
            shutil.rmtree(tmp_dir)
            raise HTTPException(
                status_code=404,
                detail=(
                    "emapplot 폴더는 존재하나 GO Term 조건을 만족하지 못해 "
                    "생성된 플롯 파일이 없습니다."
                ),
            )

        background_tasks.add_task(
            shutil.rmtree,
            tmp_dir,
        )

        return FileResponse(
            str(zip_path),
            media_type="application/zip",
            filename=zip_name,
        )

    except HTTPException:
        raise

    except subprocess.SubprocessError as e:
        raise HTTPException(
            status_code=500,
            detail=f"Subprocess error: {e}",
        )

    except Exception as e:
        raise HTTPException(
            status_code=500,
            detail=str(e),
        )
