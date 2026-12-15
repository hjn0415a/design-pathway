from pathlib import Path
import subprocess
import zipfile

from fastapi import APIRouter, HTTPException, BackgroundTasks
from fastapi.responses import FileResponse
from pydantic import BaseModel


router = APIRouter(
    prefix="/cnetplot-miRNA",
    tags=["Cnetplot miRNA"],
)


class CnetRequest(BaseModel):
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
    color_edge: str
    size_edge: float
    color_category: str
    size_category: float
    color_item: str
    size_item: float


def get_strategy_folder_name(search_strategy: str) -> str:
    strategy_name = search_strategy

    if strategy_name == "validated_only":
        strategy_name = "validated"
    elif strategy_name == "predicted_only":
        strategy_name = "predicted"

    return strategy_name


def get_enrich_root(req: CnetRequest) -> Path:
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
def run_cnetplot(
    req: CnetRequest,
    background_tasks: BackgroundTasks,
):
    """Generate cnetplot SVG files from miRNA GO enrichment RDS results and return ZIP."""
    try:
        source_mode = (req.source_mode or "target").strip().lower()

        if source_mode not in ["target", "network"]:
            raise HTTPException(
                status_code=400,
                detail="source_mode는 'target' 또는 'network'만 가능합니다.",
            )

        # =========================
        # R script path
        # =========================
        r_script_path = (
            Path(__file__).resolve().parent.parent
            / "rcode"
            / "run_cnetplot_miRNA.R"
        )

        if not r_script_path.exists():
            raise HTTPException(
                status_code=500,
                detail=f"R script not found at {r_script_path}",
            )

        # =========================
        # Output path matching R script
        # =========================
        enrich_root = get_enrich_root(req)
        output_dir = enrich_root / "cnetplot"

        if not enrich_root.exists():
            raise HTTPException(
                status_code=404,
                detail=(
                    "GO enrichment 결과 폴더를 찾지 못했습니다. "
                    f"먼저 GO Enrichment를 실행해주세요: {enrich_root}"
                ),
            )

        # =========================
        # R command
        # R args:
        # 1 workspace
        # 2 method
        # 3 combo_select
        # 4 search_strategy
        # 5 source_mode
        # 6 share_threshold
        # 7 show_n
        # 8 width
        # 9 height
        # 10 layout_type
        # 11 color_edge
        # 12 size_edge
        # 13 color_category
        # 14 size_category
        # 15 color_item
        # 16 size_item
        # =========================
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
            str(req.color_edge),
            str(req.size_edge),
            str(req.color_category),
            str(req.size_category),
            str(req.color_item),
            str(req.size_item),
        ]

        print("Running Command:", " ".join(cmd))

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
                detail=f"Output cnetplot directory was not created by R script: {output_dir}",
            )

        # =========================
        # Create ZIP
        # =========================
        if source_mode == "network":
            zip_name = (
                f"cnetplot_{req.combo_select}_"
                f"{req.search_strategy}_share_{req.share_threshold}.zip"
            )
        else:
            zip_name = (
                f"cnetplot_{req.combo_select}_"
                f"{req.search_strategy}.zip"
            )

        zip_path = enrich_root / zip_name

        with zipfile.ZipFile(
            zip_path,
            "w",
            zipfile.ZIP_DEFLATED,
        ) as zipf:
            for file in output_dir.rglob("*"):
                if file.is_file() and file != zip_path:
                    arcname = file.relative_to(output_dir)
                    zipf.write(
                        file,
                        arcname,
                    )

        background_tasks.add_task(
            zip_path.unlink,
            missing_ok=True,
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
