"""Read persisted analysis configuration snapshots from result directories."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd


def list_analysis_methods(workspace: Path) -> list[str]:
    """Return the analysis_type values (e.g. "wald_A_B", "LRT") that Statistical
    Analysis has produced output for in this workspace."""
    analysis_info_path = Path(workspace) / "csv-files" / "output" / "analysis_info.csv"
    if not analysis_info_path.exists():
        return []
    try:
        info_df = pd.read_csv(analysis_info_path)
    except (OSError, pd.errors.EmptyDataError, pd.errors.ParserError):
        return []
    if "analysis_type" not in info_df.columns:
        return []
    return info_df["analysis_type"].dropna().unique().tolist()


def format_method_label(option: str) -> str:
    """Render an analysis_type value (e.g. "wald_A_B") for display."""
    if option == "LRT":
        return "All groups"
    if option.startswith("wald_"):
        return f"Two groups: {option.replace('wald_', '').replace('_', ' ')}"
    return option


def load_parameters(path: Path) -> dict[str, Any]:
    """Return the parameter payload from a valid snapshot, or an empty mapping."""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}

    parameters = data.get("parameters", data)
    return parameters if isinstance(parameters, dict) else {}


def save_parameters(path: Path, parameters: dict[str, Any]) -> None:
    """Persist the successful request parameters beside an analysis result."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps({"parameters": parameters}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
