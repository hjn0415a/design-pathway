"""Read persisted analysis configuration snapshots from result directories."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any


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
