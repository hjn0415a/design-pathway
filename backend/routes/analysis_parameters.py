"""Persistence helpers for analysis configuration snapshots."""

from __future__ import annotations

import json
from datetime import UTC, datetime
from pathlib import Path
from typing import Any


def save_parameters(output_dir: Path, analysis: str, parameters: dict[str, Any]) -> Path:
    """Atomically write the successful analysis request beside its artifacts."""
    output_dir.mkdir(parents=True, exist_ok=True)
    payload = {
        "schema_version": 1,
        "analysis": analysis,
        "saved_at": datetime.now(UTC).isoformat(),
        "parameters": parameters,
    }
    destination = output_dir / "parameters.json"
    temporary = destination.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    temporary.replace(destination)
    return destination
