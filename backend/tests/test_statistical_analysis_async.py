import asyncio
import sys
from pathlib import Path


sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from routes import fastapi_statistical_analysis as route


def test_rscript_processes_run_concurrently(monkeypatch):
    """A long statistical analysis must yield the event loop to other requests."""
    active = 0
    peak_active = 0

    class FakeProcess:
        returncode = 0

        async def communicate(self):
            nonlocal active
            await asyncio.sleep(0.01)
            active -= 1
            return b"completed", b""

    async def fake_create_subprocess_exec(*command, **kwargs):
        nonlocal active, peak_active
        active += 1
        peak_active = max(peak_active, active)
        await asyncio.sleep(0.01)
        return FakeProcess()

    monkeypatch.setattr(asyncio, "create_subprocess_exec", fake_create_subprocess_exec)

    async def run_two_analyses():
        return await asyncio.gather(
            route._run_rscript(["Rscript", "first.R"]),
            route._run_rscript(["Rscript", "second.R"]),
        )

    results = asyncio.run(run_two_analyses())

    assert peak_active == 2
    assert results == [(0, "completed", ""), (0, "completed", "")]
