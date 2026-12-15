"""Response ZIP cleanup must not race with frontend result replacement."""
import asyncio
from pathlib import Path
import shutil
import sys
from types import SimpleNamespace
import zipfile

from fastapi import BackgroundTasks
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from routes import fastapi_deg, fastapi_deg_miRNA


@pytest.mark.parametrize('mirna', [False, True])
def test_response_archives_survive_result_replacement(tmp_path, monkeypatch, mirna):
    route = fastapi_deg_miRNA if mirna else fastapi_deg
    method = 'wald_case_control'
    output = tmp_path / 'csv-files/output'
    method_dir = output / method
    method_dir.mkdir(parents=True)
    (method_dir / f'merged_results_{method}.csv').write_text('miRNA,log2FoldChange,padj\nmi1,2,0.01\n')
    result_dir = method_dir / ('deg-miRNA' if mirna else 'deg')
    filename = 'filtered_miRNA_list.csv' if mirna else 'filtered_gene_list.csv'

    def run(*args, **kwargs):
        combo = result_dir / 'FC2_p0.05'
        combo.mkdir(parents=True)
        (combo / filename).write_text('ID\nexample\n')
        (result_dir / 'combo_names.csv').write_text('combo\nFC2_p0.05\n')
        return SimpleNamespace(returncode=0, stdout='', stderr='')

    monkeypatch.setattr(route.subprocess, 'run', run)
    options = dict(workspace=str(tmp_path), method=method, fc_input='2', pval_input='0.05',
                   direction='all', pvalue_column='padj')
    responses = []
    try:
        for _ in range(2):
            cleanup = BackgroundTasks()
            if mirna:
                response = asyncio.run(route.run_deg(route.DegRequest(**options), cleanup))
            else:
                response = asyncio.run(route.run_deg(background_tasks=cleanup, **options))
            responses.append((Path(response.path), cleanup))
        assert responses[0][0] != responses[1][0]
        # Simulate the frontend deleting shared results after receiving the ZIP.
        shutil.rmtree(result_dir)
        for archive, cleanup in responses:
            assert not archive.is_relative_to(result_dir)
            with zipfile.ZipFile(archive) as zipped:
                assert f'{method}/{result_dir.name}/FC2_p0.05/{filename}' in zipped.namelist()
                assert 'analysis_info.csv' in zipped.namelist()
            asyncio.run(cleanup())
            assert not archive.exists()
            asyncio.run(cleanup())  # Cleanup is safe even if the ZIP is already gone.
    finally:
        for archive, _ in responses:
            archive.unlink(missing_ok=True)
