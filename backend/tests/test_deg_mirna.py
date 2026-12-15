"""Exercise miRNA DEG filtering through the API and the real R script."""
import csv
import io
from pathlib import Path
import shutil
import sys
import subprocess
import zipfile

import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from routes.fastapi_deg_miRNA import router


@pytest.fixture
def analysis(tmp_path):
    method = 'wald_case_control'
    output = tmp_path / 'csv-files/output'
    folder = output / method
    folder.mkdir(parents=True)
    merged = folder / f'merged_results_{method}.csv'
    merged.write_text(
        'miRNA,log2FoldChange,padj,pvalue\n'
        'mi1,2,0.01,0.001\nmi2,2,0.2,0.01\nmi3,2,NA,0.02\n'
        'mi4,0.2,0.01,0.001\nmi5,-2,0.02,0.004\n'
    )
    (output / 'analysis_info.csv').write_text(f'analysis_type\n{method}\n')
    app = FastAPI()
    app.include_router(router)
    payload = dict(workspace=str(tmp_path), method=method, fc_input='2', pval_input='0.05')
    return TestClient(app), payload, merged


@pytest.mark.skipif(shutil.which('Rscript') is None, reason='Rscript required')
@pytest.mark.parametrize('options,suffix,expected', [
    ({}, '', ['mi1', 'mi5']),
    ({'pvalue_column': 'pvalue'}, '_pvalue', ['mi1', 'mi2', 'mi3', 'mi5']),
    ({'pvalue_column': 'pvalue', 'direction': 'up'}, '_pvalue_up', ['mi1', 'mi2', 'mi3']),
])
def test_filtering_and_result_registry(analysis, options, suffix, expected):
    client, payload, _ = analysis
    response = client.post('/deg-miRNA/', json=dict(payload, **options))
    assert response.status_code == 200, response.text
    combo = 'FC2_p0.05' + suffix
    with zipfile.ZipFile(io.BytesIO(response.content)) as archive:
        name = f"{payload['method']}/deg-miRNA/{combo}/filtered_miRNA_list.csv"
        rows = list(csv.DictReader(io.StringIO(archive.read(name).decode())))
        assert [row['miRNA'] for row in rows] == expected
        column = options.get('pvalue_column', 'padj')
        background_name = f"{payload['method']}/deg-miRNA/background_{column}.csv"
        background = list(csv.DictReader(io.StringIO(archive.read(background_name).decode())))
        expected_background = ['mi1', 'mi2', 'mi4', 'mi5'] if column == 'padj' else ['mi1', 'mi2', 'mi3', 'mi4', 'mi5']
        assert [row['miRNA'] for row in background] == expected_background
        registry = list(csv.DictReader(io.StringIO(archive.read('analysis_info.csv').decode())))
        assert any(row.get('mirna_filter') == combo for row in registry)


@pytest.mark.skipif(shutil.which('Rscript') is None, reason='Rscript required')
def test_missing_selected_column_is_reported(analysis):
    client, payload, merged = analysis
    merged.write_text('miRNA,log2FoldChange,padj\nmi1,2,0.01\n')
    response = client.post('/deg-miRNA/', json=dict(payload, pvalue_column='pvalue'))
    assert response.status_code == 500
    assert "Required column 'pvalue' is missing" in response.json()['detail']


def test_invalid_column_is_rejected(analysis):
    client, payload, _ = analysis
    response = client.post('/deg-miRNA/', json=dict(payload, pvalue_column='other'))
    assert response.status_code == 422


@pytest.mark.skipif(shutil.which('Rscript') is None, reason='Rscript required')
@pytest.mark.parametrize('column', ['padj', 'pvalue'])
@pytest.mark.parametrize('direction', ['all', 'up', 'down'])
def test_mrna_and_mirna_select_identical_rows(analysis, column, direction):
    _, payload, merged = analysis
    root = Path(__file__).resolve().parents[1]
    tables = []
    suffix = ('_pvalue' if column == 'pvalue' else '') + ('_' + direction if direction != 'all' else '')
    combo = 'FC2_p0.05' + suffix
    for script, folder, filename in [
        ('run_deg.R', 'deg', 'filtered_gene_list.csv'),
        ('run_deg_miRNA.R', 'deg-miRNA', 'filtered_miRNA_list.csv'),
    ]:
        result = subprocess.run([
            'Rscript', str(root / 'rcode' / script), payload['workspace'],
            payload['method'], '2', '0.05', direction, column,
        ], capture_output=True, text=True)
        assert result.returncode == 0, result.stderr
        with (merged.parent / folder / combo / filename).open() as handle:
            tables.append(list(csv.DictReader(handle)))
        with (merged.parent / folder / f'background_{column}.csv').open() as handle:
            background = list(csv.DictReader(handle))
        expected_background = ['mi1', 'mi2', 'mi4', 'mi5'] if column == 'padj' else ['mi1', 'mi2', 'mi3', 'mi4', 'mi5']
        assert [row['miRNA'] for row in background] == expected_background
    assert tables[0] == tables[1]
