import importlib.util
import json
from pathlib import Path
import sys
import time

import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

spec = importlib.util.spec_from_file_location('functional_api', Path(__file__).resolve().parents[1] / 'routes/microbiome/fastapi_microbiome_functional.py')
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
app = FastAPI()
app.include_router(module.router)
client = TestClient(app)
COUNTS = b'ASV_ID,s1,s2\na,10,20\nb,3,4\n'
FASTA = b'>a\nAC-G.T\n>b description\nATGC\n>extra\nAAAA\n'


def files(counts=COUNTS, fasta=FASTA):
    return {'counts': ('counts.csv', counts), 'fasta': ('sequences.fasta', fasta)}


def test_alignment_requires_explicit_gap_removal():
    with pytest.raises(ValueError):
        module.prepare_inputs(COUNTS, FASTA)
    counts, fasta, report = module.prepare_inputs(COUNTS, FASTA, True)
    assert fasta == '>a\nACGT\n>b\nATGC\n'
    assert report['removed_gaps'] == 2
    assert report['extra_fasta_asvs'] == 1
    assert counts.loc['a', 's1'] == 10


@pytest.mark.parametrize('header', ['', 'ASV_ID'])
@pytest.mark.parametrize('bom', [b'', b'\xef\xbb\xbf'])
def test_count_table_id_header_may_be_blank(header, bom):
    counts = bom + f'{header},s1,s2\n001,10,20\n002,3,4\n'.encode()
    fasta = b'>001\nACGT\n>002\nATGC\n'
    table, sequences, report = module.prepare_inputs(counts, fasta)
    assert table.index.tolist() == ['001', '002']
    assert table.loc['001', 's1'] == 10
    assert sequences == fasta.decode()
    response = client.post('/microbiome-functional/validate', files=files(counts, fasta))
    assert response.status_code == 200, response.text
    assert response.json() == report


@pytest.mark.parametrize('counts,fasta', [
    (b'ASV_ID,s1\na,0.3\n', b'>a\nACGT\n'),
    (b'ASV_ID,s1\na,-1\n', b'>a\nACGT\n'),
    (b'ASV_ID,s1\na,NaN\n', b'>a\nACGT\n'),
    (b'ASV_ID,s1,s1\na,1,2\n', b'>a\nACGT\n'),
    (COUNTS, b'>a\nACGT\n'),
    (COUNTS, b'>a\nACGT\n>a\nACGT\n'),
])
def test_invalid_input_rejected(counts, fasta):
    response = client.post('/microbiome-functional/validate', files=files(counts, fasta))
    assert response.status_code == 400


def test_missing_runtime(monkeypatch, tmp_path):
    monkeypatch.setattr(module.shutil, 'which', lambda x: None)
    assert client.get('/microbiome-functional/health').json()['available'] is False
    response = client.post('/microbiome-functional/', files=files(), data={'workspace': str(tmp_path)})
    assert response.status_code == 503


@pytest.mark.parametrize('counts', [COUNTS, COUNTS.replace(b'ASV_ID,', b',', 1)])
def test_job_end_to_end_with_stub_pipeline(monkeypatch, tmp_path, counts):
    executable = tmp_path / 'pipeline.py'
    executable.write_text('''#!'''+sys.executable+'''
import sys, pathlib, gzip
if '--version' in sys.argv:
 print('PICRUSt2 test stub'); sys.exit(0)
out = pathlib.Path(sys.argv[sys.argv.index('-o') + 1])
for name, body in [('pathways_out/path_abun_unstrat.tsv.gz', 'pathway\\ts1\\ts2\\nPWY-1\\t10\\t20\\n'), ('EC_metagenome_out/weighted_nsti.tsv.gz', 'sample\\tweighted_nsti\\ns1\\t0.1\\ns2\\t0.2\\n')]:
 p=out/name; p.parent.mkdir(parents=True, exist_ok=True)
 with gzip.open(p, 'wt') as f: f.write(body)
print('done')
''')
    executable.chmod(0o755)
    monkeypatch.setattr(module.shutil, 'which', lambda x: str(executable))
    response = client.post('/microbiome-functional/', files=files(counts=counts), data={'workspace': str(tmp_path), 'strip_gaps': 'true'})
    assert response.status_code == 202, response.text
    job_id = response.json()['job_id']
    for _ in range(100):
        state = client.get('/microbiome-functional/' + job_id, params={'workspace': str(tmp_path)}).json()
        if state['status'] in {'completed', 'failed'}:
            break
        time.sleep(.03)
    assert state['status'] == 'completed', state
    assert 'PICRUSt2 test stub' in state['version']
    assert state['validation']['removed_gaps'] == 2
    result = client.get('/microbiome-functional/' + job_id + '/results', params={'workspace': str(tmp_path)})
    assert result.status_code == 200
    assert set(result.json()['file_contents']) == {'pathways', 'nsti'}


def test_pipeline_failure_is_reported(monkeypatch, tmp_path):
    executable = tmp_path / 'fail'
    executable.write_text('#!/bin/sh\necho bad input\nexit 1\n')
    executable.chmod(0o755)
    job_dir = tmp_path / 'job'
    job_dir.mkdir()
    module.execute_job(job_dir, str(executable), 1, 2.0, {})
    state = json.loads((job_dir / 'status.json').read_text())
    assert state['status'] == 'failed'
    assert 'bad input' in (job_dir / 'run.log').read_text()


GROUP_PATHWAYS = b'pathway,s1,s2,s3,s4,orphan,description\nP1,10.5,20.1,40.4,50.2,1,Example\nP2,20,10,5,4,2,Other\n'
GROUP_METADATA = b'SampleID,treatment\ns4,B\ns2,A\ns3,B\ns1,A\n'


def group_request(pathways=GROUP_PATHWAYS, metadata=GROUP_METADATA, **settings):
    return client.post('/microbiome-functional/group-analysis',
        files={'pathways': ('pathways.csv', pathways), 'metadata': ('metadata.csv', metadata)},
        data={'group_col': 'treatment', 'reference': 'A', 'comparison': 'B', **settings})


def test_group_analysis_aligns_samples_without_pooling(monkeypatch):
    def run(command, **kwargs):
        from types import SimpleNamespace
        import pandas as pd
        destination = Path(command[-1])
        values = pd.read_csv(destination / 'pathways.csv', index_col='pathway')
        metadata = pd.read_csv(destination / 'metadata.csv')
        assert values.columns.tolist() == ['s1', 's2', 's3', 's4', 'description']
        assert values.loc['P1', 's1'] == 10.5
        assert metadata.SampleID.tolist() == ['s1', 's2', 's3', 's4']
        assert metadata.Group.tolist() == ['A', 'A', 'B', 'B']
        settings = json.loads((destination / 'settings.json').read_text())
        assert settings['samples'] == 4
        assert settings['excluded_samples'] == 1
        (destination / 'differential_pathways.csv').write_text('feature,p_adjust\nP1,0.5\n')
        return SimpleNamespace(returncode=0, stdout='done', stderr='')
    monkeypatch.setattr(module.subprocess, 'run', run)
    response = group_request()
    assert response.status_code == 200, response.text
    assert 'differential_pathways.csv' in response.json()['file_contents']
    assert response.json()['settings']['group_sizes'] == {'A': 2, 'B': 2}


@pytest.mark.parametrize('settings', [{'comparison': 'A'}, {'fdr': 0}, {'top_n': 51}, {'group_col': 'missing'}])
def test_group_analysis_rejects_invalid_settings(settings):
    assert group_request(**settings).status_code == 400


def test_group_analysis_requires_replicates_and_unique_sample_ids():
    assert group_request(metadata=b'SampleID,treatment\ns1,A\ns2,A\ns3,B\n').status_code == 400
    assert group_request(metadata=GROUP_METADATA.replace(b's4,B', b's3,B')).status_code == 400
