"""Verify microbiome API requests and saved results share the analysis folder."""
import base64
import io
from pathlib import Path
import sys
from types import SimpleNamespace

from PIL import Image
import pytest
import requests
from streamlit.testing.v1 import AppTest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


@pytest.mark.parametrize('page,output,files', [
    ('2_qc.py', 'asv/QC', {'sample_read_count': 'plot.png'}),
    ('3_filtering.py', 'asv', None),
    ('4_normalization.py', 'asv/normalization', {'relative': 'result.csv'}),
    ('5_alpha_diversity.py', 'asv/alpha_diversity', {
        'alpha_diversity_plot': 'plot.png', 'alpha_diversity_csv': 'result.csv',
        'alpha_diversity_global_stats': 'global.csv', 'alpha_diversity_pairwise_stats': 'pairwise.csv',
    }),
    ('6_beta_diversity.py', 'asv/beta_diversity', {
        'beta_pcoa_plot': 'plot.png', 'beta_pcoa_csv': 'result.csv',
        'beta_global_stats': 'global.csv', 'beta_pairwise_stats': 'pairwise.csv',
    }),
    ('7_taxonomy_composition.py', 'taxonomy/composition', {'sample_plot': 'plot.png', 'sample_csv': 'result.csv'}),
])
def test_analysis_requests_and_results_use_microbiome_folder(tmp_path, monkeypatch, page, output, files):
    monkeypatch.setitem(sys.modules, 'src.common.common', SimpleNamespace(page_setup=lambda: None))
    workspace = tmp_path / 'microbiome'
    (workspace / 'metadata').mkdir(parents=True)
    (workspace / 'metadata/groups.csv').write_text('SampleID,Group\ns1,A\ns2,B\n')
    (workspace / 'asv').mkdir()
    (workspace / 'asv/counts.csv').write_text('ASV,s1,s2\na,10,20\n')
    # Other workflows and legacy root files must not be used or overwritten.
    (tmp_path / 'asv').mkdir()
    sentinel = tmp_path / 'asv/counts.csv'
    sentinel.write_text('legacy data')
    image = io.BytesIO()
    Image.new('RGB', (1, 1)).save(image, format='PNG')
    csv = b'feature,value\na,10\n'
    calls = []

    def post(url, json):
        calls.append(json)
        result = {'message': 'ok'}
        if files is None:
            result.update(filename='filtered_counts.csv', file_content=base64.b64encode(csv).decode())
        else:
            result.update(files=files, file_contents={
                key: base64.b64encode(image.getvalue() if name.endswith('.png') else csv).decode()
                for key, name in files.items()
            })
        return SimpleNamespace(status_code=200, json=lambda: result)

    monkeypatch.setattr(requests, 'post', post)
    app = AppTest.from_file(str(ROOT / 'content/rcode/microbiome' / page), default_timeout=20)
    app.session_state['workspace'] = tmp_path
    app.session_state['workspace_analysis'] = workspace
    app.run()
    assert not app.exception
    app.button[0].click().run()
    assert not app.exception
    assert not app.error
    assert len(calls) == 1
    assert calls[0]['workspace'] == str(workspace)
    names = files.values() if files else ['filtered_counts.csv']
    for name in names:
        assert (workspace / output / name).is_file()
        assert not (tmp_path / output / name).exists()
    assert sentinel.read_text() == 'legacy data'
