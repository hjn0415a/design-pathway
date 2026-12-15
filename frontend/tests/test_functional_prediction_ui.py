import base64
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest
import requests
from streamlit.testing.v1 import AppTest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


@pytest.fixture
def page(tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, 'src.common.common', SimpleNamespace(page_setup=lambda: None))
    test = AppTest.from_file(str(ROOT / 'content/rcode/microbiome/8_functional_prediction.py'), default_timeout=20)
    test.session_state['workspace'] = tmp_path
    workspace = tmp_path / 'microbiome'
    workspace.mkdir()
    test.session_state['workspace_analysis'] = workspace
    return test, workspace


def test_empty_workspace_and_existing_result_mode(page):
    test, _ = page
    test.run()
    assert not test.exception
    test.radio[0].set_value('기존 PICRUSt2 결과 불러오기').run()
    assert not test.exception
    assert any(button.label == '결과 저장 및 불러오기' and button.disabled for button in test.button)


def test_saved_results_and_group_analysis(page, monkeypatch):
    test, workspace = page
    output = workspace / 'functional_prediction'
    output.mkdir()
    (output / 'pathways.csv').write_text('pathway,s1,s2,s3,s4,description\nP1,10,20,30,40,Example\nP2,40,30,20,10,Other\n')
    metadata = workspace / 'metadata'
    metadata.mkdir()
    (metadata / 'groups.csv').write_text('SampleID,Group\ns4,B\ns2,A\ns3,B\ns1,A\n')
    calls = []

    def post(url, files, data, timeout):
        calls.append((url, files, data))
        blobs = {
            'group_mean_relative_abundance.csv': b'pathway,description,A,B\nP1,Example,30,70\nP2,Other,70,30\n',
            'differential_pathways.csv': b'feature,p_adjust\nP1,0.5\nP2,0.8\n',
        }
        result = {'settings': dict(data, samples=4, tested_pathways=2, significant_pathways=0, ggpicrust2_version='2.6.0'),
                  'file_contents': {name: base64.b64encode(body).decode() for name, body in blobs.items()}}
        return SimpleNamespace(raise_for_status=lambda: None, json=lambda: result)

    monkeypatch.setattr(requests, 'post', post)
    test.run()
    assert not test.exception
    assert not calls
    next(button for button in test.button if button.label == '그룹별 경로 분석 실행').click().run()
    assert not test.exception
    assert len(calls) == 1
    assert calls[0][0].endswith('/api/microbiome-functional/group-analysis')
    assert calls[0][2]['reference'] == 'A'
    assert calls[0][2]['comparison'] == 'B'
    assert (output / 'group_result.json').is_file()
    assert any(metric.label == 'Tested pathways' and metric.value == '2' for metric in test.metric)


def test_metadata_association_input_modes(page):
    test, workspace = page
    test = AppTest.from_file(str(ROOT / 'content/rcode/microbiome/9_metadata_association.py'), default_timeout=20)
    test.session_state['workspace'] = workspace.parent
    test.session_state['workspace_analysis'] = workspace
    test.run()
    assert not test.exception
    assert test.button[0].disabled
    (workspace / 'functional_prediction').mkdir()
    (workspace / 'functional_prediction/pathways.csv').write_text('pathway,s1,s2,s3,s4,s5\nP1,1,2,3,4,5\nP2,5,4,3,2,1\n')
    (workspace / 'metadata').mkdir()
    (workspace / 'metadata/meta.csv').write_text('SampleID,Age,Batch\ns1,20,A\ns2,30,B\ns3,40,A\ns4,50,B\ns5,60,A\n')
    test.radio[0].set_value('Pathways').run()
    assert not test.exception
    assert not test.button[0].disabled
    next(select for select in test.selectbox if select.label == '분석 방법').select('MaAsLin2').run()
    assert not test.exception
    assert any(select.label == '보정할 공변수 (선택)' for select in test.multiselect)
