import base64
import importlib.util
import io
import json
from pathlib import Path

from fastapi import FastAPI
from fastapi.testclient import TestClient
import numpy as np
import pandas as pd
import pytest
from scipy.stats import spearmanr

spec = importlib.util.spec_from_file_location('association_api', Path(__file__).resolve().parents[1] / 'routes/microbiome/fastapi_microbiome_association.py')
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
app = FastAPI(); app.include_router(module.router)
client = TestClient(app)
SAMPLES = [f'{i:03d}' for i in range(1, 9)]
ABUNDANCE = pd.DataFrame([[1,2,3,4,5,6,7,8], [19,18,17,16,15,14,13,12]], index=['a','b'], columns=SAMPLES).to_csv(index_label='ASV').encode()
META = pd.DataFrame({'SampleID': SAMPLES, 'BMI': [20,21,22,23,24,25,26,27], 'Age': [31,26,28,35,42,37,45,None]}).iloc[::-1].to_csv(index=False).encode()
TAX = b'Feature ID,Taxon\na,k__Bacteria;p__P;c__C;o__O;f__F;g__Alpha\nb,k__Bacteria;p__P;c__C;o__O;f__F;g__Beta\n'


def request(abundance=ABUNDANCE, metadata=META, **overrides):
    config = {'source':'Taxonomy','method':'Spearman','rank':'Genus','targets':['BMI','Age'],'min_prevalence':0, **overrides}
    return client.post('/microbiome-association/', files={'abundance':('asv.csv',abundance),'metadata':('meta.csv',metadata),'taxonomy':('tax.csv',TAX)}, data={'config':json.dumps(config)})


def test_sample_alignment_effects_global_fdr_and_missingness():
    response=request()
    assert response.status_code == 200, response.text
    result=response.json()
    assert result['settings']['valid_tests']==4
    assert result['settings']['per_variable'][1]['included_samples']==7
    blobs={k:base64.b64decode(v) for k,v in result['file_contents'].items()}
    results=pd.read_csv(io.BytesIO(blobs['associations.csv']))
    assert results[(results.feature=='Alpha') & (results.variable=='BMI')].effect.iloc[0] == 1
    assert results[(results.feature=='Beta') & (results.variable=='BMI')].effect.iloc[0] == -1
    metadata=pd.read_csv(io.BytesIO(blobs['aligned_metadata.csv']),dtype=str)
    assert metadata.SampleID.tolist()==SAMPLES
    sorted_p=np.sort(results.p_value.to_numpy())
    expected=np.minimum.accumulate((sorted_p*4/np.arange(1,5))[::-1])[::-1]
    np.testing.assert_allclose(results.sort_values('p_value').q_value,expected)


@pytest.mark.parametrize('options',[{'targets':[]},{'targets':['unknown']},{'targets':['BMI'],'covariates':['BMI']},{'method':'Spearman','covariates':['Age']},{'fdr':0},{'min_prevalence':2}])
def test_invalid_settings(options):
    assert request(**options).status_code==400


def test_rejects_invalid_numeric_and_duplicate_samples():
    assert request(metadata=META.replace(b'20',b'not-a-number',1)).status_code==400
    assert request(metadata=META.replace(b'008',b'007')).status_code==400


def test_pathway_input_and_constant_features():
    data=b'pathway,001,002,003,004,005,006,007,008,description\nP1,5,5,5,5,5,5,5,5,First\nP2,5,5,5,5,5,5,5,5,Second\n'
    response=request(abundance=data,source='Pathways',targets=['BMI'])
    assert response.status_code==200, response.text
    assert response.json()['settings']['valid_tests']==0
    assert response.json()['settings']['significant_associations']==0
