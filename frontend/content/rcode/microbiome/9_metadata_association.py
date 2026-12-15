import base64
import hashlib
import io
import json
import os
from pathlib import Path
import zipfile

import numpy as np
import pandas as pd
import plotly.express as px
import requests
import streamlit as st

from src.common.common import page_setup

page_setup()
st.markdown('## Microbiome–Metadata Association')
st.caption('미생물·기능 경로 풍부도와 수치형 메타데이터의 연관성을 분석합니다. 연관성은 인과관계나 실제 대사활성을 의미하지 않습니다.')
workspace = Path(st.session_state.workspace_analysis)
out = workspace / 'metadata_association'
api = os.getenv('FASTAPI_MICROBIOME_ASSOCIATION', 'http://design-pathway-backend:8000/api/microbiome-association/').rstrip('/') + '/'
configure, run, result_tab, download = st.tabs(['Configure', 'Run', 'Result', 'Download'])
ready = False
fingerprint = None
payload = None
input_files = None
with configure:
    source = st.radio('분석 대상', ['Taxonomy', 'Pathways'], format_func=lambda x: '미생물 풍부도' if x == 'Taxonomy' else '기능 경로 풍부도', horizontal=True)
    metadata_files = sorted((workspace / 'metadata').glob('*.csv'))
    if source == 'Taxonomy':
        abundance_files = sorted((workspace / 'asv').glob('*.csv')) + sorted((workspace / 'asv/normalization').glob('rel_*.csv'))
        taxonomy_files = sorted((workspace / 'taxonomy').glob('*.csv'))
    else:
        abundance_files = [workspace / 'functional_prediction/pathways.csv'] if (workspace / 'functional_prediction/pathways.csv').is_file() else []
        taxonomy_files = []
    if not metadata_files or not abundance_files or (source == 'Taxonomy' and not taxonomy_files):
        st.info('Metadata와 ASV·taxonomy 파일을 먼저 업로드해주세요. 기능 경로를 분석하려면 Functional Prediction의 샘플별 결과를 먼저 저장하세요.')
    else:
        abundance_path = st.selectbox('Abundance file', abundance_files, format_func=lambda p: p.name)
        taxonomy_path = st.selectbox('Taxonomy file', taxonomy_files, format_func=lambda p: p.name) if source == 'Taxonomy' else None
        rank = st.selectbox('Taxonomy rank', ['Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species'], index=5) if source == 'Taxonomy' else None
        metadata_path = st.selectbox('Metadata file', metadata_files, format_func=lambda p: p.name)
        try:
            meta = pd.read_csv(metadata_path, dtype=str)
            if 'SampleID' not in meta:
                meta = meta.rename(columns={meta.columns[0]: 'SampleID'})
            if meta.SampleID.isna().any() or meta.SampleID.duplicated().any():
                raise ValueError('Metadata의 SampleID는 비어 있지 않고 고유해야 합니다.')
            columns = [c for c in meta if c != 'SampleID']
            numeric = []
            for column in columns:
                observed = meta[column].replace(r'^\s*$', np.nan, regex=True).dropna()
                converted = pd.to_numeric(observed, errors='coerce')
                if len(converted) and converted.notna().all() and np.isfinite(converted).all() and converted.nunique() >= 3:
                    numeric.append(column)
            targets = st.multiselect('분석할 수치형 메타데이터', numeric, default=numeric[:1], help='예: 나이, BMI, 체중, 혈액지표. 범주형 그룹 비교는 Taxonomy Composition에서 실행할 수 있습니다.')
            if not numeric:
                st.warning('숫자로 변환 가능한 값이 3종류 이상인 메타데이터 열이 없습니다.')
            method = st.selectbox('분석 방법', ['Spearman', 'MaAsLin2'], help='Spearman: 순위 상관분석. MaAsLin2: 로그 변환한 풍부도의 선형모형, 공변수 보정 가능.')
            covariates = []
            categorical = []
            if method == 'MaAsLin2':
                covariates = st.multiselect('보정할 공변수 (선택)', [c for c in columns if c not in targets])
                default_categorical = [c for c in covariates if pd.to_numeric(meta[c].dropna(), errors='coerce').isna().any()]
                categorical = st.multiselect('공변수 중 범주형으로 처리할 열', covariates, default=default_categorical)
                st.caption('분석 변수마다 선택한 공변수를 보정한 별도 모형을 적합합니다. 수치형 변수는 표준화하며, 반복측정 보정은 적용하지 않습니다.')
            else:
                st.caption('샘플별 상대 풍부도에 대한 Spearman ρ와 근사 p값을 계산합니다. 공변수·반복측정 보정은 적용하지 않습니다.')
            prevalence = st.slider('Minimum prevalence (%)', 0, 100, 10) / 100
            min_abundance = st.number_input('Minimum mean relative abundance (%)', min_value=0.0, max_value=100.0, value=0.0, step=0.01) / 100
            fdr = st.number_input('FDR threshold (BH)', min_value=0.001, max_value=1.0, value=0.05, step=0.01)
            st.caption('전체 유효 feature × 분석 변수 검정에 BH FDR을 적용합니다. 샘플 ID를 정렬하여 연결하고, 변수별 결측 샘플은 제외해 보고합니다.')
            payload = {'source': source, 'rank': rank, 'targets': targets, 'method': method, 'covariates': covariates,
                       'categorical_covariates': categorical, 'min_prevalence': prevalence, 'min_abundance': min_abundance, 'fdr': fdr}
            input_files = {'abundance': (abundance_path.name, abundance_path.read_bytes(), 'text/csv'),
                           'metadata': (metadata_path.name, metadata_path.read_bytes(), 'text/csv')}
            if taxonomy_path:
                input_files['taxonomy'] = (taxonomy_path.name, taxonomy_path.read_bytes(), 'text/csv')
            fingerprint = hashlib.sha256(json.dumps(payload, sort_keys=True).encode() + b''.join(v[1] for v in input_files.values())).hexdigest()
            ready = bool(targets)
        except (ValueError, OSError, IndexError) as exc:
            st.error(str(exc))
with run:
    if payload:
        st.write(f"{payload['source']} · {payload['method']} · {', '.join(payload['targets']) or '변수를 선택해주세요'}")
        if payload['covariates']:
            st.write('보정 변수: ' + ', '.join(payload['covariates']))
    if st.button('미생물–메타데이터 연관분석 실행', disabled=not ready):
        try:
            with st.spinner('샘플 정렬 및 연관분석 중...'):
                response = requests.post(api, files=input_files, data={'config': json.dumps(payload)}, timeout=1900)
                response.raise_for_status()
                result = response.json()
                result['fingerprint'] = fingerprint
                out.mkdir(parents=True, exist_ok=True)
                (out / 'result.json').write_text(json.dumps(result, ensure_ascii=False))
            st.success('분석이 완료되었습니다. Result와 Download에서 확인하세요.')
        except (requests.RequestException, ValueError, OSError) as exc:
            st.error(f'분석 실패: {exc.response.text if isinstance(exc, requests.HTTPError) and exc.response is not None else exc}')
result = None
if (out / 'result.json').is_file():
    try:
        candidate = json.loads((out / 'result.json').read_text())
        if candidate.get('fingerprint') == fingerprint:
            result = candidate
    except (ValueError, OSError) as exc:
        st.error(f'저장된 결과를 읽을 수 없습니다: {exc}')
charts = {}
with result_tab:
    if result is None:
        st.info('Configure에서 설정한 뒤 Run에서 분석을 실행해주세요. 입력 또는 설정이 변경되면 다시 실행해야 합니다.')
    else:
        settings = result['settings']
        blobs = {k: base64.b64decode(v) for k, v in result['file_contents'].items()}
        associations = pd.read_csv(io.BytesIO(blobs['associations.csv']), dtype={'feature': str, 'variable': str})
        metrics = st.columns(3)
        metrics[0].metric('Matched samples', settings['matched_samples'])
        metrics[1].metric('Valid tests', settings['valid_tests'])
        metrics[2].metric('Significant associations', settings['significant_associations'])
        st.dataframe(pd.DataFrame(settings['per_variable']), use_container_width=True)
        st.caption(f"Abundance ID 미일치 {settings['unmatched_abundance_samples']}개 · Metadata ID 미일치 {settings['unmatched_metadata_samples']}개 · Taxonomy ID 미일치 {settings['unmatched_taxonomy_features']}개")
        significant_only = st.checkbox('FDR 기준을 통과한 연관성만 표시', value=True)
        displayed = associations[associations.q_value < settings['fdr']] if significant_only else associations
        top_n = st.slider('히트맵에 표시할 feature 수', 5, 50, 20)
        if displayed.empty:
            st.info('현재 표시 조건에 해당하는 연관성이 없습니다. 전체 결과는 체크를 해제하거나 Download에서 확인하세요.')
        else:
            features = displayed.groupby('feature').q_value.min().nsmallest(top_n).index
            heat = displayed[displayed.feature.isin(features)].pivot(index='feature', columns='variable', values='effect')
            units = 'Spearman ρ' if settings['method'] == 'Spearman' else 'MaAsLin2 coefficient'
            fig = px.imshow(heat, aspect='auto', color_continuous_scale='RdBu_r', color_continuous_midpoint=0,
                            zmin=-1 if settings['method'] == 'Spearman' else None, zmax=1 if settings['method'] == 'Spearman' else None,
                            labels={'color': units})
            st.plotly_chart(fig, use_container_width=True)
            charts['association_heatmap.html'] = fig.to_html(include_plotlyjs=True).encode()
        st.dataframe(displayed, use_container_width=True)
        st.markdown('#### 개별 연관성 확인')
        tested = associations.dropna(subset=['effect'])
        if not tested.empty:
            variable = st.selectbox('Metadata variable', list(tested.variable.unique()))
            feature = st.selectbox('Feature', list(tested[tested.variable == variable].feature), format_func=lambda x: str(x))
            relative = pd.read_csv(io.BytesIO(blobs['feature_relative_abundance.csv']), index_col='feature', dtype={'feature': str})
            meta = pd.read_csv(io.BytesIO(blobs['aligned_metadata.csv']), dtype=str).set_index('SampleID')
            covariates = settings.get('covariates', [])
            covariates = [covariates] if isinstance(covariates, str) else covariates
            model_meta = meta.dropna(subset=[variable] + covariates)
            points = pd.DataFrame({'_abundance': relative.loc[feature] * 100}).join(pd.to_numeric(model_meta[variable]).rename('_metadata'), how='inner').dropna()
            points = points.rename_axis('SampleID').reset_index()
            row = tested[(tested.variable == variable) & (tested.feature == feature)].iloc[0]
            st.write(f"Effect: {row.effect:.3g} · p: {row.p_value:.3g} · q: {row.q_value:.3g} · n: {int(row.n)}")
            fig = px.scatter(points, x='_metadata', y='_abundance', hover_data=['SampleID'], title=feature,
                             labels={'_metadata': variable, '_abundance': 'Relative abundance (%)'})
            st.plotly_chart(fig, use_container_width=True)
            charts['selected_association_scatter.html'] = fig.to_html(include_plotlyjs=True).encode()
            if settings['method'] == 'MaAsLin2':
                st.caption('산점도는 보정 전 상대 풍부도입니다. 효과크기와 p/q값은 공변수를 포함한 MaAsLin2 모형의 결과이며, 수치형 분석 변수 1 표준편차 증가에 대한 계수입니다.')
        with st.expander('실행 설정 및 분석 정보'):
            st.json(settings)
with download:
    if result is None:
        st.info('현재 설정으로 완료된 분석 결과가 없습니다.')
    else:
        downloads = {k: base64.b64decode(v) for k, v in result['file_contents'].items()}
        downloads.update(charts)
        archive = io.BytesIO()
        with zipfile.ZipFile(archive, 'w', zipfile.ZIP_DEFLATED) as zipped:
            for name, content in downloads.items():
                zipped.writestr(name, content)
        st.download_button('연관분석 전체 ZIP', archive.getvalue(), 'microbiome_metadata_association.zip', mime='application/zip')
        for name, content in downloads.items():
            st.download_button(name, content, file_name=name, key='association_download_' + name)
