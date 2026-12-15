import base64
import json
import hashlib
import io
import zipfile
import os
import requests

from pathlib import Path
from urllib.parse import quote

import numpy as np
import pandas as pd
import plotly.express as px
import streamlit as st

from src.common.common import page_setup
from src.microbiome.functional import parse_pathways, read_table, relative_abundance

page_setup()
st.markdown('## Functional Prediction · MetaCyc')
st.caption('16S / PICRUSt2 기반 대사 기능 예측 · 실제 유전자 발현이나 대사 활성의 측정값이 아닙니다.')
output_dir = Path(st.session_state.workspace_analysis, 'functional_prediction')
FUNCTIONAL_API = os.getenv('FASTAPI_MICROBIOME_FUNCTIONAL', 'http://design-pathway-backend:8000/api/microbiome-functional/').rstrip('/') + '/'
job_file = output_dir / 'active_job.json'
saved = output_dir / 'pathways.csv'

@st.fragment(run_every=10)
def job_status():
    if not job_file.is_file():
        return
    job = json.loads(job_file.read_text())
    try:
        response = requests.get(FUNCTIONAL_API + job['job_id'], params={'workspace': str(st.session_state.workspace_analysis)}, timeout=20)
        response.raise_for_status()
        state = response.json()
        st.write(f"PICRUSt2 상태: **{state['status']}**")
        with st.expander('입력 검증 및 실행 정보'):
            st.json({k: v for k, v in state.items() if k != 'log'})
        with st.expander('실행 로그'):
            st.code(state.get('log', '로그 준비 중...'), language='text')
        if state['status'] == 'failed':
            st.error(state.get('error', '분석 실패'))
        if state['status'] == 'completed' and st.button('완료 결과 불러오기', key='load_picrust_results'):
            result_response = requests.get(FUNCTIONAL_API + job['job_id'] + '/results', params={'workspace': str(st.session_state.workspace_analysis)}, timeout=120)
            result_response.raise_for_status()
            result = result_response.json()
            pathway_content = base64.b64decode(result['file_contents']['pathways'])
            values, descriptions = parse_pathways(pathway_content, result['files']['pathways'])
            relative_abundance(values)
            nsti = read_table(base64.b64decode(result['file_contents']['nsti']), result['files']['nsti'])
            nsti.columns = ['SampleID', 'Weighted NSTI']
            values.assign(description=descriptions).to_csv(output_dir / 'pathways.csv', index_label='pathway')
            nsti.to_csv(output_dir / 'nsti.csv', index=False)
            (output_dir / 'provenance.json').write_text(json.dumps(result['provenance'], ensure_ascii=False, indent=2))
            st.rerun(scope='app')
    except (requests.RequestException, ValueError, OSError) as exc:
        st.error(f'작업 조회/결과 저장 실패: {exc}')


def load_saved():
    if not saved.is_file():
        return None
    try:
        values, descriptions = parse_pathways(saved.read_bytes(), saved.name)
        return values, descriptions, relative_abundance(values)
    except (ValueError, OSError) as exc:
        st.error(f'저장된 결과를 확인해주세요: {exc}')
        return None


def zip_contents(contents):
    archive = io.BytesIO()
    with zipfile.ZipFile(archive, 'w', zipfile.ZIP_DEFLATED) as target:
        for name, content in contents.items():
            target.writestr(name, content)
    return archive.getvalue()


sample_tab, group_tab = st.tabs(['샘플별 · Sample', '그룹별 · Group'])
with sample_tab:
    sample_config, sample_run, sample_result, sample_download = st.tabs(['Configure', 'Run', 'Result', 'Download'])
    with sample_config:
        source = st.radio('샘플별 결과 입력 방법', ['FASTA로 PICRUSt2 실행', '기존 PICRUSt2 결과 불러오기'], horizontal=True)
        count_data, fasta_upload, upload, nsti_upload = None, None, None, None
        if source == 'FASTA로 PICRUSt2 실행':
            st.markdown('정규화하지 않은 **ASV count CSV**와 ID가 일치하는 **대표 서열 FASTA**를 사용합니다.')
            count_files = sorted(Path(st.session_state.workspace_analysis, 'asv').glob('*.csv'))
            count_source = st.radio('ASV count 입력', ['기존 업로드 파일', '새 CSV 업로드'], horizontal=True)
            count_data = None
            count_name = 'asv_counts.csv'
            if count_source == '기존 업로드 파일':
                if count_files:
                    count_path = st.selectbox('ASV count file', count_files, format_func=lambda p: p.name)
                    count_data, count_name = count_path.read_bytes(), count_path.name
                else:
                    st.info('기존 ASV count 파일이 없습니다. 새 CSV를 업로드해주세요.')
            else:
                count_upload = st.file_uploader('Raw ASV count CSV', type=['csv'], key='picrust_count')
                if count_upload:
                    count_data, count_name = count_upload.getvalue(), count_upload.name
            fasta_upload = st.file_uploader('ASV representative sequences FASTA', type=['fasta', 'fa', 'fna'], key='picrust_fasta')
            strip_gaps = st.checkbox('정렬 FASTA의 gap(-, .) 제거', value=False)
            if strip_gaps:
                st.caption('정렬 산출물에서 gap을 제거합니다. 정렬 중 누락된 염기는 복원되지 않으므로 원본 대표 서열을 우선 사용하세요.')
            threads = st.number_input('CPU threads', min_value=1, max_value=4, value=2)
            max_nsti = st.number_input('Maximum NSTI', min_value=0.01, max_value=10.0, value=2.0)
            ready = count_data is not None and fasta_upload is not None
        else:
            st.markdown('`pathways_out/path_abun_unstrat.tsv.gz` 또는 description이 추가된 TSV/CSV를 업로드하세요. 첫 열은 MetaCyc 경로 ID, 나머지 열은 샘플별 abundance입니다.')
            upload = st.file_uploader('MetaCyc pathway abundance', type=['tsv', 'csv', 'gz'], key='functional_abundance')
            nsti_upload = st.file_uploader('Weighted NSTI (선택)', type=['tsv', 'csv', 'gz'], key='functional_nsti')
        st.markdown('#### 결과 표시 설정')
        search = st.text_input('경로 이름 또는 MetaCyc ID 검색', key='functional_sample_search')
        prevalence = st.slider('Minimum prevalence (%)', 0, 100, 10, key='functional_sample_prevalence')
        top_n = st.slider('표시할 상위 경로 수', 5, 50, 20, key='functional_sample_top_n')
        scale = st.radio('Heatmap scale', ['Relative abundance (%)', 'Row Z-score'], horizontal=True)
    with sample_run:
        if source == 'FASTA로 PICRUSt2 실행':
            def input_files():
                return {'counts': (count_name, count_data, 'text/csv'), 'fasta': (fasta_upload.name, fasta_upload.getvalue(), 'text/plain')}
            if st.button('입력 검증', disabled=not ready):
                try:
                    response = requests.post(FUNCTIONAL_API + 'validate', files=input_files(), data={'strip_gaps': str(strip_gaps).lower()}, timeout=120)
                    response.raise_for_status()
                    report = response.json()
                    st.json(report)
                    if report['short_sequences_under_100bp']:
                        st.warning(f"100 bp 미만 서열이 {report['short_sequences_under_100bp']}개 있습니다. 원본 서열과 품질을 확인하세요.")
                    st.success('ASV ID와 입력 형식 검증을 통과했습니다.')
                except (requests.RequestException, ValueError) as exc:
                    st.error(f'검증 실패: {exc.response.text if isinstance(exc, requests.HTTPError) and exc.response is not None else exc}')
            if st.button('PICRUSt2 분석 시작', disabled=not ready):
                try:
                    response = requests.post(FUNCTIONAL_API, files=input_files(), data={'workspace': str(st.session_state.workspace_analysis), 'strip_gaps': str(strip_gaps).lower(), 'threads': threads, 'max_nsti': max_nsti}, timeout=120)
                    response.raise_for_status()
                    job = response.json()
                    output_dir.mkdir(parents=True, exist_ok=True)
                    job_file.write_text(json.dumps({'job_id': job['job_id']}))
                    st.success('분석을 시작했습니다. 아래에서 진행 상태를 확인할 수 있습니다.')
                except (requests.RequestException, ValueError) as exc:
                    st.error(f'분석 시작 실패: {exc.response.text if isinstance(exc, requests.HTTPError) and exc.response is not None else exc}')
        else:
            if st.button('결과 저장 및 불러오기', disabled=upload is None):
                try:
                    values, descriptions = parse_pathways(upload.getvalue(), upload.name)
                    relative_abundance(values)
                    nsti = None
                    if nsti_upload is not None:
                        nsti = read_table(nsti_upload.getvalue(), nsti_upload.name)
                        if nsti.shape[1] != 2:
                            raise ValueError('Weighted NSTI는 Sample ID와 NSTI의 두 열이어야 합니다.')
                        nsti.columns = ['SampleID', 'Weighted NSTI']
                        nsti['Weighted NSTI'] = pd.to_numeric(nsti['Weighted NSTI'], errors='raise')
                        if nsti.SampleID.isna().any() or nsti.SampleID.duplicated().any() or not np.isfinite(nsti['Weighted NSTI']).all() or (nsti['Weighted NSTI'] < 0).any():
                            raise ValueError('NSTI에는 고유한 샘플 ID와 유한한 0 이상의 값이 필요합니다.')
                    output_dir.mkdir(parents=True, exist_ok=True)
                    values.assign(description=descriptions).to_csv(output_dir / 'pathways.csv', index_label='pathway')
                    if nsti is not None:
                        nsti.to_csv(output_dir / 'nsti.csv', index=False)
                    else:
                        (output_dir / 'nsti.csv').unlink(missing_ok=True)
                    (output_dir / 'provenance.json').write_text(json.dumps({'source': 'uploaded', 'filename': upload.name}, ensure_ascii=False))
                    st.success('기능 예측 결과를 저장했습니다.')
                    st.rerun()
                except (ValueError, OSError, EOFError) as exc:
                    st.error(f'파일을 확인해주세요: {exc}')
        job_status()
    data = load_saved()
    with sample_result:
        if data is None:
            st.info('Configure에서 입력을 설정한 뒤 Run에서 분석을 실행하거나 결과를 불러오세요.')
        else:
            values, descriptions, relative = data
            metrics = st.columns(3)
            metrics[0].metric('Pathways', len(values))
            metrics[1].metric('Samples', len(values.columns))
            metrics[2].metric('Detected pathways (mean / sample)', f'{(values > 0).sum().mean():.0f}')
            selected = relative.loc[values.gt(0).mean(axis=1) * 100 >= prevalence]
            if search:
                mask = selected.index.to_series().str.contains(search, case=False, regex=False) | descriptions.reindex(selected.index).fillna('').str.contains(search, case=False, regex=False)
                selected = selected.loc[mask]
            selected = selected.loc[selected.mean(axis=1).nlargest(top_n).index]
            if selected.empty:
                st.info('필터 조건에 해당하는 경로가 없습니다.')
            else:
                display = selected
                if scale == 'Row Z-score':
                    display = selected.sub(selected.mean(axis=1), axis=0).div(selected.std(axis=1, ddof=0).replace(0, np.nan), axis=0).fillna(0)
                st.plotly_chart(px.imshow(display, aspect='auto', color_continuous_scale='RdBu_r' if scale == 'Row Z-score' else 'Viridis', labels={'color': scale}), use_container_width=True)
            st.dataframe(values, use_container_width=True)
            with st.expander('Pathway detail'):
                pathway = st.selectbox('MetaCyc pathway', list(values.index), format_func=lambda x: f'{x} · {descriptions[x]}')
                st.markdown(f'[MetaCyc에서 경로 보기](https://biocyc.org/META/NEW-IMAGE?type=PATHWAY&object={quote(pathway, safe="")})')
                long = relative.loc[pathway].rename('Relative abundance (%)').rename_axis('SampleID').reset_index()
                st.plotly_chart(px.bar(long, x='SampleID', y='Relative abundance (%)'), use_container_width=True)
                st.dataframe(values.loc[[pathway]].T.rename(columns={pathway: 'Predicted abundance'}))
            with st.expander('Prediction quality'):
                st.caption('Weighted NSTI는 참조 유전체와의 계통학적 거리를 요약하며, 낮을수록 참조에 가깝습니다.')
                nsti_path = output_dir / 'nsti.csv'
                if nsti_path.is_file():
                    nsti = pd.read_csv(nsti_path, dtype={'SampleID': str})
                    st.plotly_chart(px.bar(nsti, x='SampleID', y='Weighted NSTI'), use_container_width=True)
                    st.dataframe(nsti)
                else:
                    st.info('Weighted NSTI 파일을 업로드하면 예측 품질을 확인할 수 있습니다.')
    with sample_download:
        if data is None:
            st.info('저장된 샘플별 결과가 없습니다.')
        else:
            values, descriptions, relative = data
            downloads = {'metacyc_pathways.csv': saved.read_bytes(), 'metacyc_relative_abundance.csv': relative.assign(description=descriptions).to_csv(index_label='pathway').encode('utf-8-sig')}
            for name in ['nsti.csv', 'provenance.json']:
                if (output_dir / name).is_file():
                    downloads[name] = (output_dir / name).read_bytes()
            for name, content in downloads.items():
                st.download_button(name, content, file_name=name, key='sample_download_' + name)
            st.download_button('샘플별 결과 전체 ZIP', zip_contents(downloads), 'metacyc_sample_results.zip', mime='application/zip')

with group_tab:
    group_config, group_run, group_result, group_download = st.tabs(['Configure', 'Run', 'Result', 'Download'])
    group_ready = False
    group_payload = None
    metadata_content = None
    fingerprint = None
    with group_config:
        st.caption('샘플별 예측 결과와 metadata를 연결하여 ggpicrust2 / LinDA로 그룹 간 경로 차이를 분석합니다. 샘플을 합치지 않고 개별 샘플을 반복 단위로 사용합니다.')
        if data is None:
            st.info('먼저 샘플별 탭에서 분석을 완료하거나 PICRUSt2 결과를 불러오세요.')
        else:
            values, descriptions, relative = data
            st.write(f'저장된 입력: {len(values)} pathways × {len(values.columns)} samples')
            metadata_files = sorted(Path(st.session_state.workspace_analysis, 'metadata').glob('*.csv'))
            if not metadata_files:
                st.info('그룹 분석에 사용할 metadata CSV를 먼저 업로드해주세요.')
            else:
                metadata_path = st.selectbox('Metadata file', metadata_files, format_func=lambda p: p.name, key='functional_metadata')
                metadata_content = metadata_path.read_bytes()
                try:
                    metadata = pd.read_csv(io.BytesIO(metadata_content), dtype=str)
                    if 'SampleID' not in metadata:
                        metadata = metadata.rename(columns={metadata.columns[0]: 'SampleID'})
                    if metadata.SampleID.isna().any() or metadata.SampleID.duplicated().any() or metadata.SampleID.str.strip().eq('').any():
                        raise ValueError('Metadata의 SampleID는 비어 있지 않고 고유해야 합니다.')
                    metadata = metadata.set_index('SampleID')
                    group_cols = list(metadata.columns)
                    if not group_cols:
                        raise ValueError('Metadata에 그룹 열이 필요합니다.')
                    group_col = st.selectbox('Group metadata column', group_cols, key='functional_group')
                    aligned = metadata.loc[metadata.index.intersection(values.columns)]
                    levels = sorted(x for x in aligned[group_col].dropna().unique() if x.strip())
                    if len(levels) < 2:
                        raise ValueError('샘플 ID가 일치하는 그룹이 두 개 이상 필요합니다.')
                    reference = st.selectbox('Reference group', levels, key='functional_reference')
                    comparison = st.selectbox('Comparison group', [x for x in levels if x != reference], key='functional_comparison')
                    sizes = aligned[group_col].value_counts()
                    included = int(sizes.get(reference, 0) + sizes.get(comparison, 0))
                    st.write(f'{reference}: {sizes.get(reference, 0)} samples · {comparison}: {sizes.get(comparison, 0)} samples')
                    if included < len(values.columns):
                        st.warning(f'메타데이터 미일치, 그룹 값 누락 또는 선택하지 않은 그룹의 샘플 {len(values.columns) - included}개는 제외됩니다.')
                    fdr = st.number_input('FDR threshold (BH)', min_value=0.001, max_value=1.0, value=0.05, step=0.01)
                    group_top_n = st.slider('표시할 상위 경로 수', 5, 50, 20, key='functional_group_top_n')
                    st.caption('LinDA · 샘플별 예측 abundance 사용 · 소수 값 유지 · fixed pseudocount 0.5 · 공변수 및 반복측정 보정 없음. 표시 경로 수는 통계 검정 범위를 제한하지 않습니다.')
                    group_payload = {'group_col': group_col, 'reference': reference, 'comparison': comparison, 'fdr': fdr, 'top_n': group_top_n}
                    fingerprint = hashlib.sha256(saved.read_bytes() + metadata_content + json.dumps(group_payload, sort_keys=True).encode()).hexdigest()
                    group_ready = all(sizes.get(level, 0) >= 2 for level in [reference, comparison])
                    if not group_ready:
                        st.warning('그룹별로 일치하는 샘플이 2개 이상 필요합니다.')
                except (ValueError, KeyError, IndexError, OSError) as exc:
                    st.error(str(exc))
    group_result_path = output_dir / 'group_result.json'
    with group_run:
        if group_payload:
            st.write(f"{group_payload['reference']} → {group_payload['comparison']} · ggpicrust2 / LinDA")
        if st.button('그룹별 경로 분석 실행', disabled=not group_ready, key='run_functional_groups'):
            try:
                with st.spinner('ggpicrust2 그룹 비교 및 그래프 생성 중...'):
                    response = requests.post(FUNCTIONAL_API + 'group-analysis',
                        files={'pathways': ('pathways.csv', saved.read_bytes(), 'text/csv'), 'metadata': ('metadata.csv', metadata_content, 'text/csv')},
                        data=group_payload, timeout=1900)
                    response.raise_for_status()
                    result = response.json()
                    result['fingerprint'] = fingerprint
                    group_result_path.write_text(json.dumps(result, ensure_ascii=False))
                st.success('그룹별 분석이 완료되었습니다. Result와 Download에서 확인하세요.')
            except (requests.RequestException, ValueError, OSError) as exc:
                st.error(f'그룹 분석 실패: {exc.response.text if isinstance(exc, requests.HTTPError) and exc.response is not None else exc}')
    group_output = None
    if group_result_path.is_file():
        try:
            candidate = json.loads(group_result_path.read_text())
            if candidate.get('fingerprint') == fingerprint:
                group_output = candidate
        except (ValueError, OSError) as exc:
            st.error(f'그룹 결과를 읽을 수 없습니다: {exc}')
    with group_result:
        if group_output is None:
            st.info('현재 입력과 설정으로 Run에서 그룹별 분석을 실행해주세요.')
        else:
            settings = group_output['settings']
            blobs = {name: base64.b64decode(content) for name, content in group_output['file_contents'].items()}
            metrics = st.columns(3)
            metrics[0].metric('Samples', settings['samples'])
            metrics[1].metric('Tested pathways', settings['tested_pathways'])
            metrics[2].metric('Significant pathways', settings['significant_pathways'])
            st.caption(f"{settings['reference']} → {settings['comparison']} · ggpicrust2 {settings['ggpicrust2_version']} / LinDA · FDR < {settings['fdr']}")
            means = pd.read_csv(io.BytesIO(blobs['group_mean_relative_abundance.csv']), index_col='pathway')
            mean_values = means.drop(columns=['description'], errors='ignore')
            selected_means = mean_values.loc[mean_values.mean(axis=1).nlargest(settings['top_n']).index]
            st.markdown('#### 그룹별 평균 기능 구성')
            st.plotly_chart(px.imshow(selected_means, aspect='auto', labels={'color': 'Mean relative abundance (%)'}), use_container_width=True)
            st.caption('각 샘플의 상대 abundance를 계산한 뒤 그룹 내 산술평균을 구합니다.')
            st.markdown('#### 그룹 간 경로 차이 · ggpicrust2')
            st.caption('비교 그래프는 샘플별 상대 abundance의 그룹 평균·표준편차(0–1 비율), LinDA의 log2 fold change와 보정 p값을 표시합니다. 히트맵은 경로별 샘플 간 Z-score입니다.')
            if settings['significant_pathways'] == 0:
                st.info('설정한 FDR 기준을 통과한 경로가 없습니다. 전체 통계 결과는 아래 표와 Download에서 확인할 수 있습니다.')
            for name in ['pathway_comparison.png', 'pathway_heatmap.png']:
                if name in blobs:
                    st.image(blobs[name], use_container_width=True)
            results = pd.read_csv(io.BytesIO(blobs['differential_pathways.csv']))
            significant_only = st.checkbox('FDR 기준을 통과한 경로만 표시', key='functional_significant_only')
            st.dataframe(results[results.p_adjust < settings['fdr']] if significant_only else results, use_container_width=True)
            with st.expander('실행 설정 및 버전'):
                st.json(settings)
    with group_download:
        if group_output is None:
            st.info('현재 설정으로 완료된 그룹별 결과가 없습니다.')
        else:
            downloads = {name: base64.b64decode(content) for name, content in group_output['file_contents'].items()}
            st.download_button('그룹별 결과 전체 ZIP', zip_contents(downloads), 'metacyc_group_results.zip', mime='application/zip')
            for name, content in downloads.items():
                st.download_button(name, content, file_name=name, key='group_download_' + name)
