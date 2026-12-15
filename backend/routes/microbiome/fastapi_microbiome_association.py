"""Sample-aligned associations between microbial features and continuous metadata."""
import base64
import io
import json
from pathlib import Path
import subprocess
import tempfile

from fastapi import APIRouter, File, Form, HTTPException, UploadFile
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from scipy import __version__ as scipy_version

router = APIRouter(prefix='/microbiome-association', tags=['Microbiome Metadata Association'])
RANKS = ['Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species']


def read_indexed(content):
    table = pd.read_csv(io.BytesIO(content), dtype=str)
    if table.empty or table.shape[1] < 2:
        raise ValueError('ID 열과 데이터 열이 필요합니다.')
    ids = table.iloc[:, 0]
    if ids.isna().any() or ids.str.strip().eq('').any() or ids.duplicated().any():
        raise ValueError('ID는 비어 있지 않고 고유해야 합니다.')
    return table.set_index(table.columns[0])


def prepare(abundance, metadata, taxonomy, options):
    values = read_indexed(abundance)
    descriptions = values.pop('description') if 'description' in values else pd.Series(values.index, index=values.index)
    values = values.apply(pd.to_numeric, errors='raise').astype(float)
    original_sample_count = len(values.columns)
    if values.empty or not np.isfinite(values.to_numpy()).all() or (values < 0).any().any():
        raise ValueError('Abundance는 유한한 0 이상의 값이어야 합니다.')
    meta_table = pd.read_csv(io.BytesIO(metadata), dtype=str)
    if 'SampleID' not in meta_table:
        meta_table = meta_table.rename(columns={meta_table.columns[0]: 'SampleID'})
    if meta_table.empty or meta_table.SampleID.isna().any() or meta_table.SampleID.duplicated().any() or meta_table.SampleID.str.strip().eq('').any():
        raise ValueError('Metadata SampleID는 비어 있지 않고 고유해야 합니다.')
    meta = meta_table.set_index('SampleID')
    targets, covariates = options['targets'], options.get('covariates', [])
    if not targets or len(set(targets + covariates)) != len(targets + covariates) or 'SampleID' in targets + covariates:
        raise ValueError('수치형 분석 변수와 공변수는 중복 없이 선택해주세요.')
    if options['method'] == 'Spearman' and covariates:
        raise ValueError('공변수 보정에는 MaAsLin2를 선택해주세요.')
    categorical = options.get('categorical_covariates', [])
    if not set(categorical).issubset(covariates):
        raise ValueError('범주형 공변수 설정을 확인해주세요.')
    for col in targets + covariates:
        if col not in meta:
            raise ValueError(f'Metadata 열이 없습니다: {col}')
        meta[col] = meta[col].replace(r'^\s*$', np.nan, regex=True)
        if col not in categorical:
            meta[col] = pd.to_numeric(meta[col], errors='raise')
            if not np.isfinite(meta[col].dropna().to_numpy(dtype=float)).all():
                raise ValueError(f'수치형 변수에는 유한한 값이 필요합니다: {col}')
    samples = values.columns[values.columns.isin(meta.index)]
    if len(samples) < 5:
        raise ValueError('분석에는 ID가 일치하는 샘플이 5개 이상 필요합니다.')
    values = values.loc[:, samples]
    meta = meta.loc[samples, targets + covariates]
    totals = values.sum(axis=0)
    if (totals <= 0).any():
        raise ValueError('총 abundance가 0인 샘플을 먼저 제거해주세요.')
    relative = values.div(totals, axis=1)
    unmatched_features = 0
    if options['source'] == 'Taxonomy':
        if taxonomy is None:
            raise ValueError('Taxonomy 파일이 필요합니다.')
        tax = read_indexed(taxonomy)
        rank = options.get('rank', 'Genus')
        if rank not in RANKS:
            raise ValueError('지원하지 않는 taxonomy rank입니다.')
        if 'Taxon' in tax:
            parts = tax.Taxon.fillna('').str.split(';')
            labels = parts.map(lambda x: x[RANKS.index(rank)].strip() if len(x) > RANKS.index(rank) else '')
        elif rank in tax:
            labels = tax[rank].fillna('')
        else:
            raise ValueError(f'Taxonomy 열이 없습니다: {rank}')
        labels = labels.str.replace(r'^[a-zA-Z]__', '', regex=True).str.strip()
        common = relative.index.intersection(labels.index)
        unmatched_features = len(relative) - len(common)
        if not len(common):
            raise ValueError('ASV와 taxonomy ID가 일치하지 않습니다.')
        labels = labels.loc[common].replace('', 'Unclassified')
        relative = relative.loc[common].groupby(labels, sort=True).sum()
        descriptions = pd.Series(relative.index, index=relative.index)
    keep = (relative.gt(0).mean(axis=1) >= options['min_prevalence']) & (relative.mean(axis=1) >= options['min_abundance']) & relative.sum(axis=1).gt(0)
    relative = relative.loc[keep]
    if relative.empty:
        raise ValueError('필터를 통과한 미생물/경로가 없습니다.')
    reports = []
    for target in targets:
        complete = meta[[target] + covariates].dropna()
        if len(complete) < 5 or complete[target].nunique() < 3:
            raise ValueError(f'{target}: 결측값 제외 후 샘플 5개 이상, 서로 다른 수치 3개 이상이 필요합니다.')
        for covariate in covariates:
            if complete[covariate].nunique() < 2:
                raise ValueError(f'{target}: 공변수가 상수입니다: {covariate}')
        reports.append({'variable': target, 'included_samples': len(complete), 'excluded_missing': len(meta) - len(complete)})
    report = {'matched_samples': len(samples), 'unmatched_abundance_samples': original_sample_count - len(samples),
              'unmatched_metadata_samples': len(meta_table) - len(samples), 'unmatched_taxonomy_features': unmatched_features,
              'features': len(relative), 'per_variable': reports}
    return relative, descriptions.reindex(relative.index), meta, report


def adjust_bh(results):
    valid = results.p_value.notna() & np.isfinite(results.p_value)
    p = results.loc[valid, 'p_value'].to_numpy()
    results['q_value'] = np.nan
    if len(p):
        order = np.argsort(p)
        q = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1].clip(0, 1)
        adjusted = np.empty(len(p)); adjusted[order] = q
        results.loc[valid, 'q_value'] = adjusted
    return results.sort_values('q_value', na_position='last')


@router.post('/')
def association(abundance: UploadFile = File(...), metadata: UploadFile = File(...),
                taxonomy: UploadFile | None = File(None), config: str = Form(...)):
    try:
        options = json.loads(config)
        if options.get('source') not in {'Taxonomy', 'Pathways'} or options.get('method') not in {'Spearman', 'MaAsLin2'}:
            raise ValueError('분석 대상과 방법을 확인해주세요.')
        for key in ['min_prevalence', 'min_abundance']:
            options[key] = float(options.get(key, 0.1 if key == 'min_prevalence' else 0))
            if not np.isfinite(options[key]) or not 0 <= options[key] <= 1:
                raise ValueError('필터 값은 0–1 범위여야 합니다.')
        options['fdr'] = float(options.get('fdr', 0.05))
        if not np.isfinite(options['fdr']) or not 0 < options['fdr'] <= 1:
            raise ValueError('FDR 기준을 확인해주세요.')
        for key in ['targets', 'covariates', 'categorical_covariates']:
            options[key] = options.get(key, [])
            if not isinstance(options[key], list) or any(not isinstance(x, str) for x in options[key]):
                raise ValueError('Metadata 변수 선택 형식이 올바르지 않습니다.')
        relative, descriptions, meta, report = prepare(abundance.file.read(), metadata.file.read(), taxonomy.file.read() if taxonomy else None, options)
    except (ValueError, KeyError, TypeError, IndexError, UnicodeError) as exc:
        raise HTTPException(400, str(exc)) from exc
    with tempfile.TemporaryDirectory(prefix='microbiome-association-') as temporary:
        out = Path(temporary)
        relative.to_csv(out / 'feature_relative_abundance.csv', index_label='feature')
        descriptions.rename('description').to_csv(out / 'feature_descriptions.csv', index_label='feature')
        meta.to_csv(out / 'aligned_metadata.csv', index_label='SampleID')
        settings = {**options, **report, 'fdr_scope': 'BH across all valid feature × target tests',
                    'normalization': 'sample relative abundance before feature filtering', 'repeated_measures_adjustment': False}
        (out / 'settings.json').write_text(json.dumps(settings, ensure_ascii=False, indent=2))
        if options['method'] == 'Spearman':
            settings.update(scipy_version=scipy_version, effect_units='Spearman rank correlation rho', p_value_method='scipy spearmanr asymptotic two-sided')
            (out / 'settings.json').write_text(json.dumps(settings, ensure_ascii=False, indent=2))
            rows = []
            for target in options['targets']:
                complete = meta[target].dropna()
                for feature, values in relative.loc[:, complete.index].iterrows():
                    constant = values.nunique() < 2
                    rho, p = (np.nan, np.nan) if constant else spearmanr(values.to_numpy(), complete.to_numpy())
                    rows.append({'feature': feature, 'variable': target, 'effect': rho, 'p_value': p,
                                 'n': len(complete), 'status': 'constant feature' if constant else 'tested'})
            results = pd.DataFrame(rows)
        else:
            script = Path(__file__).resolve().parents[2] / 'rcode/microbiome/run_metadata_association.R'
            try:
                result = subprocess.run(['Rscript', str(script), str(out)], capture_output=True, text=True, timeout=1800)
            except subprocess.TimeoutExpired as exc:
                raise HTTPException(504, 'MaAsLin2 분석 제한 시간을 초과했습니다.') from exc
            except FileNotFoundError as exc:
                raise HTTPException(503, 'R 실행 환경이 준비되지 않았습니다.') from exc
            if result.returncode:
                raise HTTPException(400, result.stderr[-5000:] or 'MaAsLin2 분석 실패')
            (out / 'analysis.log').write_text(result.stdout + result.stderr)
            results = pd.read_csv(out / 'model_results.csv')
        results = adjust_bh(results)
        results.insert(1, 'description', results.feature.map(descriptions))
        results.to_csv(out / 'associations.csv', index=False)
        settings = json.loads((out / 'settings.json').read_text())
        settings.update(valid_tests=int(results.p_value.notna().sum()), significant_associations=int((results.q_value < options['fdr']).sum()))
        (out / 'settings.json').write_text(json.dumps(settings, ensure_ascii=False, indent=2))
        files = [p for p in out.iterdir() if p.is_file() and p.name != 'model_results.csv']
        return {'settings': settings, 'files': {p.name: p.name for p in files},
                'file_contents': {p.name: base64.b64encode(p.read_bytes()).decode() for p in files}}
