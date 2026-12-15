"""Validation and exploratory statistics for PICRUSt2 pathway output."""
import gzip
import io

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu


def read_table(content, filename):
    if filename.endswith('.gz'):
        content = gzip.decompress(content)
    return pd.read_csv(io.BytesIO(content), sep=',' if filename.endswith('.csv') else '\t', dtype=str)


def parse_pathways(content, filename):
    table = read_table(content, filename)
    if table.shape[1] < 2 or table.empty:
        raise ValueError('경로 ID와 하나 이상의 샘플 열이 필요합니다.')
    ids = table.iloc[:, 0]
    if ids.isna().any() or ids.str.strip().eq('').any() or ids.duplicated().any():
        raise ValueError('경로 ID는 비어 있지 않고 고유해야 합니다.')
    descriptions = table['description'] if 'description' in table else pd.Series(ids.values, index=table.index)
    values = table.drop(columns=[table.columns[0], 'description'], errors='ignore')
    if values.empty or values.columns.duplicated().any():
        raise ValueError('고유한 샘플 열이 필요합니다.')
    values = values.apply(pd.to_numeric, errors='raise').astype(float)
    if not np.isfinite(values.to_numpy()).all() or (values < 0).any().any():
        raise ValueError('Abundance는 유한한 0 이상의 수여야 합니다.')
    values.index = ids.values
    descriptions.index = ids.values
    return values, descriptions


def relative_abundance(values):
    totals = values.sum(axis=0)
    if (totals <= 0).any():
        raise ValueError('총 abundance가 0인 샘플이 있습니다. 입력 파일을 확인해주세요.')
    return values.div(totals, axis=1) * 100


def compare_groups(values, metadata, group_col, reference, comparison):
    a = metadata.index[metadata[group_col] == reference].intersection(values.columns)
    b = metadata.index[metadata[group_col] == comparison].intersection(values.columns)
    if len(a) < 2 or len(b) < 2:
        raise ValueError('그룹 비교에는 그룹별로 일치하는 샘플이 2개 이상 필요합니다.')
    rows = []
    for pathway, row in values.iterrows():
        x, y = row[a].to_numpy(), row[b].to_numpy()
        p = 1.0 if np.all(np.concatenate([x, y]) == x[0]) else mannwhitneyu(x, y, alternative='two-sided', method='asymptotic').pvalue
        rows.append((pathway, x.mean(), y.mean(), y.mean() - x.mean(), p))
    result = pd.DataFrame(rows, columns=['Pathway', 'Reference mean (%)', 'Comparison mean (%)', 'Difference (percentage points)', 'p_value'])
    order = np.argsort(result.p_value.to_numpy())
    adjusted = result.p_value.to_numpy()[order] * len(result) / np.arange(1, len(result) + 1)
    q = np.empty(len(result))
    q[order] = np.minimum.accumulate(adjusted[::-1])[::-1].clip(0, 1)
    result['q_value'] = q
    return result.sort_values('q_value')
