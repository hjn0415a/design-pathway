import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.microbiome.functional import parse_pathways, relative_abundance, compare_groups


def test_picrust_gzip_and_description_roundtrip():
    data = b'pathway\tdescription\ts1\ts2\nPWY-1\tExample\t1\t3\nPWY-2\tOther\t3\t1\n'
    values, descriptions = parse_pathways(gzip.compress(data), 'path_abun_unstrat.tsv.gz')
    assert descriptions['PWY-1'] == 'Example'
    assert relative_abundance(values).loc['PWY-1', 's1'] == 25
    saved = values.assign(description=descriptions).to_csv(index_label='pathway').encode()
    restored, labels = parse_pathways(saved, 'pathways.csv')
    pd.testing.assert_frame_equal(values, restored)
    assert labels.to_dict() == descriptions.to_dict()


@pytest.mark.parametrize('body', [
    b'pathway\ts1\nP\t-1\n', b'pathway\ts1\nP\tNaN\n',
    b'pathway\ts1\nP\tinf\n', b'pathway\ts1\nP\t1\nP\t2\n',
])
def test_invalid_abundance(body):
    with pytest.raises(ValueError):
        parse_pathways(body, 'input.tsv')


def test_zero_total_rejected():
    with pytest.raises(ValueError):
        relative_abundance(pd.DataFrame({'s1': [0.0]}))


def test_comparison_alignment_constant_pathway_and_fdr():
    values = pd.DataFrame([[1, 1, 9, 9], [5, 5, 5, 5]], index=['P1', 'P2'], columns=['a', 'b', 'c', 'd'])
    meta = pd.DataFrame({'group': ['B', 'A', 'B', 'A']}, index=['d', 'b', 'c', 'a'])
    results = compare_groups(values, meta, 'group', 'A', 'B').set_index('Pathway')
    assert results.loc['P1', 'Difference (percentage points)'] == 8
    assert results.loc['P2', 'p_value'] == 1
    assert np.all(results.q_value >= results.p_value)
    with pytest.raises(ValueError):
        compare_groups(values[['a', 'c', 'd']], meta, 'group', 'A', 'B')
