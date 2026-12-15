"""Build an auditable commercial CollecTRI snapshot from official OmniPath evidence."""
import argparse
import json
from pathlib import Path
import pandas as pd
import requests

ARCHIVE = 'https://archive.omnipathdb.org/legacy-webservice-20260624T211750Z/omnipath_webservice_interactions.tsv.xz'
RESOURCES = 'https://omnipathdb.org/resources'


def select_evidence(row, licenses):
    evidence = json.loads(row['evidences'])
    selected = {}
    for direction in ('positive', 'negative'):
        selected[direction] = []
        for item in evidence.get(direction, []):
            key = f"{item['resource']}_CollecTRI"
            if (item.get('dataset') == 'collectri' and item.get('via') == 'CollecTRI'
                    and licenses.get(key, {}).get('license', {}).get('purpose') == 'commercial'):
                selected[direction].append((key, item))
    # Unknown direction or conflicting commercially supported signs are excluded.
    if bool(selected['positive']) == bool(selected['negative']):
        return None
    direction = 'negative' if selected['negative'] else 'positive'
    allowed = selected[direction]
    return {'source': row['source_genesymbol'], 'target': row['target_genesymbol'],
            'weight': -1.0 if direction == 'negative' else 1.0,
            'resources': ';'.join(sorted({key for key, _ in allowed})),
            'references': ';'.join(sorted({ref for _, e in allowed for ref in e.get('references', [])}))}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('archive', help='Downloaded official archive .tsv.xz')
    parser.add_argument('--output', type=Path, default=Path(__file__).resolve().parents[1] / 'database' / 'collectri')
    args = parser.parse_args()
    response = requests.get(RESOURCES, timeout=30)
    response.raise_for_status()
    licenses = response.json()
    rows = []
    for chunk in pd.read_csv(args.archive, sep='\t', chunksize=10000):
        subset = chunk[chunk['collectri'].astype(str).str.lower().eq('true')]
        for row in subset.to_dict('records'):
            if row.get('ncbi_tax_id_source') != 9606 or row.get('ncbi_tax_id_target') != 9606:
                continue
            selected = select_evidence(row, licenses)
            if selected:
                rows.append(selected)
    net = pd.DataFrame(rows).dropna(subset=['source', 'target']).drop_duplicates(['source', 'target'])
    if net.empty:
        raise RuntimeError('No commercial evidence found')
    args.output.mkdir(parents=True, exist_ok=True)
    net.to_csv(args.output / 'collectri_commercial.csv', index=False)
    used = set(';'.join(net.resources).split(';'))
    metadata = {'license_filter': 'commercial', 'organism': 'human', 'archive_url': ARCHIVE,
                'license_metadata_url': RESOURCES, 'archive_date': '2026-06-24',
                'filter': 'Only signed collectri evidence via CollecTRI with purpose=commercial; ambiguous signs excluded',
                'interactions': len(net), 'licenses': {key: licenses[key]['license'] for key in sorted(used)}}
    (args.output / 'provenance.json').write_text(json.dumps(metadata, indent=2))
    print(f'Commercial interactions: {len(net)}; TFs: {net.source.nunique()}')


if __name__ == '__main__':
    main()
