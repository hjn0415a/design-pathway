"""PICRUSt2 jobs with validated, immutable inputs and disk-backed results."""
import base64
import csv
import io
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import threading
import tempfile
import uuid

from fastapi import APIRouter, File, Form, HTTPException, UploadFile
import numpy as np
import pandas as pd

router = APIRouter(prefix='/microbiome-functional', tags=['Microbiome Functional Prediction'])
JOBS = {}
LOCK = threading.Lock()


def prepare_inputs(count_bytes, fasta_bytes, strip_gaps=False):
    header = next(csv.reader(io.StringIO(count_bytes.decode('utf-8-sig'))), [])
    if len(header) < 2 or len(set(header)) != len(header) or any(not x.strip() for x in header[1:]):
        raise ValueError('Count table에는 고유한 샘플 열이 필요합니다.')
    # R-exported count tables commonly have an unnamed ASV ID column.
    # Keep the validated header instead of pandas' generated "Unnamed: 0" name.
    counts = pd.read_csv(io.BytesIO(count_bytes), dtype=str, header=0, names=header).set_index(header[0])
    if counts.empty or counts.index.isna().any() or counts.index.duplicated().any() or any(not x.strip() for x in counts.index):
        raise ValueError('ASV ID는 비어 있지 않고 고유해야 합니다.')
    counts = counts.apply(pd.to_numeric, errors='raise').astype(float)
    arr = counts.to_numpy()
    if not np.isfinite(arr).all() or (arr < 0).any() or (arr != np.floor(arr)).any() or (arr > 2**53).any():
        raise ValueError('정규화하지 않은 0 이상의 정수 ASV count가 필요합니다.')
    if (counts.sum(axis=0) == 0).any() or (counts.sum(axis=1) == 0).any():
        raise ValueError('총 count가 0인 샘플 또는 ASV를 먼저 제거해주세요.')
    sequences = {}
    identifier = None
    gap_count = 0
    for line in fasta_bytes.decode('utf-8-sig').splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith('>'):
            identifier = line[1:].split()[0] if line[1:].strip() else ''
            if not identifier or identifier in sequences:
                raise ValueError('FASTA ID는 비어 있지 않고 고유해야 합니다.')
            sequences[identifier] = ''
        elif identifier is None:
            raise ValueError('FASTA는 >서열ID 헤더로 시작해야 합니다.')
        else:
            sequence = line.upper()
            gap_count += sequence.count('-') + sequence.count('.')
            if strip_gaps:
                sequence = sequence.replace('-', '').replace('.', '')
            if set(sequence) - set('ACGTRYSWKMBDHVN'):
                raise ValueError('FASTA에 허용되지 않은 문자가 있습니다. 정렬 파일이면 gap 제거를 선택해주세요.')
            sequences[identifier] += sequence
    if not sequences or any(not seq for seq in sequences.values()):
        raise ValueError('FASTA에 비어 있지 않은 염기서열이 필요합니다.')
    missing = counts.index.difference(sequences)
    if len(missing):
        raise ValueError(f'Count table의 ASV {len(missing)}개가 FASTA에 없습니다. 예: {", ".join(missing[:5])}')
    lengths = [len(sequences[x]) for x in counts.index]
    report = {'asvs': len(counts), 'samples': len(counts.columns), 'extra_fasta_asvs': len(set(sequences) - set(counts.index)), 'removed_gaps': gap_count if strip_gaps else 0, 'min_sequence_length': min(lengths), 'max_sequence_length': max(lengths), 'short_sequences_under_100bp': sum(x < 100 for x in lengths)}
    fasta = ''.join(f'>{x}\n{sequences[x]}\n' for x in counts.index)
    return counts.astype('int64'), fasta, report


def write_status(job_dir, state):
    temp = job_dir / 'status.tmp'
    temp.write_text(json.dumps(state, ensure_ascii=False))
    temp.replace(job_dir / 'status.json')


def execute_job(job_dir, executable, threads, max_nsti, report):
    state = {'job_id': job_dir.name, 'status': 'running', 'validation': report}
    command = [executable, '-s', str(job_dir / 'input.fasta'), '-i', str(job_dir / 'counts.tsv'), '-o', str(job_dir / 'output'), '-p', str(threads), '--max_nsti', str(max_nsti), '--in_traits', 'EC']
    state['command'] = command
    write_status(job_dir, state)
    try:
        with (job_dir / 'run.log').open('w') as log:
            version = subprocess.run([executable, '--version'], capture_output=True, text=True, timeout=30)
            state['version'] = (version.stdout + version.stderr).strip()
            write_status(job_dir, state)
            with subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT, start_new_session=True) as process:
                try:
                    returncode = process.wait(timeout=int(os.getenv('PICRUST2_TIMEOUT_SECONDS', '86400')))
                except subprocess.TimeoutExpired:
                    os.killpg(process.pid, signal.SIGKILL)
                    process.wait()
                    raise RuntimeError('PICRUSt2 실행 제한 시간을 초과했습니다.')
            if returncode:
                raise RuntimeError(f'PICRUSt2가 종료 코드 {returncode}로 실패했습니다. 로그를 확인해주세요.')
        output = job_dir / 'output'
        paths = {'pathways': output / 'pathways_out/path_abun_unstrat.tsv.gz', 'nsti': output / 'EC_metagenome_out/weighted_nsti.tsv.gz'}
        if not all(p.is_file() for p in paths.values()):
            raise RuntimeError('필수 MetaCyc/NSTI 결과가 생성되지 않았습니다.')
        for path in paths.values():
            table = pd.read_csv(path, sep='\t')
            if table.empty:
                raise RuntimeError(f'결과가 비어 있습니다: {path.name}')
        state.update(status='completed', files={k: str(v.relative_to(job_dir)) for k, v in paths.items()})
    except Exception as exc:
        state.update(status='failed', error=str(exc))
    finally:
        write_status(job_dir, state)
        with LOCK:
            JOBS.pop(str(job_dir), None)


@router.get('/health')
def health():
    executable = shutil.which(os.getenv('PICRUST2_EXECUTABLE', 'picrust2_pipeline.py'))
    marker = os.getenv('PICRUST2_REFERENCE_MARKER')
    references_ready = not marker or Path(marker).is_file()
    return {'available': executable is not None and references_ready, 'references_ready': references_ready, 'max_threads': max(1, int(os.getenv('PICRUST2_MAX_THREADS', '4')))}


@router.post('/group-analysis')
def group_analysis(pathways: UploadFile = File(...), metadata: UploadFile = File(...),
                   group_col: str = Form(...), reference: str = Form(...),
                   comparison: str = Form(...), fdr: float = Form(0.05), top_n: int = Form(20)):
    """Compare sample-level predictions using ggpicrust2/LinDA, without pooling samples."""
    if reference == comparison or not np.isfinite(fdr) or not 0 < fdr <= 1 or not 1 <= top_n <= 50:
        raise HTTPException(400, '비교 그룹 또는 FDR/표시 경로 수를 확인해주세요.')
    try:
        table = pd.read_csv(pathways.file, dtype=str).set_index('pathway')
        if table.empty or table.index.isna().any() or table.index.duplicated().any() or (table.index.str.strip() == '').any():
            raise ValueError('고유한 경로 ID와 샘플별 예측 결과가 필요합니다.')
        descriptions = table.pop('description') if 'description' in table else pd.Series(table.index, index=table.index)
        values = table.apply(pd.to_numeric, errors='raise').astype(float)
        if values.empty or not np.isfinite(values.to_numpy()).all() or (values < 0).any().any() or (values.sum() <= 0).any():
            raise ValueError('샘플별 abundance는 유한한 0 이상의 값이며 합계가 양수여야 합니다.')
        meta = pd.read_csv(metadata.file, dtype=str)
        if 'SampleID' not in meta:
            meta = meta.rename(columns={meta.columns[0]: 'SampleID'})
        if group_col == 'SampleID' or group_col not in meta or meta.SampleID.isna().any() or meta.SampleID.duplicated().any() or meta.SampleID.str.strip().eq('').any():
            raise ValueError('Metadata의 고유한 SampleID와 그룹 열을 확인해주세요.')
        meta = meta.set_index('SampleID')
        matched = values.columns[values.columns.isin(meta.index)]
        aligned = meta.loc[matched, [group_col]]
        aligned = aligned[aligned[group_col].isin([reference, comparison])]
        sizes = aligned[group_col].value_counts()
        if any(sizes.get(level, 0) < 2 for level in [reference, comparison]):
            raise ValueError('그룹별로 일치하는 샘플이 2개 이상 필요합니다.')
        values = values.loc[:, aligned.index]
        settings = {'method': 'ggpicrust2 / LinDA', 'group_column': group_col,
                    'reference': reference, 'comparison': comparison, 'fdr': fdr, 'top_n': top_n,
                    'samples': len(aligned), 'excluded_samples': len(table.columns.drop('description', errors='ignore')) - len(aligned),
                    'group_sizes': {str(k): int(v) for k, v in sizes.items()},
                    'linda_winsor': False, 'linda_adaptive': False, 'linda_pseudocount': 0.5,
                    'input_scale': 'sample-level predicted abundance', 'covariate_adjustment': False}
    except (ValueError, KeyError, IndexError, UnicodeError) as exc:
        raise HTTPException(400, str(exc)) from exc
    script = Path(__file__).resolve().parents[2] / 'rcode/microbiome/run_functional_groups.R'
    with tempfile.TemporaryDirectory(prefix='functional-groups-') as temporary:
        destination = Path(temporary)
        values.assign(description=descriptions).to_csv(destination / 'pathways.csv', index_label='pathway')
        # Use a fixed internal group-column name so arbitrary metadata names stay data, not R formulas.
        aligned.rename(columns={group_col: 'Group'}).to_csv(destination / 'metadata.csv', index_label='SampleID')
        (destination / 'settings.json').write_text(json.dumps(settings, ensure_ascii=False))
        try:
            result = subprocess.run(['Rscript', str(script), str(destination)], capture_output=True,
                                    text=True, timeout=1800)
        except subprocess.TimeoutExpired as exc:
            raise HTTPException(504, '그룹 분석 실행 제한 시간을 초과했습니다.') from exc
        except FileNotFoundError as exc:
            raise HTTPException(503, '그룹 분석 R 실행 환경이 준비되지 않았습니다.') from exc
        if result.returncode:
            raise HTTPException(500, result.stderr[-6000:] or 'ggpicrust2 그룹 분석 실패')
        (destination / 'analysis.log').write_text(result.stdout + result.stderr)
        outputs = [p for p in destination.iterdir() if p.is_file()]
        return {'files': {p.name: p.name for p in outputs},
                'file_contents': {p.name: base64.b64encode(p.read_bytes()).decode() for p in outputs},
                'settings': json.loads((destination / 'settings.json').read_text())}


@router.post('/validate')
async def validate(counts: UploadFile = File(...), fasta: UploadFile = File(...), strip_gaps: bool = Form(False)):
    try:
        _, _, report = prepare_inputs(await counts.read(), await fasta.read(), strip_gaps)
        return report
    except (ValueError, UnicodeError) as exc:
        raise HTTPException(400, str(exc)) from exc


@router.post('/', status_code=202)
async def start(workspace: str = Form(...), counts: UploadFile = File(...), fasta: UploadFile = File(...), strip_gaps: bool = Form(False), threads: int = Form(2), max_nsti: float = Form(2.0)):
    executable = shutil.which(os.getenv('PICRUST2_EXECUTABLE', 'picrust2_pipeline.py'))
    if not executable or not health()['available']:
        raise HTTPException(503, 'PICRUSt2 실행 환경 또는 참조 데이터가 준비되지 않았습니다. 백엔드 이미지를 다시 빌드해주세요.')
    if not 1 <= threads <= int(os.getenv('PICRUST2_MAX_THREADS', '4')) or not np.isfinite(max_nsti) or not 0 < max_nsti <= 10:
        raise HTTPException(400, 'threads 또는 max_nsti 설정이 허용 범위를 벗어났습니다.')
    try:
        count_table, sequences, report = prepare_inputs(await counts.read(), await fasta.read(), strip_gaps)
    except (ValueError, UnicodeError) as exc:
        raise HTTPException(400, str(exc)) from exc
    job_dir = Path(workspace).resolve() / 'functional_prediction' / 'jobs' / str(uuid.uuid4())
    with LOCK:
        if JOBS:
            raise HTTPException(409, '다른 PICRUSt2 분석이 실행 중입니다. 완료 후 다시 실행해주세요.')
        job_dir.mkdir(parents=True)
        count_table.to_csv(job_dir / 'counts.tsv', sep='\t', index_label='ASV_ID')
        (job_dir / 'input.fasta').write_text(sequences)
        write_status(job_dir, {'job_id': job_dir.name, 'status': 'queued', 'validation': report})
        worker = threading.Thread(target=execute_job, args=(job_dir, executable, threads, max_nsti, report), daemon=True)
        JOBS[str(job_dir)] = worker
        worker.start()
    return {'job_id': job_dir.name, 'validation': report}


@router.get('/{job_id}')
def status(job_id: uuid.UUID, workspace: str):
    job_dir = Path(workspace).resolve() / 'functional_prediction' / 'jobs' / str(job_id)
    path = job_dir / 'status.json'
    if not path.is_file():
        raise HTTPException(404, '작업을 찾을 수 없습니다.')
    with LOCK:
        state = json.loads(path.read_text())
        if state['status'] in {'running', 'queued'} and str(job_dir) not in JOBS:
            state.update(status='failed', error='서버 재시작으로 작업 상태가 유실되었습니다. 새 분석을 실행해주세요.')
    log = job_dir / 'run.log'
    if log.is_file():
        with log.open('rb') as stream:
            stream.seek(max(0, log.stat().st_size - 12000))
            state['log'] = stream.read().decode(errors='replace')
    return state


@router.get('/{job_id}/results')
def results(job_id: uuid.UUID, workspace: str):
    state = status(job_id, workspace)
    if state['status'] != 'completed':
        raise HTTPException(409, '분석이 완료되지 않았습니다.')
    job_dir = Path(workspace).resolve() / 'functional_prediction' / 'jobs' / str(job_id)
    return {'files': {k: Path(v).name for k, v in state['files'].items()}, 'file_contents': {k: base64.b64encode((job_dir / v).read_bytes()).decode() for k, v in state['files'].items()}, 'provenance': state}
