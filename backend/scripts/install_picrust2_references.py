"""Verify the upstream-pinned source archive and install bundled reference data.

Source installation does not include default_files in the Python wheel.
Never allow a successful image build with missing/incomplete reference files.
"""
import hashlib
from pathlib import Path
import shutil
import os
import importlib.util
import tarfile
import tempfile
import time
from urllib.request import urlopen

VERSION = '2.6.2'
SHA256 = 'cb0a04c08e3ba5405033d1e7adfdeb10eaf7bbed4146e5c7e8dfb54a71d2f127'
URL = 'https://codeload.github.com/picrust/picrust2/tar.gz/refs/tags/v' + VERSION


def digest(path):
    sha = hashlib.sha256()
    with path.open('rb') as source:
        for block in iter(lambda: source.read(1024 * 1024), b''):
            sha.update(block)
    return sha.hexdigest()


def verify(root):
    for domain, prefix in [('bacteria', 'bac'), ('archaea', 'arc')]:
        base = root / domain / (prefix + '_ref')
        for suffix in ['tre', 'hmm', 'model']:
            if not (base / (prefix + '_ref.' + suffix)).is_file():
                raise RuntimeError('Missing PICRUSt2 reference: ' + str(base))
        if not any((base / (prefix + '_ref.' + ext)).is_file() for ext in ['fna', 'fna.gz', 'fasta', 'fasta.gz']):
            raise RuntimeError('Missing PICRUSt2 reference FASTA: ' + str(base))
        for name in ['ec.txt.gz', '16S.txt.gz']:
            if not (root / domain / name).is_file():
                raise RuntimeError('Missing PICRUSt2 trait reference: ' + str(root / domain / name))
    for name in ['ec_level4_to_metacyc_rxn_new.tsv', 'metacyc_pathways_structured_filtered_v24.txt']:
        if not (root / 'pathway_mapfiles' / name).is_file():
            raise RuntimeError('Missing PICRUSt2 pathway map: ' + name)


def main():
    package = Path(importlib.util.find_spec('picrust2').origin).parent
    destination = package / 'default_files'
    try:
        verify(destination)
    except RuntimeError:
        with tempfile.TemporaryDirectory() as temporary:
            archive = Path(temporary) / 'picrust2.tar.gz'
            cached = Path(os.getenv('PICRUST2_SOURCE_ARCHIVE', '/tmp/picrust2-2.6.2.tar.gz'))
            if cached.is_file() and digest(cached) == SHA256:
                shutil.copyfile(cached, archive)
            else:
                for attempt in range(3):
                    try:
                        with urlopen(URL, timeout=120) as source, archive.open('wb') as target:
                            shutil.copyfileobj(source, target, 1024 * 1024)
                        if digest(archive) != SHA256:
                            raise RuntimeError('PICRUSt2 reference archive checksum mismatch')
                        break
                    except Exception:
                        if attempt == 2:
                            raise
                        time.sleep(3)
            prefix = 'picrust2-' + VERSION + '/picrust2/default_files/'
            staging = package / 'default_files.installing'
            shutil.rmtree(staging, ignore_errors=True)
            staging.mkdir()
            with tarfile.open(archive, 'r:gz') as source:
                for member in source:
                    if not member.name.startswith(prefix):
                        continue
                    relative = Path(member.name[len(prefix):])
                    if relative.is_absolute() or '..' in relative.parts:
                        raise RuntimeError('Unsafe archive path')
                    target = staging / relative
                    if member.isdir():
                        target.mkdir(parents=True, exist_ok=True)
                    elif member.isfile():
                        target.parent.mkdir(parents=True, exist_ok=True)
                        with source.extractfile(member) as data, target.open('wb') as output:
                            shutil.copyfileobj(data, output)
            verify(staging)
            shutil.rmtree(destination, ignore_errors=True)
            staging.rename(destination)
    marker = Path(os.getenv('PICRUST2_REFERENCE_MARKER', '/usr/local/share/picrust2-references.ready'))
    marker.parent.mkdir(parents=True, exist_ok=True)
    marker.write_text(VERSION + '\n' + SHA256 + '\n')
    print('PICRUSt2 reference data verified', flush=True)


if __name__ == '__main__':
    main()
