"""Verified NASA data files for the GRB 160408A localization tutorial."""

import hashlib
from pathlib import Path
import shutil
import tarfile
import tempfile
from urllib.request import urlopen

BURST = '160408268'
ARCHIVE_URL = 'https://fermi.gsfc.nasa.gov/ssc/data/analysis/gbm/templates.tar.gz'
DATA_URL = f'https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/bursts/2016/bn{BURST}/current/'
TRIGDAT = f'glg_trigdat_all_bn{BURST}_v02.fit'
TCAT = f'glg_tcat_all_bn{BURST}_v01.fit'
BCAT = f'glg_bcat_all_bn{BURST}_v02.fit'


def example_files(directory):
    """Download pinned files on first use and verify existing files on each run."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    manifest = Path(__file__).with_name('gbm_160408268.sha256')
    result = {}
    for record in manifest.read_text().splitlines():
        digest, name = record.split()
        target = directory / name
        if not target.exists():
            url = ARCHIVE_URL if name == 'templates.tar.gz' else DATA_URL + name
            with tempfile.NamedTemporaryFile(dir=directory, delete=False) as tmp:
                tmp_path = Path(tmp.name)
                try:
                    with urlopen(url, timeout=120) as response:
                        shutil.copyfileobj(response, tmp)
                    tmp.close()
                    _verify(tmp_path, digest)
                    tmp_path.replace(target)
                finally:
                    tmp_path.unlink(missing_ok=True)
        else:
            _verify(target, digest)
        result[name] = target
    return result


def _verify(path, expected):
    with path.open('rb') as stream:
        digest = hashlib.file_digest(stream, 'sha256').hexdigest()
    if digest != expected:
        raise ValueError(f'Checksum mismatch for {path}: expected {expected}, found {digest}')


def unpack_templates(archive):
    """Return a reusable template directory from the verified NASA archive."""
    archive = Path(archive)
    directory = archive.parent / 'gbm-response-templates'
    if directory.is_dir():
        return directory

    # Publish only a complete extraction. Read regular files beneath the GBM
    # directory, and let tarfile's data filter check paths before each write.
    with tempfile.TemporaryDirectory(dir=archive.parent) as tmp:
        with tarfile.open(archive, 'r|gz') as package:
            files = (entry for entry in package if entry.isfile() and
                     entry.name.startswith('templates/GBM/'))
            package.extractall(tmp, members=files, filter='data')
        source = Path(tmp) / 'templates' / 'GBM'
        if not source.is_dir():
            raise ValueError(f'No GBM templates in {archive}')
        try:
            source.rename(directory)
        except OSError:
            # Another notebook may have finished extracting the same archive.
            if not directory.is_dir():
                raise
    return directory
