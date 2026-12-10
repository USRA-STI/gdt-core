"""Offline checks for the response tutorial's verified NASA data cache."""
import hashlib
from importlib.util import module_from_spec, spec_from_file_location
import io
from pathlib import Path
import tarfile

import pytest

example_path = Path(__file__).resolve().parents[2] / 'docs/examples/gbm_example_data.py'
spec = spec_from_file_location('gbm_example_data', example_path)
example = module_from_spec(spec)
spec.loader.exec_module(example)


def test_verified_download_and_cached_checksum(tmp_path, monkeypatch):
    content = b'verified example'
    filename = 'catalog.fit'
    digest = hashlib.sha256(content).hexdigest()
    (tmp_path / 'gbm_160408268.sha256').write_text(f'{digest}  {filename}\n')
    monkeypatch.setattr(example, '__file__', str(tmp_path / 'gbm_example_data.py'))
    monkeypatch.setattr(example, 'urlopen', lambda url, timeout: io.BytesIO(content))
    cache = tmp_path / 'cache'
    downloaded = example.example_files(cache)[filename]
    assert downloaded.read_bytes() == content

    monkeypatch.setattr(example, 'urlopen', lambda *a, **kw: pytest.fail('unexpected download'))
    assert example.example_files(cache)[filename] == downloaded
    downloaded.write_bytes(b'bad copy')
    with pytest.raises(ValueError, match='Checksum mismatch'):
        example.example_files(cache)


def make_archive(path, names):
    with tarfile.open(path, 'w:gz') as package:
        for name in names:
            data = name.encode()
            entry = tarfile.TarInfo(name)
            entry.size = len(data)
            package.addfile(entry, io.BytesIO(data))


def test_unpack_templates_reuses_published_tree(tmp_path, monkeypatch):
    archive = tmp_path / 'templates.tar.gz'
    member = 'templates/GBM/response-directory/arbitrary-file.npy'
    make_archive(archive, [member, 'templates/README.txt'])
    directory = example.unpack_templates(archive)
    assert (directory / 'response-directory/arbitrary-file.npy').read_bytes() == member.encode()
    assert not (directory / 'README.txt').exists()

    monkeypatch.setattr(tarfile, 'open', lambda *a, **kw: pytest.fail('unexpected unpack'))
    assert example.unpack_templates(archive) == directory


def test_unsafe_archive_is_not_published(tmp_path):
    archive = tmp_path / 'templates.tar.gz'
    make_archive(archive, ['templates/GBM/valid', 'templates/GBM/../../../outside'])
    with pytest.raises(tarfile.FilterError):
        example.unpack_templates(archive)
    assert not (tmp_path / 'outside').exists()
    assert not (tmp_path / 'gbm-response-templates').exists()
