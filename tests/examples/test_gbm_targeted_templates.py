"""Offline checks for the GBM file/coordinate conventions in the example."""
from importlib.util import module_from_spec, spec_from_file_location
import io
from pathlib import Path
import tarfile

import astropy.units as u
import numpy as np
import pytest

from gdt.core.coords import SpacecraftFrame

example_path = Path(__file__).resolve().parents[2] / 'docs/examples/gbm_targeted_templates.py'
spec = spec_from_file_location('gbm_targeted_templates', example_path)
example = module_from_spec(spec)
spec.loader.exec_module(example)


def test_published_sky_row_and_poles():
    coords = example.native_grid(SpacecraftFrame())
    assert len(coords) == 1634
    np.testing.assert_allclose(coords.el.deg[[0, -1]], [90., -90.])
    # The template README identifies sample 678 as az=195.4, zen=80 deg.
    assert coords.az.deg[678] == pytest.approx(195.4, abs=0.05)
    assert coords.el.deg[678] == pytest.approx(10.0)


@pytest.mark.parametrize('azimuth,zenith,expected', [
    (-2.5, 130, (355, 0, 0.5)), (360., 125, (0, 5, 0)), (15, 135, (15, 20, 0)),
])
def test_atmospheric_bracket(azimuth, zenith, expected):
    assert example.atmospheric_bracket(azimuth*u.deg, zenith*u.deg) == expected


@pytest.mark.parametrize('zenith', [124.999, 135.001])
def test_atmospheric_coverage(zenith):
    assert example.atmospheric_bracket(20*u.deg, zenith*u.deg) is None


def test_archive_template_channel_detector_order_and_interpolation(tmp_path):
    # Impulses have different values at one row, measured channel and detector.
    # The other template, two excluded channels and neighboring detector each
    # carry sentinels which let us detect accidental axis/selection changes.
    archive = tmp_path / 'templates.tar.gz'
    members = {'templates/GBM/direct/nai.npy': 15,
               'templates/GBM/atmo_nai/atmrates_az355_zen130.npy': 3,
               'templates/GBM/atmo_nai/atmrates_az0_zen130.npy': 7}
    with tarfile.open(archive, 'w:gz') as tar:
        for path, value in members.items():
            table = np.zeros((4, 1634, 8, 12), dtype='uint8')
            table[1, 678, 4, 3] = value
            table[2, 678, 4, 3] = 110
            table[1, 678, [0,7], 3] = 120
            table[1, 678, 2, 4] = 130
            out = io.BytesIO()
            np.save(out, table)
            info = tarfile.TarInfo(path)
            info.size = out.tell()
            out.seek(0)
            tar.addfile(info, out)

    coords = example.native_grid(SpacecraftFrame())
    direct = example.direct_response(archive, coords)
    scattered = example.atmospheric_response(archive, coords, 358.75*u.deg, 130*u.deg)
    np.testing.assert_array_equal(direct.get_rates(coords[678])['n3'], [0, 0, 0, 15, 0, 0])
    np.testing.assert_array_equal(scattered.get_rates(coords[678])['n3'], [0, 0, 0, 6, 0, 0])
    assert scattered.amplitude == direct.amplitude == 1*u.ph/(u.cm**2*u.s)
    with pytest.raises(ValueError, match='zenith'):
        example.atmospheric_response(archive, coords, 42*u.deg, 140*u.deg)

    _, combined = example.response_tables(archive, coords, 358.75*u.deg, 130*u.deg)
    np.testing.assert_array_equal(combined.get_rates(coords[678])['n3'], [0, 0, 0, 21, 0, 0])
    outside, fallback = example.response_tables(archive, coords, 42*u.deg, 140*u.deg)
    assert fallback is outside
    np.testing.assert_array_equal(outside.rates['n3'], direct.rates['n3'])
