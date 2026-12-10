"""Integration with the optional GBM targeted-search response reader."""
import sys

import astropy.units as u
from astropy.coordinates import CartesianRepresentation, SkyCoord
from astropy.time import Time
from astropy.utils import iers
import numpy as np
import pytest

from gdt.core.coords import Quaternion, SpacecraftFrame
from gdt.core.localization import SkyGridLocalLocTable


@pytest.mark.parametrize(('azimuth', 'zenith', 'offset'), [
    (357.5, 130., 5.),  # halfway between files at 355 and 0 degrees
    (16., 130., 3.),    # 80% of the 15-degree file and 20% of the 20-degree file
    (16., 90., None),   # outside the supported Earth zenith range
])
def test_targeted_search_calibrations(tmp_path, azimuth, zenith, offset):
    pytest.importorskip('response', reason='requires the gamma-ray-targeted-search checkout')
    from utils import SkyGrid

    # Distinct rates on each template, sky row, channel and detector.
    template, row, channel, detector = np.ogrid[:2, :SkyGrid(5).size, :3, :2]
    direct = 1 + 10 * template + row % 7 + 2 * channel + detector
    (tmp_path / 'direct').mkdir()
    np.save(tmp_path / 'direct' / 'nai.npy', direct)
    atmo = tmp_path / 'atmo_nai'
    atmo.mkdir()
    for angle, addition in [(0, 1), (15, 2), (20, 7), (355, 9)]:
        np.save(atmo / f'atmrates_az{angle}_zen130.npy', 2 * direct + addition)
    original_files = set(atmo.iterdir())

    # With an identity attitude, the geocenter points opposite the satellite
    # position in the specified azimuth and zenith.
    earth = SkyCoord(azimuth * u.deg, (90 - zenith) * u.deg)
    position = CartesianRepresentation(-earth.cartesian.xyz * 6900 * u.km)
    frame = SpacecraftFrame(obsgeoloc=position, obstime=Time('2016-04-08'),
                            quaternion=Quaternion([0., 0., 0., 1.]))
    masks = {'n1': np.array([[True, False, True]]), 'n0': np.eye(3, dtype=bool)}
    amplitude = 2 * u.ph / (u.cm**2 * u.s)
    scattered = np.zeros_like(direct) if offset is None else 2 * direct + offset
    with iers.conf.set_temp('auto_download', False):
        for component, values in [('direct', direct), ('atmospheric', scattered),
                                  ('combined', direct + scattered)]:
            table = SkyGridLocalLocTable.open_targeted_search(
                tmp_path, frame=frame, detectors=['n1', 'n0'], template_index=1,
                template_name='normal', amplitude=amplitude, channel_masks=masks,
                component=component)
            assert table.detectors == ('n1', 'n0')
            assert table.template_name == 'normal' and table.amplitude == amplitude
            np.testing.assert_allclose([table.directions.az.deg[2], table.directions.el.deg[2]],
                                       [60., 85.])
            np.testing.assert_allclose(table.rates['n0'], values[1, :, :, 0])
            grouped = values[1, :, 0, 1] + values[1, :, 2, 1]
            np.testing.assert_allclose(table.rates['n1'][:, 0], grouped)
            if component == 'direct':
                counts = table.expected_counts(table.directions[2], frames=frame, exposures=2 * u.s)
                np.testing.assert_allclose(counts['n1'], [[64.]])
    assert set(atmo.iterdir()) == original_files


def test_targeted_reader_is_optional(monkeypatch, tmp_path):
    monkeypatch.setitem(sys.modules, 'response', None)
    with pytest.raises(ImportError, match='gamma-ray-targeted-search'):
        SkyGridLocalLocTable.open_targeted_search(
            tmp_path, frame=SpacecraftFrame(), detectors=['n1'], template_index=0,
            template_name='normal', amplitude=1.)
