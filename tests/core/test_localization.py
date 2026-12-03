import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.time import TimeDelta
import h5py
import healpy as hp
import numpy as np
from numpy.testing import assert_allclose
import pytest
from scipy.optimize import minimize_scalar
from scipy.stats import poisson

from gdt.core.coords import Quaternion, SpacecraftFrame
from gdt.core.localization import (HealpixLocalLocTable, LocalizationResult,
                                   SkyGridLocalLocTable, localize, profile_likelihood)


def attitude(angle=0.):
    return SpacecraftFrame(quaternion=Quaternion([0, 0, np.sin(angle / 2), np.cos(angle / 2)]))


def native_grid():
    return SkyCoord(az=[359., 90., 180., 270.] * u.deg, el=np.zeros(4)*u.deg,
                    frame=SpacecraftFrame())


def test_native_grouped_files_and_duration(tmp_path):
    a = np.arange(2 * 4 * 3 * 2).reshape(2, 4, 3, 2).astype(float)
    b = (a + 100)[:, :, :2, :]
    for group, array in [('A', a), ('B', b)]:
        np.save(tmp_path / f'{group}.npy', array)
    detectors = {'one': ('A', 1), 'two': ('B', 0)}
    masks = {'one': np.array([[True, False, True]]), 'two': np.eye(2, dtype=bool)}
    table = SkyGridLocalLocTable.from_npy(
        {k: tmp_path / f'{k}.npy' for k in ('A', 'B')}, detector_map=detectors,
        directions=native_grid(), template_index=1, template_name='fixed spectrum',
        amplitude=2 * u.ph / (u.cm**2 * u.s), channel_masks=masks)
    assert_allclose(table.rates['one'][:, 0], a[1, :, 0, 1] + a[1, :, 2, 1])
    assert_allclose(table.rates['two'], b[1, :, :, 0])
    sky = SkyCoord(0*u.deg, 0*u.deg)
    # A 90-degree spacecraft roll moves this fixed sky source to local 270.
    summed = table.expected_counts(sky, frames=[attitude(), attitude(np.pi / 2)],
                                   exposures={'one': [2, 3]*u.s, 'two': TimeDelta([1, 4], format='sec')})
    for det, dt in [('one', [2, 3]), ('two', [1, 4])]:
        assert_allclose(summed[det][0], np.array(dt) @ table.rates[det][[0, 3]])
    # Reference rates integrated over three seconds equal a unit-fluence
    # response applied to a reference photon fluence of six ph/cm².
    counts = table.expected_counts(sky, frames=attitude(), exposures=3*u.s)['one'][0]
    per_unit_fluence = table.rates['one'][0] * u.ct/u.s / table.amplitude
    assert_allclose(counts, (per_unit_fluence * (6*u.ph/u.cm**2)).to_value(u.ct))
    fluence = 6 * u.ph / u.cm**2
    for wall_duration in [3., 6.] * u.s:
        flux_scale = (fluence / wall_duration / table.amplitude).to_value(u.one)
        same_counts = table.expected_counts(sky, frames=attitude(), exposures=wall_duration)
        assert_allclose(flux_scale * same_counts['one'][0], counts)
    with pytest.raises(ValueError, match='reference flux'):
        SkyGridLocalLocTable(native_grid(), table.rates, template_name='test', amplitude=fluence)
    with pytest.raises(ValueError, match='exposure'):
        table.expected_counts(sky, frames=[attitude(), attitude()], exposures=[3.])


def test_integer_grouped_rates_do_not_wrap(tmp_path):
    original = np.full((1, 4, 2, 1), 200, dtype=np.uint8)
    path = tmp_path / 'integer.npy'
    np.save(path, original)
    table = SkyGridLocalLocTable.from_npy(
        {'group': path}, detector_map={'det': ('group', 0)}, directions=native_grid(),
        template_index=0, template_name='test', amplitude=1,
        channel_masks={'det': np.array([[True, True]])})
    assert_allclose(table.rates['det'], 400.)


def test_rate_table_legacy_hdf5_roundtrip(tmp_path):
    matrix = np.arange(24.).reshape(12, 2)
    src = tmp_path/'old.h5'
    with h5py.File(src, 'w') as stream:
        group = stream.create_group('LocalLocTable')
        group.attrs['nside'] = 1
        sub = group.create_group('X')
        sub['rates'] = matrix
        sub['channel_mask'] = np.eye(2, dtype=bool)
    old = HealpixLocalLocTable.open(src, template_name='example', amplitude=3*u.ph/(u.cm**2*u.s))
    assert old.ordering == 'ring'
    destination = tmp_path/'new.h5'
    old.write(destination)
    other = HealpixLocalLocTable.open(destination)
    assert other.template_name == old.template_name
    assert other.amplitude == old.amplitude
    assert_allclose(other.rates['X'], matrix)
    assert_allclose(other.channel_masks['X'], np.eye(2, dtype=bool))
    with pytest.raises(ValueError):
        other.write(destination)
    assert_allclose(HealpixLocalLocTable.open(destination).rates['X'], matrix)


def test_poisson_profile_matches_independent_scalar_maximum():
    counts = {'east': [0., 16., 7.], 'west': [2.]}
    bkg = {'east': [0., 4., 1.], 'west': [7.]}
    pattern = np.array([[0., 2., 5., 1.], [3., 4., 1., 2.], [0., 0., 0., 0.]])
    expected = {'east': pattern[:, :3], 'west': pattern[:, 3:]}
    loglike, null, scale = profile_likelihood(expected, counts, bkg)
    data = np.concatenate(list(counts.values()))
    back = np.concatenate(list(bkg.values()))
    assert_allclose(null, poisson.logpmf(data, back).sum())
    for i, source in enumerate(pattern[:2]):
        def nll(a):
            return -poisson.logpmf(data, back + a * source).sum()
        reference = minimize_scalar(nll, bounds=(0., 50.), method='bounded')
        assert_allclose(scale[i], reference.x, rtol=1e-5)
        assert_allclose(loglike[i], -reference.fun, rtol=1e-10)
    assert np.isnan(scale[-1]) and loglike[-1] == pytest.approx(null)
    ll, null, scales = profile_likelihood({'A': [[1.], [0.]]}, {'A': [3.]}, {'A': [0.]})
    assert null == -np.inf and ll[1] == -np.inf
    assert_allclose(scales, [3., np.nan])
    assert_allclose(ll[0], poisson.logpmf(3, 3))


def test_healpix_injection_and_prior():
    nside = 2
    n = hp.nside2npix(nside)
    pix = np.arange(n)
    theta, phi = hp.pix2ang(nside, pix)
    xyz = np.asarray(hp.ang2vec(theta, phi))
    rates = {'A': 2 + xyz, 'B': 2 - xyz}
    table = HealpixLocalLocTable.from_data(rates, template_name='test', amplitude=5)
    exposure = 2.5 * u.s
    index = 11
    bkg = {det: np.full(3, 4.) for det in rates}
    counts = {det: bkg[det] + 30*r[index]*exposure.value for det, r in rates.items()}
    result = localize(table, counts, bkg, frames=attitude(), exposures=exposure, nside=nside)
    assert np.argmax(result.ts) == index
    assert np.argmax(result.probability.prob) == index
    assert_allclose(result.scale[index], 30., rtol=1e-10)
    assert_allclose(result.amplitude[index].value, 150.)
    assert result.probability.prob.sum() == pytest.approx(1)
    assert result.ts_area().to_value(u.deg**2) >= result.probability.pixel_area
    prior = np.zeros(n)
    prior[7] = 1.
    masked = LocalizationResult.from_table(table, counts, bkg, frames=attitude(),
                                           exposures=exposure, nside=nside, prior=prior)
    assert np.argmax(masked.probability.prob) == 7
    assert masked.credible_area(0.9).to_value(u.deg**2) == pytest.approx(result.probability.pixel_area)
    assert masked.credible_area(1.0) == masked.credible_area(0.9)
    assert_allclose(masked.probability.prob[pix != 7], 0)
    assert masked.best_position.separation(masked.best_fit_position).deg > 1


def test_flat_direction_keeps_null_likelihood_on_map():
    lon, lat = hp.pix2ang(1, np.arange(12), lonlat=True)
    positions = SkyCoord(az=lon*u.deg, el=lat*u.deg, frame=SpacecraftFrame())
    rates = np.ones((12, 1))
    rates[0] = 0.
    table = SkyGridLocalLocTable.from_data(positions, {'X': rates},
                                           template_name='test', amplitude=1.)
    result = localize(table, {'X': [3]}, {'X': [3]}, frames=attitude(), exposures=1., nside=1)
    assert np.isnan(result.scale[0])
    assert_allclose(result.scale[1:], 0.)
    assert_allclose(result.ts, 0.)
    assert_allclose(result.probability.prob, np.full(12, 1/12))
