import astropy.units as u
from astropy.coordinates import SkyCoord
import h5py
import healpy as hp
from histpy import Histogram
import numpy as np
from numpy.testing import assert_allclose
import pytest

from gdt.core.coords import SpacecraftFrame
from gdt.core.data_primitives import ResponseMatrix
from gdt.core.response import Rsp
from gdt.core.response.instrument import InstrumentResponse
from gdt.core.spectra.functions import GaussLine, Mono, PowerLaw


def create_catalog(path, scheme):
    nside = 2
    with h5py.File(path, 'w') as stream:
        stream.attrs['nside'] = nside
        if scheme is not None:
            key = 'nested' if isinstance(scheme, bool) else 'scheme'
            stream.attrs[key] = scheme
        for detector, channels in [('east', [10, 20, 30]), ('west', [10, 30])]:
            shape = (hp.nside2npix(nside), 2, len(channels) - 1)
            data = stream.create_dataset(detector, data=np.arange(np.prod(shape)).reshape(shape) + 1.)
            data.attrs.update(photon_energy_binning=[1., 4., 16.], energy_channels_binning=channels)


@pytest.mark.parametrize('scheme,nested', [(None, False), ('RING', False), (True, True), ('NESTED', True)])
def test_catalog_axes_pixel_and_interpolation(tmp_path, scheme, nested):
    path = tmp_path / 'catalog.h5'
    create_catalog(path, scheme)
    direction = SkyCoord(az=38 * u.deg, el=26 * u.deg, frame=SpacecraftFrame())
    with InstrumentResponse.open(path) as catalog:
        assert catalog.ordering == ('nested' if nested else 'ring')
        assert catalog.detectors == ('east', 'west')
        pix = hp.ang2pix(2, 38, 26, lonlat=True, nest=nested)
        expected = np.arange(4).reshape(2, 2) + 4 * pix + 1
        assert_allclose(catalog.get_drm('east', coords=direction, interp=False).matrix, expected)
        pixels, weights = hp.get_interp_weights(2, 38, 26, lonlat=True, nest=nested)
        blended = np.arange(4).reshape(2, 2) + 4 * weights.dot(pixels) + 1
        assert_allclose(catalog.get_drm('east', coords=direction).matrix, blended)
        assert catalog.get_drm('west', pix=0).matrix.shape == (2, 1)
        energy, chan = catalog.energy_edges('east')
        assert_allclose(energy.to_value(u.keV), [1, 4, 16])
        assert_allclose(chan.to_value(u.keV), [10, 20, 30])
        for det in catalog.detectors:
            assert catalog.ebounds(det).as_list() == catalog.get_drm(det, pix=0).ebounds.as_list()
        assert_allclose(catalog.effective_area('east', 4*u.keV, coords=direction, channel=0).value,
                        blended[:, 0].mean())
        with pytest.raises(ValueError):
            catalog.get_drm('west', pix=-1)
        with pytest.raises(ValueError):
            catalog.get_drm('east', coords=SkyCoord(0*u.deg, 0*u.deg))


def test_integrated_folding_preserves_rsp_default_and_matches_catalog(tmp_path):
    # For index -1, the exact integral is log(4); at the geometric centroid
    # the rectangle rule deliberately gives 1.5. This catches a silent swap.
    model = PowerLaw()
    params = (1., -1., 1.)
    path = tmp_path / 'catalog.h5'
    create_catalog(path, None)
    mask = {'east': np.array([[True, True]])}
    with InstrumentResponse.open(path) as catalog:
        drm = catalog.get_drm('east', pix=1)
        rsp = Rsp.from_data(drm)
        expected = drm.matrix.sum(axis=0)
        assert_allclose(drm.fold_spectrum(model.fit_eval, params[:2]),
                        expected * 150.)  # default pivot 100 keV for fit_eval
        assert_allclose(drm.fold_spectrum(model, params), expected * 1.5)
        assert_allclose(rsp.fold_spectrum(model.eval, params, exposure=2.).counts, 3 * expected)
        for method, factor in [('integral', np.log(4)), ('centroid', 1.5)]:
            table = catalog.fold_spectrum(model, params, method=method, channel_masks=mask)
            folded = drm.fold_spectrum(model, params, method=method)
            assert_allclose(folded, expected * factor, rtol=1e-6)
            assert_allclose(table.rates['east'][1], folded.sum())
            assert_allclose(rsp.fold_spectrum(model.eval, params, channel_mask=[False, True],
                                               exposure=2., method=method).counts,
                            [2 * folded[1]], rtol=1e-6)
        with pytest.raises(ValueError, match='method'):
            drm.fold_spectrum(model, params, method='other')


def test_line_integral_through_rsp_with_bound_evaluators():
    # A line centered on the common edge puts half its flux in each channel.
    matrix = ResponseMatrix(np.eye(2), [50., 100.], [100., 200.], [1., 2.], [2., 3.])
    rsp = Rsp.from_data(matrix)
    line = GaussLine()
    line.free = [True, False, True]
    line.default_values = [1., 100., .1]
    for spectrum, params in [(line, [1., 100., .1]), (line.eval, [1., 100., .1]),
                             (line.fit_eval, [1., .1])]:
        result = rsp.fold_spectrum(spectrum, params, method='integral')
        assert_allclose(result.counts, [.5, .5], rtol=1e-12)


def test_mono_fold_through_drm_rsp_and_catalog(tmp_path):
    path = tmp_path / 'catalog.h5'
    create_catalog(path, None)
    line = Mono()
    line.default_values = [1., 4.]  # second incident bin starts at 4 keV
    with InstrumentResponse.open(path) as catalog:
        drm = catalog.get_drm('east', pix=1)
        expected = 3 * drm.matrix[1]
        rsp = Rsp.from_data(drm)
        for model, params in [(line, [3.]), (line.eval, [3., 4.]), (line.fit_eval, [3.])]:
            for method in ['centroid', 'integral']:
                assert_allclose(drm.fold_spectrum(model, params, method=method), expected)
                assert_allclose(rsp.fold_spectrum(model, params, exposure=2, method=method).counts,
                                2 * expected)
                table = catalog.fold_spectrum(model, params, method=method)
                assert_allclose(table.rates['east'][1], expected)


def test_integral_preserves_custom_fit_callback():
    class ScaledPowerLaw(PowerLaw):
        def fit_eval(self, params, x):
            return 2 * super().fit_eval(params, x)

    matrix = ResponseMatrix(np.eye(2), [50., 100.], [100., 200.], [1., 2.], [2., 3.])
    model = ScaledPowerLaw()
    rates = matrix.fold_spectrum(model.fit_eval, [1., 0.], method='integral')
    assert_allclose(rates, [100., 200.])


def test_assemble_histpy_files_and_recover_after_axis_error(tmp_path):
    files = []
    for pixel in range(12):
        path = tmp_path / f'pix{pixel}.h5'
        h = Histogram([u.Quantity([1, 4, 9], u.keV), u.Quantity([10, 20], u.keV)],
                      contents=np.full((2, 1), 100 + pixel) * u.mm**2,
                      labels=['energy', 'channels'])
        h.write(path, name='detector-X')
        files.append(path)
    destination = tmp_path / 'catalog.h5'
    restored = InstrumentResponse.read_drm(files[4], 'detector-X')
    assert isinstance(restored, ResponseMatrix)
    assert_allclose(restored.matrix, 1.04)
    with InstrumentResponse.from_drm_files(files, destination) as catalog:
        assert_allclose(catalog.get_drm('detector-X', pix=4).matrix, 1.04)
    with pytest.raises(FileExistsError):
        InstrumentResponse.from_drm_files(files, destination)
    bad = Histogram([[1, 4, 8], [10, 20]], contents=np.ones((2, 1)), labels=['energy', 'channels'])
    bad.write(files[-1], name='detector-X', overwrite=True)
    failed = tmp_path / 'failed.h5'
    with pytest.raises(ValueError, match='edges'):
        InstrumentResponse.from_drm_files(files, failed)
    assert not failed.exists()


def test_incident_bins_positive_but_recorded_edges_can_start_at_zero(tmp_path):
    path = tmp_path / 'catalog.h5'
    create_catalog(path, 'ring')
    with h5py.File(path, 'r+') as stream:
        stream['east'].attrs['energy_channels_binning'] = [0, 20, 30]
    with InstrumentResponse.open(path) as catalog:
        assert catalog.energy_edges('east')[1][0] == 0 * u.keV
    with h5py.File(path, 'r+') as stream:
        stream['east'].attrs['photon_energy_binning'] = [0, 4, 16]
    with pytest.raises(ValueError, match='positive'):
        InstrumentResponse.open(path)


def test_catalog_nside_must_match_the_stored_sky_grid(tmp_path):
    path = tmp_path / 'catalog.h5'
    create_catalog(path, 'ring')  # 48 pixels
    with h5py.File(path, 'r+') as stream:
        stream.attrs['nside'] = 1
    with pytest.raises(ValueError):
        InstrumentResponse.open(path)


def test_shared_energy_axis_integrated_once(tmp_path):
    class CountingPowerLaw(PowerLaw):
        calls = 0

        def integrate(self, params, erange, **kwargs):
            self.calls += 1
            return super().integrate(params, erange, **kwargs)

    model = CountingPowerLaw()
    path = tmp_path / 'catalog.h5'
    create_catalog(path, 'ring')
    with InstrumentResponse.open(path) as catalog:
        table = catalog.fold_spectrum(model, [1, -2, 1])
    assert len(table.detectors) == 2
    assert model.calls == 2  # two incident bins shared by every detector
