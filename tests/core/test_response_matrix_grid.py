import astropy.units as u
from astropy.coordinates import SkyCoord
import h5py
import healpy as hp
import numpy as np
from numpy.testing import assert_allclose
import pytest

from gdt.core import data_primitives, response
from gdt.core.coords import SpacecraftFrame
from gdt.core.data_primitives import ResponseMatrix, ResponseMatrixGrid
from gdt.core.localization import HealpixLocalLocTable
from gdt.core.response import Rsp, Rsp2
from gdt.core.response.instrument import InstrumentResponse
from gdt.core.spectra.functions import PowerLaw


def test_public_grid_and_file_reader():
    assert {ResponseMatrix.__name__, ResponseMatrixGrid.__name__} <= set(data_primitives.__all__)
    assert {Rsp.__name__, Rsp2.__name__} <= set(response.__all__)
    assert not hasattr(response, 'ResponseMatrixGrid')
    assert not hasattr(response, 'InstrumentResponse')
    assert not any(hasattr(ResponseMatrixGrid, name) for name in ('open', 'close', 'from_drm_files'))


def test_detectors_with_different_axes_in_memory_and_on_disk(tmp_path):
    nside = 2
    npix = hp.nside2npix(nside)
    areas = {'east': np.arange(npix * 6).reshape(npix, 2, 3) + 1.,
             'west': np.arange(npix * 3).reshape(npix, 3, 1) + 10.}
    photon = {'east': [2., 4., 16.], 'west': [5., 10., 50., 150.]}
    channel = {'east': [0., 5., 12., 30.], 'west': [8., 80.]}
    masks = {'east': np.array([[True, False, True], [False, True, False]]),
             'west': np.array([[True]])}
    path = tmp_path / 'catalog.h5'
    with h5py.File(path, 'w') as stream:
        stream.attrs.update(nside=nside, scheme='NESTED')
        for det in areas:
            data = stream.create_dataset(det, data=areas[det])
            data.attrs.update(photon_energy_binning=photon[det], energy_channels_binning=channel[det])

    # Store the same physical quantities using different units in memory.
    memory = ResponseMatrixGrid.from_data(
        {det: (value * u.cm**2).to(u.mm**2) for det, value in areas.items()},
        {det: (value * u.keV).to(u.MeV) for det, value in photon.items()},
        {det: (value * u.keV).to(u.eV) for det, value in channel.items()},
        ordering='NESTED',
    )
    direction = SkyCoord(az=38*u.deg, el=26*u.deg, frame=SpacecraftFrame())
    neighbors, weights = hp.get_interp_weights(nside, 38., 26., lonlat=True, nest=True)
    with InstrumentResponse.open(path) as catalog:
        assert isinstance(catalog.grid, ResponseMatrixGrid)
        products = []
        for grid in (memory, catalog.grid, catalog):
            assert grid.nside == nside and grid.npix == npix and grid.nested
            assert grid.detectors == ('east', 'west')
            drms = {}
            for det in grid.detectors:
                incident, recorded = grid.energy_edges(det)
                assert_allclose(incident.to_value(u.keV), photon[det])
                assert_allclose(recorded.to_value(u.keV), channel[det])
                expected_bounds = list(zip(channel[det][:-1], channel[det][1:]))
                assert_allclose(grid.ebounds(det).as_list(), expected_bounds)
                assert_allclose(grid.get_drm(det, pix=7).matrix, areas[det][7])
                drms[det] = grid.get_drm(det, coords=direction)
                center = np.sqrt(photon[det][0] * photon[det][1]) * u.keV
                assert_allclose(grid.effective_area(det, center, coords=direction).to_value(u.cm**2),
                                drms[det].matrix[0].sum())
            # A flat unit photon spectrum weights each row by its incident bin width.
            table = grid.fold_spectrum(PowerLaw(), [1., 0., 1.], channel_masks=masks,
                                       template_name='flat')
            products.append((drms, table))

    # Directional DRMs and pre-folded sky tables own their data after the file closes.
    for drms, table in products:
        assert isinstance(table, HealpixLocalLocTable)
        assert table.template_name == 'flat' and table.ordering == 'nested'
        for det in areas:
            expected_drm = np.einsum('p,pij->ij', weights, areas[det][neighbors])
            assert isinstance(drms[det], ResponseMatrix)
            assert_allclose(drms[det].matrix, expected_drm)
            expected_rates = np.einsum('pic,i->pc', areas[det], np.diff(photon[det]))
            assert_allclose(table.rates[det], expected_rates @ masks[det].T)
    assert_allclose(memory.get_drm('west', pix=9).matrix, areas['west'][9])


def test_in_memory_grid_owns_its_input_arrays():
    areas = np.full((12, 1, 1), 5.)
    incident = np.array([10., 40.])
    grid = ResponseMatrixGrid.from_data({'A': areas}, {'A': incident}, {'A': [0., 8.]})
    areas.fill(0.)
    incident[:] = [1., 2.]
    assert_allclose(grid.get_drm('A', pix=0).matrix, [[5.]])
    assert_allclose(grid.energy_edges('A')[0].to_value(u.keV), [10., 40.])


def test_file_grid_reads_only_the_requested_matrices(tmp_path, monkeypatch):
    # The fill value creates a logical 22.5 MiB detector without allocating it on disk.
    path = tmp_path / 'large.h5'
    nside = 16
    shape = (hp.nside2npix(nside), 48, 20)
    with h5py.File(path, 'w') as stream:
        stream.attrs['nside'] = nside
        for det in ('selected', 'unused'):
            ds = stream.create_dataset(det, shape, dtype='f8', fillvalue=1.)
            ds.attrs.update(photon_energy_binning=np.arange(1, 50),
                            energy_channels_binning=np.arange(21))

    reads = []
    getitem = h5py.Dataset.__getitem__

    def record_read(dataset, key):
        data = getitem(dataset, key)
        reads.append((dataset.name, data.size))
        return data

    def reject_array(dataset, *args, **kwargs):
        pytest.fail(f'{dataset.name} was materialized as one array')

    monkeypatch.setattr(h5py.Dataset, '__getitem__', record_read)
    monkeypatch.setattr(h5py.Dataset, '__array__', reject_array)
    with InstrumentResponse.open(path) as catalog:
        grid = catalog.grid
        assert grid.ebounds('unused').num_intervals == 20
        assert reads == []
        drm = grid.get_drm('selected', pix=17)
        assert reads == [('/selected', drm.matrix.size)]
        reads.clear()
        table = grid.fold_spectrum(PowerLaw(), [1., 0., 1.],
                                   channel_masks={'selected': np.ones((1, 20), dtype=bool)})

    assert {name for name, _ in reads} == {'/selected'}
    sizes = [size for _, size in reads]
    assert sum(sizes) == np.prod(shape) and max(sizes) < np.prod(shape)
    assert_allclose(table.rates['selected'], np.full((shape[0], 1), 48. * 20))


@pytest.mark.parametrize(('shape', 'incident', 'channels'), [
    ((13, 2, 1), [1, 2, 3], [0, 1]),  # invalid HEALPix pixel count
    ((12, 2, 1), [1, 2], [0, 1]),     # incident axis length differs from the matrix
    ((12, 2, 1), [0, 2, 3], [0, 1]),  # incident energies must be positive
    ((12, 2, 1), [1, 2, 3], [2, 1]),  # nonmonotonic measured energies
])
def test_grid_rejects_inconsistent_axes(shape, incident, channels):
    with pytest.raises(ValueError):
        ResponseMatrixGrid.from_data({'A': np.ones(shape)}, {'A': incident}, {'A': channels})


@pytest.mark.parametrize('bad_area', [np.nan, -1.])
def test_grid_rejects_invalid_effective_area(bad_area):
    areas = np.ones((12, 1, 1))
    areas[-1, 0, 0] = bad_area
    with pytest.raises(ValueError):
        ResponseMatrixGrid.from_data({'A': areas}, {'A': [2, 4]}, {'A': [0, 1]})


def test_detectors_must_cover_the_same_sky_grid():
    matrices = {'A': np.ones((12, 1, 1)), 'B': np.ones((48, 1, 1))}
    edges = {det: [2., 4.] for det in matrices}
    with pytest.raises(ValueError):
        ResponseMatrixGrid.from_data(matrices, edges, edges)


def test_edges_must_match_the_detector_names():
    with pytest.raises(ValueError):
        ResponseMatrixGrid.from_data({'A': np.ones((12, 1, 1))},
                                     {'A': [2, 4]}, {'B': [0, 1]})
