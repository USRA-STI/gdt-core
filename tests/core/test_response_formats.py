"""The same instrument observed through a DRM catalog and pre-folded templates."""
import astropy.units as u
from astropy.coordinates import SkyCoord
import h5py
import healpy as hp
import numpy as np

from gdt.core.coords import Quaternion, SpacecraftFrame
from gdt.core.localization import SkyGridLocalLocTable, localize
from gdt.core.response.instrument import InstrumentResponse
from gdt.core.spectra.functions import PowerLaw


def test_equivalent_counts_and_localizations_from_both_formats(tmp_path):
    nside = 2
    pixels = np.arange(hp.nside2npix(nside))
    xyz = np.transpose(hp.pix2vec(nside, pixels))
    # One detector has two channels. The other has one. The expected response
    # has distinct angular dependence along all three spacecraft axes.
    areas = {"two-channel": 2 + xyz[:, :2], "one-channel": 2 + xyz[:, 2:]}
    energy = [1., 2., 4.]
    photon_weights = [1., 2.]  # integral of one photon/cm²/s/keV in each bin
    catalog = tmp_path / "irf.h5"
    with h5py.File(catalog, "w") as stream:
        stream.attrs.update(nside=nside, scheme="ring")
        for detector, area in areas.items():
            matrices = np.stack((area, 2 * area), axis=1)
            dataset = stream.create_dataset(detector, data=matrices)
            dataset.attrs["photon_energy_binning"] = energy
            dataset.attrs["energy_channels_binning"] = np.arange(1, area.shape[1] + 2)

    amplitude = 3 * u.ph / (u.cm**2 * u.s)  # flux integrated from 1 to 4 keV
    with InstrumentResponse.open(catalog) as irf:
        folded = irf.fold_spectrum(PowerLaw(), [1., 0., 1.], amplitude=amplitude)

    # Independently construct native files from the analytic expected rates,
    # deliberately permuting the direction and detector orders.
    order = np.random.default_rng(193).permutation(pixels)
    frame = SpacecraftFrame(quaternion=Quaternion([0., 0., 0., 1.]))
    az, el = hp.pix2ang(nside, order, lonlat=True)
    grid = SkyCoord(az=az * u.deg, el=el * u.deg, frame=frame)
    files = {}
    for detector in reversed(areas):
        rates = (photon_weights[0] + 2 * photon_weights[1]) * areas[detector][order]
        files[detector] = tmp_path / f"{detector}.npy"
        np.save(files[detector], rates[None, :, :, None])
    native = SkyGridLocalLocTable.from_npy(
        files, detector_map={det: (det, 0) for det in files}, directions=grid,
        template_index=0, template_name="constant", amplitude=amplitude)

    on_pixel = 11
    times = {"one-channel": 1.5 * u.s, "two-channel": 2.75 * u.s}
    background = {det: np.full(area.shape[1], 8.) for det, area in areas.items()}
    counts = {det: np.rint(background[det] + 5 * area[on_pixel] * times[det].value * 15)
              for det, area in areas.items()}
    sky = grid.transform_to("icrs")
    for table in (folded, native):
        prediction = table.expected_counts(sky, frames=frame, exposures=times)
        for det, area in areas.items():
            np.testing.assert_allclose(prediction[det], 5 * area[order] * times[det].value)
    solutions = [localize(table, counts, background, frames=frame, exposures=times, nside=nside)
                 for table in (folded, native)]
    for fit in solutions:
        assert fit.log_likelihood.argmax() == on_pixel
    np.testing.assert_allclose(solutions[0].log_likelihood, solutions[1].log_likelihood, atol=1e-9)
    np.testing.assert_allclose(solutions[0].scale, solutions[1].scale, rtol=1e-10)
    np.testing.assert_allclose(solutions[0].probability.prob, solutions[1].probability.prob, atol=1e-10)
