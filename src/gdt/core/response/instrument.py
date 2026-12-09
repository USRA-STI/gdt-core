"""HEALPix response catalog with an incident-energy axis at each sky position."""

import os
from pathlib import Path
from tempfile import TemporaryDirectory

import astropy.units as u
import h5py
import healpy as hp
import numpy as np

from ..data_primitives import Ebounds, ResponseMatrix
from ..data_primitives._folding import fold_matrix, photon_flux
from ._conventions import _standardize_healpix_ordering, _standardize_sc_frame_angles


def _as_values(value, unit):
    return value.to_value(unit) if isinstance(value, u.Quantity) else np.asarray(value)


def _energy_edges(edges, label, *, incident=False):
    edges = np.asarray(edges, dtype=float)
    if (edges.ndim != 1 or edges.size < 2 or not np.all(np.isfinite(edges))
            or np.any(np.diff(edges) <= 0)):
        raise ValueError(f'{label} must contain strictly increasing finite edges')
    if incident and edges[0] <= 0:
        raise ValueError('incident-energy edges must be positive')
    return edges


def _read_histogram(path, detector):
    from histpy import Histogram

    hist = Histogram.open(path, name=detector)
    if tuple(hist.axes.labels) != ('energy', 'channels'):
        raise ValueError('expected histpy axes (energy, channels)')
    photon = _energy_edges(_as_values(hist.axes['energy'].edges, u.keV),
                           'photon energy', incident=True)
    channel = _energy_edges(_as_values(hist.axes['channels'].edges, u.keV), 'channel energy')
    values = _as_values(hist.contents, u.cm**2)
    if not np.all(np.isfinite(values)) or np.any(values < 0):
        raise ValueError(f'invalid effective area for {detector} in {path}')
    return photon, channel, values


class InstrumentResponse:
    """A far-field catalog of detector response matrices on a spacecraft HEALPix grid.

    Each HDF5 detector dataset has shape (pixel, incident-energy bin, measured
    channel), areas in cm² and energy edges in keV. Use :meth:`get_drm` for one
    direction or :meth:`fold_spectrum` to predict count rates over the sky.
    Matrices stay on disk until read. Use a context manager or call :meth:`close`.

    Parameters:
        filename (str or pathlib.Path): Path to an all-sky HDF5 catalog.

    Attributes:
        filename (pathlib.Path): Path to the open catalog.
        detectors (tuple of str): Detector dataset names.
        nside (int): HEALPix resolution parameter.
        npix (int): Number of directions, equal to ``12 * nside**2``.
        ordering (str): Pixel order, either ``'ring'`` or ``'nested'``.
    """

    def __init__(self, filename):
        self.filename = Path(filename)
        self._file = h5py.File(self.filename, 'r')
        try:
            nside = self._file.attrs['nside']
            legacy_order = 'nested' if self._file.attrs.get('nested', False) else 'ring'
            self.ordering = _standardize_healpix_ordering(self._file.attrs.get('scheme', legacy_order))
            if not isinstance(nside, (np.integer, int)) or not hp.isnsideok(nside, nest=self.nested):
                raise ValueError('invalid HEALPix nside')
            self.nside = int(nside)
            self.npix = hp.nside2npix(self.nside)
            self.detectors = tuple(self._file)
            if not self.detectors:
                raise ValueError('response has no detectors')
            self._edges = {}
            for detector in self.detectors:
                data = self._file[detector]
                photon = _energy_edges(data.attrs['photon_energy_binning'], 'photon energy', incident=True)
                channel = _energy_edges(data.attrs['energy_channels_binning'], 'channel energy')
                if data.shape != (self.npix, len(photon) - 1, len(channel) - 1):
                    raise ValueError(f'matrix and axis shapes disagree for {detector}')
                self._edges[detector] = photon, channel
        except BaseException:
            self.close()
            raise

    @property
    def nested(self):
        """(bool): True if the on-disk pixels use NESTED order."""
        return self.ordering == 'nested'

    @classmethod
    def open(cls, filename):
        """Open an all-sky catalog written by bc-tools or gdt-response-creator.

        Args:
            filename (str or pathlib.Path): Path to the HDF5 catalog.

        Returns:
            (:class:`InstrumentResponse`): The open response catalog.
        """
        return cls(filename)

    def ebounds(self, detector):
        """Get the measured energy bounds for one detector without loading a matrix.

        Args:
            detector (str): Name in :attr:`detectors`.

        Returns:
            :class:`~gdt.core.data_primitives.Ebounds`: Measured channel bounds
            in keV, in the same order as the columns of the detector matrix.
        """
        _, channel = self._edges[detector]
        return Ebounds.from_bounds(channel[:-1], channel[1:])

    def energy_edges(self, detector):
        """Return one detector's incident-energy and measured-channel edges.

        Args:
            detector (str): Name in :attr:`detectors`.

        Returns:
            (tuple of astropy.units.Quantity): Two one-dimensional arrays in
            keV, in incident then measured order. Each has one more element
            than the number of bins along its axis.
        """
        photon, channel = self._edges[detector]
        return photon * u.keV, channel * u.keV

    def get_drm(self, detector, *, pix=None, coords=None, interp=True):
        """Read the detector response matrix for one incidence direction.

        Args:
            detector (str): Name in :attr:`detectors`.
            pix (int, optional): Zero-based pixel index in the catalog's
                :attr:`ordering`. Supply either ``pix`` or ``coords``.
            coords (astropy.coordinates.SkyCoord, optional): Scalar far-field
                direction in a :class:`~gdt.core.coords.SpacecraftFrame`.
            interp (bool, optional): For coordinates, interpolate among four
                HEALPix neighbors (default). False returns the containing pixel.

        Returns:
            (:class:`~gdt.core.data_primitives.ResponseMatrix`): Matrix in cm²
            with incident-energy rows and measured-channel columns.
        """
        if (pix is None) == (coords is None):
            raise ValueError('specify exactly one of pix or coords')
        dataset = self._file[detector]
        if coords is not None:
            theta, phi = _standardize_sc_frame_angles(coords)
            if np.ndim(theta):
                raise ValueError('get_drm takes one direction')
            if interp:
                pixels, weights = hp.get_interp_weights(self.nside, theta, phi, nest=self.nested)
                matrix = sum(dataset[i] * w for i, w in zip(pixels, weights))
            else:
                matrix = dataset[hp.ang2pix(self.nside, theta, phi, nest=self.nested)]
        else:
            if not isinstance(pix, (np.integer, int)) or not 0 <= pix < self.npix:
                raise ValueError('pixel outside response grid')
            matrix = dataset[pix]
        photon, channel = self._edges[detector]
        return ResponseMatrix(matrix, photon[:-1], photon[1:], channel[:-1], channel[1:])

    def effective_area(self, detector, energy, *, channel=None, pix=None, coords=None,
                       interp=True):
        """Interpolate the effective area at one or more incident energies.

        The area varies linearly with log energy between geometric bin centers.
        The nearest center's area applies between an outer center and its edge.

        Args:
            detector (str): Name in :attr:`detectors`.
            energy (array-like or astropy.units.Quantity): Incident energies
                within the detector's photon-energy bounds. Bare values are keV.
            channel (int, optional): Zero-based measured channel. The default
                sums the area over all measured channels.
            pix (int, optional): Native pixel index. Supply either ``pix`` or
                ``coords``, as in :meth:`get_drm`.
            coords (astropy.coordinates.SkyCoord, optional): Scalar far-field
                direction in a :class:`~gdt.core.coords.SpacecraftFrame`.
            interp (bool, optional): Interpolate between sky pixels for
                ``coords`` (default). False selects the containing pixel.

        Returns:
            (astropy.units.Quantity): Effective area in cm² with the shape of
            ``energy``.
        """
        drm = self.get_drm(detector, pix=pix, coords=coords, interp=interp)
        energy = _as_values(energy, u.keV)
        photon, _ = self._edges[detector]
        if not np.all(np.isfinite(energy)) or np.any(energy < photon[0]) or np.any(energy > photon[-1]):
            raise ValueError('photon energy must be within the response bounds')
        if channel is None:
            area = drm.matrix.sum(axis=1)
        else:
            if not isinstance(channel, (int, np.integer)) or not 0 <= channel < drm.num_chans:
                raise ValueError('invalid channel index')
            area = drm.matrix[:, channel]
        return np.interp(np.log(energy), np.log(drm.photon_bin_centroids), area) * u.cm**2

    def fold_spectrum(self, function, params, *, method='integral', channel_masks=None,
                      template_name=None, amplitude=1):
        """Fold one incident spectrum through every selected detector and pixel.

        Args:
            function (:class:`~gdt.core.spectra.functions.Function` or callable):
                GDT photon model or a function of ``(params, energy_keV)``
                returning differential flux in ph cm⁻² s⁻¹ keV⁻¹.
            params (sequence of float): Model parameters. A GDT model accepts
                the full parameter vector or its free parameters.
            method (str, optional): ``'integral'`` (default) integrates photon
                flux in each incident bin. ``'centroid'`` uses the geometric
                centroid times the bin width. Both integrate a
                :class:`~gdt.core.spectra.functions.Mono` line exactly.
            channel_masks (dict, optional): Map selected detector names to
                boolean arrays of shape (group, measured channel). Each row
                selects channels to sum. Groups must be disjoint and nonempty.
                The default retains every channel of every detector separately.
            template_name (str, optional): Label for the folded spectrum.
                Defaults to the model name or callable's type name.
            amplitude (float or astropy.units.Quantity, optional): Positive
                reference normalization of the input spectrum. Supply a
                dimensionless scale (default 1), photon flux, differential
                photon flux or energy flux. The rates already include the
                normalization in ``params``.

        Returns:
            (:class:`~gdt.core.localization.HealpixLocalLocTable`): Expected
            rates in counts/s, indexed by detector, pixel and channel group.
        """
        from ..localization.tables import HealpixLocalLocTable, channel_groups

        rates, masks, spectral_weights = {}, {}, {}
        detectors = self.detectors if channel_masks is None else tuple(channel_masks)
        for detector in detectors:
            photon, channel = self._edges[detector]
            key = tuple(photon)
            if key not in spectral_weights:
                spectral_weights[key] = photon_flux(function, params, photon[:-1], photon[1:], method)
            weights = spectral_weights[key]
            mask = None if channel_masks is None else channel_masks[detector]
            mask = masks[detector] = channel_groups(mask, len(channel) - 1)
            rates[detector] = np.empty((self.npix, mask.shape[0]))
            dataset = self._file[detector]
            # Bound temporary matrices even when a detector catalog is many GB.
            per_pixel = dataset.dtype.itemsize * np.prod(dataset.shape[1:])
            batch = max(1, int(16 * 1024**2 // per_pixel))
            for start in range(0, self.npix, batch):
                part = slice(start, min(start + batch, self.npix))
                channel_rates = fold_matrix(dataset[part], weights)
                rates[detector][part] = channel_rates if channel_masks is None else channel_rates @ mask.T
        name = template_name or getattr(function, 'name', type(function).__name__)
        return HealpixLocalLocTable.from_data(rates, ordering=self.ordering,
                                              channel_masks=masks, template_name=name,
                                              amplitude=amplitude)

    @staticmethod
    def read_drm(filename, detector):
        """Read a single-direction histpy response for one detector.

        Args:
            filename (str or pathlib.Path): HDF5 file containing detector
                histograms with axes labeled ``energy`` and ``channels``.
                Unitless axes denote keV and unitless contents denote cm².
            detector (str): Detector histogram name.

        Returns:
            (:class:`~gdt.core.data_primitives.ResponseMatrix`): Regular-bin
            effective areas in cm², with incident-energy rows and measured-channel
            columns. The energy bounds of both axes are in keV.
        """
        photon, channel, values = _read_histogram(filename, detector)
        return ResponseMatrix(values, photon[:-1], photon[1:], channel[:-1], channel[1:])

    @classmethod
    def from_drm_files(cls, files, filename, *, ordering='ring', detectors=None):
        """Assemble one single-direction file per pixel into an all-sky catalog.

        Args:
            files (iterable of paths): Complete set of histpy files accepted by
                :meth:`read_drm`, in pixel-index order. All files must contain
                the same detectors. Each selected detector must have consistent
                bin edges across pixels.
            filename (str or pathlib.Path): Destination HDF5 path.
            ordering (str, optional): HEALPix order of the input files,
                ``'ring'`` (default) or ``'nested'``.
            detectors (iterable of str, optional): Detectors to include.
                The default includes all detectors.

        Returns:
            (:class:`InstrumentResponse`): The new catalog, open for reading.

        Raises:
            FileExistsError: The destination already exists.
        """
        files = tuple(files)
        filename = Path(filename)
        if filename.exists():
            raise FileExistsError(filename)
        ordering = _standardize_healpix_ordering(ordering)
        nside = hp.npix2nside(len(files))
        if not hp.isnsideok(nside, nest=ordering == 'nested'):
            raise ValueError('invalid HEALPix grid for ordering')
        with h5py.File(files[0], 'r') as first:
            all_detectors = set(first.keys())
        selected = sorted(all_detectors) if detectors is None else tuple(detectors)
        if not selected or len(selected) != len(set(selected)) or not set(selected) <= all_detectors:
            raise ValueError('invalid detector selection')
        with TemporaryDirectory(dir=filename.parent) as temp:
            staging = Path(temp) / 'response.h5'
            with h5py.File(staging, 'w') as target:
                target.attrs.update(nside=nside, scheme=ordering)
                for pixel, path in enumerate(files):
                    with h5py.File(path, 'r') as source:
                        if set(source) != all_detectors:
                            raise ValueError(f'detectors differ in pixel {pixel}')
                    for detector in selected:
                        photon, channel, values = _read_histogram(path, detector)
                        if pixel == 0:
                            ds = target.create_dataset(detector, (len(files), *values.shape),
                                                       dtype=np.float64)
                            ds.attrs.update(photon_energy_binning=photon,
                                            energy_channels_binning=channel)
                        ds = target[detector]
                        if (not np.array_equal(ds.attrs['photon_energy_binning'], photon)
                                or not np.array_equal(ds.attrs['energy_channels_binning'], channel)):
                            raise ValueError(f'bin edges differ for {detector} at pixel {pixel}')
                        ds[pixel] = values
            os.link(staging, filename)
        return cls.open(filename)

    def close(self):
        """Close the underlying HDF5 file."""
        self._file.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
