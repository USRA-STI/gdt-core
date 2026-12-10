"""HEALPix response catalog with an incident-energy axis at each sky position."""

import os
from pathlib import Path
from tempfile import TemporaryDirectory

import astropy.units as u
import h5py
import healpy as hp
import numpy as np

from ..coords._conventions import _standardize_healpix_ordering
from ..data_primitives import ResponseMatrix, ResponseMatrixGrid
from ..data_primitives.responses import _as_values, _energy_edges


def _read_histogram(path, detector):
    from histpy import Histogram

    hist = Histogram.open(path, name=detector)
    if tuple(hist.axes.labels) != ('energy', 'channels'):
        raise ValueError('expected histpy axes (energy, channels)')
    photon = _energy_edges(hist.axes['energy'].edges, 'photon energy', incident=True)
    channel = _energy_edges(hist.axes['channels'].edges, 'channel energy')
    values = _as_values(hist.contents, u.cm**2)
    if not np.all(np.isfinite(values)) or np.any(values < 0):
        raise ValueError(f'invalid effective area for {detector} in {path}')
    return photon, channel, values


class InstrumentResponse:
    """A far-field catalog of detector response matrices on a spacecraft HEALPix grid.

    Each HDF5 detector dataset has shape (pixel, incident-energy bin, measured
    channel), areas in cm² and energy edges in keV. The :attr:`grid` provides
    direction selection, effective areas and spectral folding.
    Matrices stay on disk until read. Use a context manager or call :meth:`close`.

    Parameters:
        filename (str or pathlib.Path): Path to an all-sky HDF5 catalog.

    Attributes:
        filename (pathlib.Path): Path to the open catalog.
    """

    def __init__(self, filename):
        self.filename = Path(filename)
        self._file = h5py.File(self.filename, 'r')
        try:
            nside = self._file.attrs['nside']
            legacy_order = 'nested' if self._file.attrs.get('nested', False) else 'ring'
            matrices = dict(self._file.items())
            photon_edges = {det: data.attrs['photon_energy_binning'] for det, data in matrices.items()}
            channel_edges = {det: data.attrs['energy_channels_binning'] for det, data in matrices.items()}
            self._grid = ResponseMatrixGrid._from_stores(
                matrices, photon_edges, channel_edges, ordering=self._file.attrs.get('scheme', legacy_order))
            if not isinstance(nside, (np.integer, int)) or nside != self.grid.nside:
                raise ValueError('catalog nside does not match the response grid')
        except BaseException:
            self.close()
            raise

    @property
    def grid(self):
        """(:class:`~gdt.core.data_primitives.ResponseMatrixGrid`): Grid backed by this open file.

        Direction lookup and folding read only the required pixels or batches.
        Finish these operations before closing the catalog.
        """
        return self._grid

    @property
    def detectors(self):
        """tuple of str: Detector dataset names."""
        return self.grid.detectors

    @property
    def nside(self):
        """int: HEALPix resolution parameter."""
        return self.grid.nside

    @property
    def npix(self):
        """int: Number of HEALPix pixels."""
        return self.grid.npix

    @property
    def ordering(self):
        """str: Pixel order, 'ring' or 'nested'."""
        return self.grid.ordering

    @property
    def nested(self):
        """bool: Whether the catalog uses NESTED ordering."""
        return self.grid.nested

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
        """Return measured channel bounds as in :meth:`~gdt.core.data_primitives.ResponseMatrixGrid.ebounds`."""
        return self.grid.ebounds(detector)

    def energy_edges(self, detector):
        """Return energy edges as in :meth:`~gdt.core.data_primitives.ResponseMatrixGrid.energy_edges`."""
        return self.grid.energy_edges(detector)

    def get_drm(self, detector, *, pix=None, coords=None, interp=True):
        """Select a direction as in :meth:`~gdt.core.data_primitives.ResponseMatrixGrid.get_drm`."""
        return self.grid.get_drm(detector, pix=pix, coords=coords, interp=interp)

    def effective_area(self, detector, energy, *, channel=None, pix=None, coords=None,
                       interp=True):
        """Evaluate the area as in :meth:`~gdt.core.data_primitives.ResponseMatrixGrid.effective_area`."""
        return self.grid.effective_area(detector, energy, channel=channel, pix=pix,
                                        coords=coords, interp=interp)

    def fold_spectrum(self, function, params, *, method='integral', channel_masks=None,
                      template_name=None, amplitude=1):
        """Fold a spectrum as in :meth:`~gdt.core.data_primitives.ResponseMatrixGrid.fold_spectrum`."""
        return self.grid.fold_spectrum(function, params, method=method, channel_masks=channel_masks,
                                       template_name=template_name, amplitude=amplitude)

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
