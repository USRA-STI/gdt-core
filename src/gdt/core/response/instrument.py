"""HEALPix response catalog with an incident-energy axis at each sky position."""

import os
from pathlib import Path
from tempfile import TemporaryDirectory

import astropy.units as u
import h5py
import healpy as hp
import numpy as np

from ..data_primitives import ResponseMatrix
from ..data_primitives._folding import fold_matrix, photon_flux
from ._sky import angles, ordering_name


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
    """Read an all-sky HDF5 response, keeping the matrices on disk.

    Each detector dataset has axes (HEALPix pixel, photon energy, recorded
    channel), values in cm² and energy edges in keV. Files without ordering
    metadata use the historical RING convention. Close with a context manager.
    """

    def __init__(self, filename):
        self.filename = Path(filename)
        self._file = h5py.File(self.filename, 'r')
        try:
            nside = self._file.attrs['nside']
            legacy_order = 'nested' if self._file.attrs.get('nested', False) else 'ring'
            self.ordering = ordering_name(self._file.attrs.get('scheme', legacy_order))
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
        """Whether the on-disk pixels are in NESTED order."""
        return self.ordering == 'nested'

    @classmethod
    def open(cls, filename):
        """Open a legacy or creator-produced HEALPix response catalog."""
        return cls(filename)

    def energy_edges(self, detector):
        """Incident and recorded energy edges for one detector as keV quantities."""
        photon, channel = self._edges[detector]
        return photon * u.keV, channel * u.keV

    def get_drm(self, detector, *, pix=None, coords=None, interp=True):
        """Select a pixel or a scalar spacecraft direction and return a ResponseMatrix.

        Directions are interpolated over four HEALPix neighbors by default.
        Set interp=False for the response of the containing pixel.
        """
        if (pix is None) == (coords is None):
            raise ValueError('specify exactly one of pix or coords')
        dataset = self._file[detector]
        if coords is not None:
            theta, phi = angles(coords)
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
        """Legacy effective area at photon energy, summed or by recorded channel.

        Interpolate area linearly between logarithmic photon-bin centroids,
        holding the first/last centroid value within its edge bin. Energy is
        a keV value or quantity. Return area in cm². ResponseMatrix itself
        retains the separate GDT effective-area interpolation convention.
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
        """Fold a GDT photon function into a spacecraft-frame HEALPix rate table.

        Optional masks map detector names to boolean arrays (group, channel).
        The default retains each recorded channel. A mask may select a subset
        of detectors. Amplitude records the reference normalization of the model.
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
        return HealpixLocalLocTable(rates, ordering=self.ordering, channel_masks=masks,
                                    template_name=name, amplitude=amplitude)

    @staticmethod
    def read_drm(filename, detector):
        """Read one detector's histpy Histogram from a single-direction HDF5 file.

        The energy and channels axes specify incident and measured energies,
        respectively. Unitless legacy axes mean keV, and unitless contents
        mean cm². Return a GDT ResponseMatrix with the regular bins.
        """
        photon, channel, values = _read_histogram(filename, detector)
        return ResponseMatrix(values, photon[:-1], photon[1:], channel[:-1], channel[1:])

    @classmethod
    def from_drm_files(cls, files, filename, *, ordering='ring', detectors=None):
        """Assemble one histpy HDF5 file per pixel into a new HEALPix catalog.

        Each file contains one two-axis Histogram per detector with labels
        'energy' and 'channels'. Unitless legacy edges/contents denote keV/cm².
        Input files are in the requested HEALPix order. Publication is atomic.
        """
        files = tuple(files)
        filename = Path(filename)
        if filename.exists():
            raise FileExistsError(filename)
        ordering = ordering_name(ordering)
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
