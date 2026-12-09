"""Detector response matrices on a spacecraft-frame HEALPix grid."""

from collections.abc import Mapping

import astropy.units as u
import healpy as hp
import numpy as np

from ..data_primitives import Ebounds, ResponseMatrix
from ..data_primitives._folding import fold_matrix, photon_flux
from ._conventions import _standardize_healpix_ordering, _standardize_sc_frame_angles


def _as_values(value, unit):
    return value.to_value(unit) if isinstance(value, u.Quantity) else np.asarray(value)


def _energy_edges(edges, label, *, incident=False):
    values = _as_values(edges, u.keV)
    if np.iscomplexobj(values):
        raise ValueError(f'{label} edges must be real')
    edges = np.array(values, dtype=float, copy=True)
    if (edges.ndim != 1 or edges.size < 2 or not np.all(np.isfinite(edges))
            or np.any(np.diff(edges) <= 0)):
        raise ValueError(f'{label} must contain strictly increasing finite edges')
    if incident and edges[0] <= 0:
        raise ValueError('incident-energy edges must be positive')
    return edges


class ResponseMatrixGrid:
    """A detector response matrix for each far-field direction on a HEALPix grid.

    Use :meth:`from_data` for in-memory arrays. A file-backed grid is available
    through :attr:`gdt.core.response.instrument.InstrumentResponse.grid` while
    its catalog is open.

    Attributes:
        detectors (tuple of str): Detector names in the input order.
        nside (int): HEALPix resolution parameter.
        npix (int): Number of directions, equal to ``12 * nside**2``.
        ordering (str): Pixel ordering, either ``'ring'`` or ``'nested'``.
    """

    @classmethod
    def from_data(cls, matrices, photon_energy_edges, channel_energy_edges, *, ordering='ring'):
        """Create a HEALPix grid from in-memory detector matrices and energy axes.

        Args:
            matrices (dict): Detector names mapped to arrays of effective area
                with shape (pixel, incident-energy bin, measured channel). Bare
                values are in cm². Area quantities are converted to cm².
            photon_energy_edges (dict): Incident-energy edges by detector,
                strictly increasing and positive, in keV or energy units.
            channel_energy_edges (dict): Measured channel edges by detector,
                strictly increasing, in keV or energy units.
            ordering (str, optional): HEALPix pixel ordering, ``'ring'`` (default)
                or ``'nested'``. The common pixel count determines the resolution.

        Returns:
            :class:`ResponseMatrixGrid`: A grid containing copies of the matrices
            and energy axes.

        Raises:
            ValueError: Matrices contain nonfinite or negative areas, dimensions
                or detector names disagree, or the HEALPix grid or energy axes
                are invalid.
        """
        if not isinstance(matrices, Mapping):
            raise TypeError('matrices must be a mapping keyed by detector')
        arrays = {}
        for detector, area in matrices.items():
            values = np.array(_as_values(area, u.cm**2), copy=True)
            if values.dtype.kind not in 'iuf' or not np.all(np.isfinite(values)) or np.any(values < 0):
                raise ValueError(f'effective areas must be real, finite and nonnegative for {detector}')
            arrays[detector] = values
        return cls._from_stores(arrays, photon_energy_edges, channel_energy_edges, ordering=ordering)

    @classmethod
    def _from_stores(cls, matrices, photon_energy_edges, channel_energy_edges, *, ordering):
        """Bind sliceable detector arrays, validating their axes without reading pixels."""
        if not isinstance(photon_energy_edges, Mapping) or not isinstance(channel_energy_edges, Mapping):
            raise TypeError('energy axes must be mappings keyed by detector')
        if not matrices:
            raise ValueError('response has no detectors')
        if (set(photon_energy_edges) != set(matrices)
                or set(channel_energy_edges) != set(matrices)):
            raise ValueError('matrix and energy axis mappings must contain the same detectors')

        grid = cls()
        grid.detectors = tuple(matrices)
        grid.ordering = _standardize_healpix_ordering(ordering)
        grid._matrices = matrices
        grid._edges = {}
        for detector, area in matrices.items():
            if not isinstance(detector, str) or not detector:
                raise ValueError('detectors must have nonempty string names')
            if area.ndim != 3 or area.dtype.kind not in 'iuf':
                raise ValueError(f'expected real (pixel, incident energy, channel) matrices for {detector}')
            if detector == grid.detectors[0]:
                grid.npix = area.shape[0]
                grid.nside = hp.npix2nside(grid.npix)
                if not hp.isnsideok(grid.nside, nest=grid.nested):
                    raise ValueError('invalid HEALPix grid for ordering')
            photon = _energy_edges(photon_energy_edges[detector], 'photon energy', incident=True)
            channel = _energy_edges(channel_energy_edges[detector], 'channel energy')
            if area.shape != (grid.npix, photon.size - 1, channel.size - 1):
                raise ValueError(f'matrix and axis shapes disagree for {detector}')
            grid._edges[detector] = photon, channel
        return grid

    @property
    def nested(self):
        """(bool): True if the grid uses NESTED pixel ordering."""
        return self.ordering == 'nested'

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
            pix (int, optional): Zero-based pixel index in the grid's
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
        dataset = self._matrices[detector]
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
        return ResponseMatrix(matrix.copy(), photon[:-1].copy(), photon[1:].copy(),
                              channel[:-1].copy(), channel[1:].copy())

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
            dataset = self._matrices[detector]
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
