# CONTAINS TECHNICAL DATA/COMPUTER SOFTWARE DELIVERED TO THE U.S. GOVERNMENT WITH UNLIMITED RIGHTS
#
# Contract Nos.: CA 80MSFC17M0022 / 80NSSC24M0035
# Contractor Name: Universities Space Research Association
# Contractor Address: 7178 Columbia Gateway Drive, Columbia, MD 21046
#
# Copyright 2017-2022 by Universities Space Research Association (USRA). All rights reserved.
#
# Developed by: William Cleveland and Adam Goldstein
#               Universities Space Research Association
#               Science and Technology Institute
#               https://sti.usra.edu
#
# Developed by: Daniel Kocevski
#               National Aeronautics and Space Administration (NASA)
#               Marshall Space Flight Center
#               Astrophysics Branch (ST-12)
#
# Licensed under the Apache License, Version 2.0 (the "License"); you may not use this file except
# in compliance with the License. You may obtain a copy of the License at
#
#    http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software distributed under the License
# is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
# implied. See the License for the specific language governing permissions and limitations under the
# License.
#
from collections.abc import Mapping

import astropy.units as u
import healpy as hp
import numpy as np
from scipy.interpolate import interp1d
from scipy.integrate import trapezoid
from ..coords._conventions import _standardize_healpix_ordering, _standardize_sc_frame_angles
from ._folding import photon_flux, fold_matrix
from .axes import EnergyBinAxis
from .bins import Bins, EnergyBins
from .intervals import Ebounds


__all__ = ['ResponseMatrix', 'ResponseMatrixGrid']


class ResponseMatrix():
    """A class defining a 2D detector response matrix, with an (input) photon
    axis and (output) recorded channel axis.
    
    Either (`emin`, `emax`, `chanlo`, `chanhi`), (`photon_bins`, `ebounds`), 
    or `axes` must be provided.

    Parameters:
        matrix (np.array): The 2D matrix, of shape 
                           (num_photon_bins, num_channels)
        emin (np.array, optional): The low edges of the (input) photon bins
        emax (np.array, optional): The high edges of the (input) photon bins
        chanlo (np.array, optional): The low edges of the (output) energy channels
        chanhi (np.array, optional): The high edges of the (output) energy channels  
        axes (tuple, optional): A 2-tuple of (photon_axis, channel_axis) 
                                :class:`EnergyBinAxis` objects
        photon_bins (:class:`Ebounds`, optional): Incident photon energy bounds
        ebounds (:class:`Ebounds`, optional): Recorded channel energy bounds  
    """
    def __init__(self, matrix, emin=None, emax=None, chanlo=None, chanhi=None, 
                 axes=None, photon_bins=None, ebounds=None):
        try:
            self._matrix = np.asarray(matrix, dtype=float)
        except (ValueError, TypeError):
            raise TypeError('matrix must be a 2D array of floats')
        if self._matrix.ndim != 2:
            raise TypeError('matrix must be a 2D array')
        
        if axes is not None:
            if len(axes) != 2 or \
              not all(isinstance(ax, EnergyBinAxis) for ax in axes):
                raise TypeError('axes must be a 2-tuple of EnergyBinAxis objects')
            photon_axis, channel_axis = axes
        
        else:
            if photon_bins is not None:
                if not isinstance(photon_bins, Ebounds):
                    raise TypeError('photon_bins must be an Ebounds object')
                photon_axis = EnergyBinAxis.from_intervals(photon_bins)
            elif emin is not None and emax is not None:
                photon_axis = EnergyBinAxis(emin, emax)
            else:
                raise ValueError('Must provide (emin, emax), photon_bins, or axes')

            if ebounds is not None:
                if not isinstance(ebounds, Ebounds):
                    raise TypeError('ebounds must be an Ebounds object')
                channel_axis = EnergyBinAxis.from_intervals(ebounds)
            elif chanlo is not None and chanhi is not None:
                channel_axis = EnergyBinAxis(chanlo, chanhi)
            else:
                raise ValueError('Must provide (chanlo, chanhi), ebounds, or axes')
        
        
        if (self._matrix.shape[0] != len(photon_axis)) or \
           (self._matrix.shape[1] != len(channel_axis)):                       
            raise ValueError('matrix axis 0 must match photon_axis length and '\
                             'matrix axis 1 must match channel_axis length')
        
        self._axes = (photon_axis, channel_axis)

    @property
    def chanhi(self):
        """(np.array): The high edges of the recorded energy channels"""
        return self._axes[1].hi_edges

    @property
    def chanlo(self):
        """(np.array): The low edges of the recorded energy channels"""
        return self._axes[1].lo_edges
    
    @property
    def channel_axis(self):
        """(:class:`EnergyBinAxis`): The recorded channel energy axis (axis 1)"""
        return self._axes[1]
    
    @property
    def channel_centroids(self):
        """(np.array): The geometric mean of the energy channels"""
        return self._axes[1].centroids

    @property
    def channel_range(self):
        """(float, float): THe energy range of the recorded channels"""
        return self._axes[1].range

    @property
    def channel_widths(self):
        """(np.array): The energy channel widths"""
        return self._axes[1].widths

    @property
    def ebounds(self):
        """(:class:`Ebounds`): The energy bounds"""
        return Ebounds.from_bounds(self.chanlo, self.chanhi)
    
    @property
    def emax(self):
        """(np.array): The high edges of the incident photon bins"""
        return self._axes[0].hi_edges
    
    @property
    def emin(self):
        """(np.array): The low edges of the incident photon bins"""
        return self._axes[0].lo_edges
    
    @property
    def matrix(self):
        """(np.array): The 2D response matrix"""
        return self._matrix

    @property
    def num_chans(self):
        """(int): The number of energy channels"""
        return len(self._axes[1])

    @property
    def num_ebins(self):
        """(int): The number of photon bins"""
        return len(self._axes[0])

    @property
    def photon_axis(self):
        """(:class:`EnergyBinAxis`): The incident photon energy axis (axis 0)"""
        return self._axes[0]

    @property
    def photon_bins(self):
        """(:class:`Ebounds`): The photon bins"""
        return Ebounds.from_bounds(self.emin, self.emax)

    @property
    def photon_bin_centroids(self):
        """(np.array): The geometric mean of the photon bins"""
        return self._axes[0].centroids

    @property
    def photon_bin_widths(self):
        """(np.array): The photon bin widths"""
        return self._axes[0].widths

    @property
    def photon_range(self):
        """(float, float): THe energy range of the incident photon bins"""
        return self._axes[0].range

    @property
    def shape(self):
        """(int, int): The (num_ebins, num_chans) shape of the response matrix"""
        return self._matrix.shape
        
    def channel_effective_area(self):
        """Returns the effective area as a function of recorded channel energy
        (integrated over incident photon bins).
        
        Returns:
            (:class:`Bins`)
        """
        return Bins(self._matrix.sum(axis=0), axes=(self.channel_axis,))

    @classmethod
    def combine(cls, drm_list, weights=None, atol=1e-8):
        """Combine multiple ResponseMatrix object with identical axes using 
        optional weights.
        
        Args:
            drm_list(list of :class:`ResponseMatrix`): DRMs to combine
            weights (list or np.array, optional): Weights for each DRM
            atol (float, optional): Tolerance for axis comparison
        
        Returns:
            (:class:`ResponseMatrix`)
        """
        if len(drm_list) == 0:
            raise ValueError('drm_list cannot be empty')
        ref = drm_list[0]
        if not isinstance(ref, cls):
            raise TypeError(f'Expected {cls.__name__}, got {type(ref).__name__}')
        
        for i, other in enumerate(drm_list[1:], start=1):
            if not isinstance(other, cls):
                raise TypeError(f'Item at index {i} is not a {cls.__name__}')
            if not (ref.photon_axis.is_identical(other.photon_axis, atol=atol) \
                and ref.channel_axis.is_identical(other.channel_axis, atol=atol)):
                raise ValueError(f'Axes do not match for ResponseMatrix at index{i}')
        
        if weights is None:
            combined_matrix = np.add.reduce([d._matrix for d in drm_list])
        else:
            w = np.asarray(weights, dtype=float)
            if w.size != len(drm_list):
                raise ValueError('weights must have the same length as drm_list')
            combined_matrix = np.add.reduce([d._matrix * weight \
                                             for d, weight in zip(drm_list, w)])
        
        return cls(combined_matrix, axes=ref._axes)
    
    def effective_area(self, energy, interp_kind='linear'):
        """Calculate the effective area at a given energy or an array of
        energies.  This function interpolates the DRM (in log10(cm^2)) to
        provide the effective area for any energy within the photon energy
        bounds of the DRM.
        
        Args:
            energy (float or np.array): The photon energy or energies at which
                                        to calculate the effective area.
            interp_kind (str, optional): The kind of interpolation to be 
                                         passed to scipy.interpolate.interp1d.  
                                         Default is 'linear'.
        
        Returns:
            (np.array)
        """
        try:
            energy_arr = np.asarray(energy, dtype=float)
        except (ValueError, TypeError):
            raise TypeError('energy must be a positive float or array')
    
        p_min, p_max = self.photon_range
        if (energy_arr < p_min).any() or (energy_arr > p_max).any():
            raise ValueError('energy must be within the photon energy bounds '\
                             'of the DRM')
        
        diff_effarea = self._matrix.sum(axis=1)

        # create the DRM interpolator
        x = np.append(self.emin, self.emax[-1])
        y = np.append(diff_effarea, diff_effarea[-1])
        nz_mask = (y > 0)
        effarea_interpolator = interp1d(x[nz_mask], np.log10(y[nz_mask]),
                                        kind=interp_kind,
                                        fill_value='extrapolate')

        # do the interpolation
        return 10.0**effarea_interpolator(energy)

    def fold_spectrum(self, function, params, channel_mask=None, exposure=None, *,
                      method='centroid'):
        """Fold a photon spectrum through the matrix to predict measured-channel rates or counts.

        Args:
            function (:class:`~gdt.core.spectra.functions.Function` or callable):
                GDT model or function of ``(params, energy_keV)`` returning the
                photon density in ph cm⁻² s⁻¹ keV⁻¹.
            params (sequence of float): A GDT model accepts either the full
                parameter vector or the free parameters. For bound methods, pass
                all parameters to ``eval`` and only free parameters to ``fit_eval``.
            channel_mask (array-like, optional): Boolean mask of length
                :attr:`num_chans`. True retains the channel. Defaults to all.
            exposure (float or array-like, optional): Live exposure in seconds,
                either a scalar or one value per selected channel. If supplied,
                convert the rates to counts and return their measured energy bins.
            method (str, optional): ``'centroid'`` (default) evaluates the spectrum
                at each geometric photon-bin center and multiplies by its width.
                ``'integral'`` integrates the spectrum over each photon bin. Both
                integrate :class:`~gdt.core.spectra.functions.Mono` lines exactly.

        Returns:
            (np.ndarray or :class:`EnergyBins`): Without exposure, count rates in
            counts/s for the selected channels in their original order. With
            exposure, binned counts with their energy bounds and live exposures.
        """
        weights = photon_flux(function, params, self.emin, self.emax, method)
        matrix = self._matrix if channel_mask is None else self._matrix[:, channel_mask]
        rates = fold_matrix(matrix, weights)
        if exposure is None:
            return rates

        axis = self.channel_axis if channel_mask is None else self.channel_axis[channel_mask]
        return EnergyBins.from_rates(rates, np.zeros_like(rates), axes=(axis,), exposure=exposure)

    def photon_effective_area(self):
        """Returns the effective area as a function of incident photon energy
        (integrated over recorded energy channels).
        
        Returns:        
            (:class:`Bins`)
        """
        return Bins(self._matrix.sum(axis=1), axes=(self.photon_axis,))

    def rebin(self, factor=None, edge_indices=None):
        """Rebins the channel energy axis of a DRM and returns a new response
        object.  Rebinning can only be used to downgrade the channel resolution
        and is constrained to the channel edges of the current DRM. 
        
        Rebinning can be performed by either defining an integral factor of the
        number of current energy channels to combine (e.g. factor=4 for 128
        energy channels would result in 32 energy channels), or by defining an
        index array into the current channel edges that will define the new set
        of edges.
        
        Args:
            factor (int, optional): The rebinning factor. Must set either this
                                    or `edge_indices`
            edge_indices (np.array, optional): The index array that represents
                                               which energy edges should remain
                                               in the rebinned DRM.
        
        Returns:
            (:class:`ResponseMatrix`)
        """
        if (factor is None) and (edge_indices is None):
            raise ValueError('Either factor or edge_indices must be set')

        if factor is not None:
            try:
                factor = int(factor)
            except (ValueError, TypeError):
                raise TypeError('factor must be a positive integer')
            if factor < 1:
                raise ValueError('factor must be a positive integer')
            if (self.num_chans % factor) > 0:
                raise ValueError(f'factor must be factor of numchans: '\
                                 '{self.numchans}')
            chanlo = self.chanlo.reshape(-1, factor)[:,0]
            chanhi = self.chanhi.reshape(-1, factor)[:,-1]
            new_matrix = self._matrix.reshape(self.num_ebins, -1, factor).sum(axis=2)
        
        else:
            try:
                edge_indices = np.asarray(edge_indices, dtype=int)
            except (ValueError, TypeError):
                raise TypeError('edge_indices must be a list, tuple, or array')
            edge_indices = np.unique(edge_indices.astype(int))
            if (edge_indices[0] < 0) or (edge_indices[-1] > self.num_chans):
                raise ValueError(f'edge_indices outside valid range of ' \
                                 '0-{self.num_chans}')

            old_edges = np.append(self.chanlo, self.chanhi[-1])
            new_edges = old_edges[edge_indices]
            chanlo = new_edges[:-1]
            chanhi = new_edges[1:]
            new_matrix = np.add.reduceat(self._matrix[:,:edge_indices[-1]],
                                         edge_indices[:-1], axis=1)

        new_chan_axis = EnergyBinAxis(chanlo, chanhi)
        return type(self)(new_matrix, axes=(self.photon_axis, new_chan_axis))

    def resample(self, num_photon_bins=None, photon_bin_edges=None,
                 num_interp_points=20, interp_kind='linear'):
        """Resamples the incident photon axis of a DRM and returns a new 
        ResponseMatrix object.  Resampling can be used to downgrade the photon 
        energy resolution, upgrade the resolution, and/or redefine the edges of 
        the incident photon bins.  By definition, the resampling can only be 
        performed within the photon energy range of the current object.
        
        The process for resampling is to create a high-resolution grid for each
        new photon bin, interpolate the differential effective area onto that
        grid (interpolation is performed on log10(effective area)), and then
        integrate the differential effective area over the grid points in each
        bin.  The final effective area is then scaled by the ratio of the 
        initial number of photon bins to the requested number of photon bins.
        
        Args:
            num_photon_bins (int, optional): The number of photon bins in the
                                             new DRM. The bin edges will be 
                                             generated logarithmically. Only set
                                             this or `photon_bin_edges`.
            photon_bin_edges (np.array, optional): The array of photon bin edges.
                                                   Only set this or 
                                                   `num_photon_bins`
            num_interp_points (int, optional): The number of interpolation points
                                               used to integrate over for each
                                               new photon bin. Default is 20.
            interp_kind (str, optional): The kind of interpolation to be 
                                         passed to scipy.interp1d.  Default is
                                         'linear'.
        
        Returns:
            (:class:`ResponseMatrix`)
        """
        if (num_photon_bins is None) and (photon_bin_edges is None):
            raise ValueError('Either num_photon_bins or photon_bin_edges must' \
                             ' be set')
        elif num_photon_bins is not None:
            try:
                num_photon_bins = int(num_photon_bins)
                assert num_photon_bins > 0
            except (ValueError, TypeError, AssertionError):
                raise TypeError('num_photon_bins must be a positive integer')
            photon_bin_edges = np.geomspace(self.emin[0], self.emax[-1],
                                            num_photon_bins+1)

        else:
            try:
                photon_bin_edges = np.asarray(photon_bin_edges, dtype=float)
            except (ValueError, TypeError):
                raise TypeError('photon_bin_edges must be an iterable')
            if (photon_bin_edges < self.emin[0]).any() or \
               (photon_bin_edges > self.emax[-1]).any():
                raise ValueError(f'photon_bin_edges are beyond valid range of '\
                                 f'{self.emin[0]:.2f}-{self.emax[-1]:.2f}')
            photon_bin_edges = np.sort(photon_bin_edges)
            num_photon_bins = photon_bin_edges.size - 1

        # differential effective area
        diff_effarea = self._matrix / self.photon_bin_widths[:, np.newaxis]

        # create an interpolation array over each new bin
        interp_arr = np.geomspace(photon_bin_edges[:-1], photon_bin_edges[1:], 
                                  num_interp_points + 2, axis=0)

        # create the DRM interpolator
        x = np.append(self.emin, self.emax[-1])
        y = np.vstack((diff_effarea, diff_effarea[-1,:]))
        y[y == 0] = 1e-10
        effarea_interpolator = interp1d(x, np.log10(y), axis=0,
                                        kind=interp_kind,
                                        fill_value='extrapolate')

        # interpolate the DRM over the photon interpolation array
        diff_effarea_interp = 10.0**effarea_interpolator(interp_arr)
        np.nan_to_num(diff_effarea_interp, nan=0.0, copy=False)

        # integrate the DRM over the photon interpolation array
        diff_effarea_new = trapezoid(diff_effarea_interp,
                                     interp_arr[:,:,np.newaxis], axis=0)

        # scale by ratio of photon bins
        drm = diff_effarea_new / (self.num_ebins / num_photon_bins)

        # create response object
        new_photon_axis = EnergyBinAxis(photon_bin_edges[:-1], 
                                        photon_bin_edges[1:])
        return type(self)(drm, axes=(new_photon_axis, self.channel_axis))
    
    def slice_channels(self, chanlo, chanhi):
        """Slice the response alone the recorded channel energy axis.
        
        Args:
            chanlo (float): Minimum channel energy
            chanhi (float): Maximum channel energy
        
        Returns:
            (:class:`ResponseMatrix`)
        """
        mask = self._axes[1].slice_mask(chanlo, chanhi)
        return self[:, mask]

    def slice_photon_bins(self, emin, emax):
        """Slice the response along the incident photon energy axis.
        
        Args:
            emin (float): Minimum incident photon energy
            emax (float): Maximum incident photon energy
        
        Returns:
            (:class:`ResponseMatrix`)
        """
        mask = self._axes[0].slice_mask(emin, emax)
        return self[mask, :]
    
    def __add__(self, other):
        return self.combine([self, other])
    
    def __getitem__(self, s):
        """Slice along one or both axes"""
        if not isinstance(s, tuple):
            s = (s, slice(None))
        
        sliced_matrix = np.atleast_2d(self._matrix[s])
        p_slice, c_slice = s[0], s[1]
        
        if isinstance(p_slice, slice) and p_slice == slice(None):
            new_photon_axis = self.photon_axis
        else:
            new_photon_axis = self.photon_axis[p_slice]

        if isinstance(c_slice, slice) and c_slice == slice(None):
            new_chan_axis = self.channel_axis
        else:
            new_chan_axis = self.channel_axis[c_slice]
        
        return type(self)(sliced_matrix, axes=(new_photon_axis, new_chan_axis))

    def __len__(self):
        return self.num_ebins
    
    def __mul__(self, scalar):
        return type(self)(self._matrix * float(scalar), axes=self._axes)
    
    def __rmul__(self, scalar):
        return self.__mul__(scalar)
    
    def __repr__(self):
        return f'<{self.__class__.__name__}: {self.num_ebins} energy bins; ' \
               f'{self.num_chans} channels>'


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
