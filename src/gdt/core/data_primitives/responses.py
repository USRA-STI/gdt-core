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
import numpy as np
from scipy.interpolate import interp1d
from scipy.integrate import trapezoid
from .axes import EnergyBinAxis
from .bins import Bins, EnergyBins
from .intervals import Ebounds


__all__ = ['ResponseMatrix']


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

    def fold_spectrum(self, function, params, channel_mask=None, exposure=None):
        """Fold a photon spectrum through a DRM to produce a count rate spectrum.
        If `exposure` is provided, then an :class:`EnergyBins` object is returned.
        
        
        Args: 
            function (<function>): 
                A photon spectrum function.  The function must accept a list of 
                function parameters as its first argument and an array of photon 
                energies as its second argument.  The function must return the 
                evaluation of the photon model in units of ph/s-cm^2-keV.
            params (list of float): A list of parameter values to be passed to
                                   the photon spectrum function
            channel_mask (np.array, optional): 
                A boolean mask where True indicates the channel is to be used 
                for folding and False indicates the channel is to not be used 
                for folding.  If omitted, all channels are used.
            exposure (float or np.array, optional):
                If provided, scales the folded rate by `exposure` and returns
                an :class:`EnergyBins` object instead of a raw array.
        
        Returns:        
            (np.array or :class:`EnergyBins`)
        """
        photon_flux = function(params, self.photon_bin_centroids) \
                      * self.photon_bin_widths
        
        if channel_mask is not None:
            rates = photon_flux @ self._matrix[:, channel_mask]
            chan_axis = self.channel_axis[channel_mask]
        else:
            rates = photon_flux @ self._matrix
            chan_axis = self.channel_axis
        
        if exposure is not None:
            return EnergyBins.from_rates(rates, np.zeros_like(rates), 
                                         axes=(chan_axis,), exposure=exposure)
        
        return rates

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
