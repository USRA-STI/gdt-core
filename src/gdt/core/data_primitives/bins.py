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
from .axes import BinAxis, EnergyBinAxis, TimeBinAxis, ChannelBinAxis
from .intervals import Ebounds

__all__ = ['Bins', 'ExposureBins', 'ChannelBins', 'TimeBins',
           'EnergyBins', 'TimeChannelBins', 'TimeEnergyBins']

class BaseBins:
    """A primitive class defining a set of histogram bins.
    The number of counts in each bin are assumed to be represented by a Poisson
    distribution unless the `count_uncerts` argument is specified with the 
    defined count uncertainties.
    
    Parameters:
        counts (np.array): The array of counts in each bin
        axes (tuple): One or more BinAxis objects (e.g. TimeBinAxis)
        count_uncerts (np.array, optional): An array the same length as `counts`
                                            if the uncertainty is not Poisson.
        weights (np.array, optional): Weights to apply to the counts to convert
                                      to rates.  Defaults to the bin widths.
        precalc_good_segments (bool, optional): If set, the contiguous segments
                                                are calculated upon initialization
    """
    def __init__(self, counts, axes, count_uncerts=None, weights=None,
                 precalc_good_segments=True):
        
        self._axes = axes
        self._counts = np.atleast_1d(np.asarray(counts))
        
        if self._counts.ndim != len(self._axes):
            raise ValueError('counts and axes must have the same dimensions')
        
        for i, size in enumerate(self._counts.shape):
            if size != len(self._axes[i]):
                raise ValueError('The corresponding dimensions of counts and' \
                                 ' axes must be of the same size')
                
        if count_uncerts is None:
            self._count_uncerts = np.sqrt(self._counts)
        else:
            self._count_uncerts = np.atleast_1d(np.asarray(count_uncerts))
            if self._count_uncerts.shape != self._counts.shape:
                raise ValueError('count_uncerts must have the same shape as counts')

        # weights are None for geometric scaling of counts to rates
        if weights is not None:
            try:
                self._weights = np.asarray(weights, dtype=float)
            except:
                raise TypeError('weights must be an iterable or scalar')
            if self._weights.ndim > self.ndim or \
               self._weights.shape != self.shape[:self._weights.ndim]:
                raise ValueError('weights shape is incompatible with counts shape')
        else:
            self._weights = None      
          
        self._good_segments = None
        if precalc_good_segments:
            self._good_segments = [axis.contiguous_segments() \
                                   for axis in self._axes]
        
    @property
    def axes(self):
        """(BinAxes or tuple of BinAxes): The axes of the bins"""
        axes = self._axes
        return axes[0] if self.ndim == 1 else axes
    
    @property
    def centroids(self):
        """(np.array or tuple of np.array): The bin centroids"""
        centroids = [axis.centroids for axis in self._axes]
        return centroids[0] if self.ndim == 1 else tuple(centroids)
        
    @property
    def counts(self):
        """(np.array): The counts in each bin"""
        return self._counts

    @property
    def count_uncertainty(self):
        """(np.array): The count uncertainty in each bin"""
        return self._count_uncerts

    @property
    def hi_edges(self):
        """(np.array or tuple of np.array): The high-value edges"""
        highs = [ax.hi_edges for ax in self._axes]
        return highs[0] if self.ndim == 1 else tuple(highs)

    @property
    def lo_edges(self):
        """(np.array or tuple of np.array): The low-value edges"""
        lows = [ax.lo_edges for ax in self._axes]
        return lows[0] if self.ndim == 1 else tuple(lows)
    
    @property
    def ndim(self):
        """(int): The number of dimensions"""
        return len(self._axes)
    
    @property
    def range(self):
        """(tuple or tuple of tuples: The [(low, high), ...] range of the axes"""
        ranges = [ax.range for ax in self._axes]
        return ranges[0] if self.ndim == 1 else tuple(ranges)

    @property
    def rates(self):
        """(np.array): The count rate of each bin; counts/width"""
        return self.counts / self._norm

    @property
    def rate_uncertainty(self):
        """(np.array): The count rate uncertainty of each bin"""
        return self.count_uncertainty / self._norm

    @property
    def shape(self):
        """(tuple): The shape of the Bins object"""
        return self._counts.shape
    
    @property
    def size(self):
        """(int or tuple): The size of the Bins object. The only difference
        between ``size`` and ``shape`` is that ``size`` returns a scalar for 
        a 1D Bins object"""
        shape = self.shape
        return shape[0] if self.ndim == 1 else shape

    @property
    def widths(self):
        """(np.array or tuple of np.array): The high-value edges"""
        widths = [ax.widths for ax in self._axes]
        return widths[0] if self.ndim == 1 else tuple(widths)

    @property
    def _norm(self):
        if getattr(self, '_cached_norm', None) is None:
            self._cached_norm = self._compute_norm(self._axes, self._weights)
        return self._cached_norm
        
    def contiguous_bins(self, axis=None):
        """Return a list of Bins, each one containing a continuous segment of 
        data.  This is done by comparing the edges of each bin, and if there is 
        a gap between edges, the data is split into separate Bin objects, each 
        containing a contiguous set of data.
        
        For multiple dimensions, this returns a list of lists.
            
        Returns:
            (list of :class:`BaseBins`)
        """
        if self._good_segments is None:
            self._good_segments = [ax.contiguous_segments() for ax in self._axes]
        
        if axis is not None:
            bins = [self.slice_axis(*seg.range, axis=axis) \
                    for seg in self._good_segments[axis]]
        
        else:
            bins = [[self.slice_axis(*seg.range, axis=i) \
                     for seg in self._good_segments[i]] \
                    for i in range(self.ndim)]        
        
        return bins[0] if self.ndim == 1 else bins

    @classmethod
    def from_rates(cls, rates, rate_uncerts, axes, weights=None, **kwargs):
        """Create a Bins object from count rates and uncertainties.
        
        Args:
            rates (np.array): The count rates
            rate_uncerts (np.array): The count rate uncertainties
            axes (tuple): One or more BinAxis objects (e.g. TimeBinAxis)
            weights (np.array, optional): The weights/exposure array
        
        Returns:
            (:class:`BaseBins`)
        """
        rates = np.asarray(rates)
        rate_uncerts = np.asarray(rate_uncerts)
        if weights is not None:
            weights = np.asarray(weights)
        
        norm = cls._compute_norm(axes, weights=weights)
        counts = rates * norm
        count_uncerts = rate_uncerts * norm
        return cls(counts, axes=axes, count_uncerts=count_uncerts, 
                   weights=weights, **kwargs)

    def integrate(self, axis=0, start=None, stop=None):
        """Integrate the Bins object over an axis (resulting in a reduction of
        dimension). Limits on the integration smaller than the full range can 
        be set.
        
        Args:
            axis (int): The index of the axis to integrate over
            start (int, optional): The start of the integration range.  The 
                                   default is the beginning of the available data
            start (int, optional): The end of the integration range.  The 
                                   default is the end of the available data.
        
        Returns:           
            (:class:`BaseBins`)
        """
        if axis < 0 or axis >= self.ndim:
            raise ValueError(f'Invalid axis: {axis}.')

        target_axis = self._axes[axis]
        num_bins = len(target_axis.lo_edges)

        # determine start and stop of the range to integrate
        if start is not None:
            start_idx = target_axis.index(start)
            if start_idx is None:
                start_idx = 0
        else:
            start_idx = 0
        
        if stop is not None:
            stop_idx = target_axis.index(stop)
            stop_idx = stop_idx + 1 if stop_idx is not None \
                       else len(target_axis)
        else:
            stop_idx = num_bins

        if start_idx >= stop_idx:
            raise ValueError(f'Invalid integration range: start ({start}) > ' \
                             f'stop ({stop}).')

        # extract the subset of data
        indexer = [slice(None)] * self._counts.ndim
        indexer[axis] = slice(start_idx, stop_idx)
        indexer = tuple(indexer)
        
        new_counts = self._counts[indexer].sum(axis=axis)
        new_uncerts = np.sqrt(np.sum(self._count_uncerts[indexer]**2, axis=axis))

        new_weights = None
        if self._weights is not None:
            if axis < self._weights.ndim:
                new_weights = self._weights[indexer[:self._weights.ndim]].sum(axis=axis)
            else:
                new_weights = self._weights.copy()

        # remove the integrated axis
        new_axes = tuple(ax for i, ax in enumerate(self._axes) if i != axis)
        
        # check to see if we are integrating a 1D object
        if len(new_axes) == 0:
            axis_cls = type(self._axes[0])
            new_axes = ( axis_cls(self._axes[0].lo_edges[start_idx],
                                  self._axes[0].hi_edges[stop_idx-1], 
                                  scale=self._axes[0].scale),)
            new_counts = np.atleast_1d(new_counts)
            new_uncerts = np.atleast_1d(new_uncerts)
            if new_weights is not None:
                new_weights = np.atleast_1d(new_weights)
        
        elif self._weights is not None and new_weights.ndim == 0:
            # broadcast weights over N-D object
            new_weights = np.full(len(new_axes[0]), float(new_weights))

        precalc = self._good_segments is not None

        # a subclass can define _integrate_map to define what the output object
        # class should be for this integration.
        if hasattr(self, '_integrate_map') and axis in self._integrate_map:
            target_class = self._integrate_map[axis]
            return target_class(new_counts, axes=new_axes, 
                                count_uncerts=new_uncerts, weights=new_weights,
                                precalc_good_segments=precalc)
        
        # otherwise, return a new BaseBins with N-1 dimensions from the original
        return BaseBins(new_counts, new_axes, count_uncerts=new_uncerts, 
                        weights=new_weights, precalc_good_segments=precalc)
        
    def iter_axis(self, axis=0):
        """Yields a length-1 slice along the specified axis.
        
        Args:
            axis (int): The index of the axis to slice
            
        Yields:
            (:class:`BaseBins``)
        """
        if axis < 0 or axis >= self.ndim:
            raise ValueError(f'Invalid axis: {axis}. Max axis is {len(self._axes)-1}')

        # the number of bins in the requested axis
        n_bins = len(self._axes[axis])

        # create the indexer to determine the axis we are slicing
        indexer = [slice(None)] * self.counts.ndim
        for i in range(n_bins):
            indexer[axis] = slice(i, i + 1)            
            yield self[tuple(indexer)]
    
    @classmethod
    def merge(cls, bins_list, axis=0, atol=1e-8):
        """Merge multiple BaseBins objects along a specific axis.
        
        Args:
            bins_list (list of :class:`Bins`): A list of Bins objects to merge
            axis (int): The dimension along which to merge the data
            atol (float): Tolerance for validating boundaries and overlaps
            
        Returns:
            (:class:`BaseBins`)
        """
        if len(bins_list) == 1:
            return bins_list[0]

        # sort based on the starting bound of the target axis.
        try:
            sorted_bins = sorted(bins_list, key=lambda b: b._axes[axis].range[0])
        except IndexError:
            raise ValueError(f'Invalid axis: {axis}.')

        # check type of the reference object
        reference_bin = sorted_bins[0]
        if not isinstance(reference_bin, cls):
            raise TypeError(f'Expected objects of type {cls.__name__}, ' \
                            f'but got {type(reference_bin).__name__}')

        # validate each object.  this validation include ensuring each object
        # matches the type of the reference object, that the objects do not 
        # overlap along the merging axis, and that the other axis match between
        # the objects.
        for i in range(1, len(sorted_bins)):
            prev_bin = sorted_bins[i-1]
            curr_bin = sorted_bins[i]
            
            if not isinstance(curr_bin, cls):
                raise TypeError(f'Item at sorted index {i} is not a {cls.__name__}')

            prev_axis = prev_bin._axes[axis]
            curr_axis = curr_bin._axes[axis]
            if prev_axis.range[1] > curr_axis.range[0] + atol:
                raise ValueError(
                    f'Overlap detected on axis {axis} between bins. '
                    f'Previous ends at {prev_axis.range[1]}, '
                    f'next starts at {curr_axis.range[0]}.'
                )
                
            for ax_idx in range(len(reference_bin._axes)):
                if ax_idx != axis:
                    if not reference_bin._axes[ax_idx].is_identical(
                        curr_bin._axes[ax_idx], atol=atol):
                        raise ValueError(f'Bin edges do not match on ' \
                                         f'non-target axis {ax_idx}.')

        # concatenate the axes along which the merge is being performed
        new_low = np.concatenate([b._axes[axis].lo_edges for b in sorted_bins])
        new_high = np.concatenate([b._axes[axis].hi_edges for b in sorted_bins])
        axis_class = type(reference_bin._axes[axis])
        new_axis = axis_class(new_low, new_high, 
                              scale=reference_bin._axes[axis].scale)
        
        # complete the list of axes for the new object
        new_axes = list(reference_bin._axes)
        new_axes[axis] = new_axis
        
        # concatenate the counts arrays
        new_counts = np.concatenate([b.counts for b in sorted_bins], axis=axis)
        new_uncerts = np.concatenate([b.count_uncertainty for b in sorted_bins],
                                      axis=axis)

        new_weights = None
        if reference_bin._weights is not None:
            if axis < reference_bin._weights.ndim:
                new_weights = np.concatenate([bin._weights for bin in sorted_bins], 
                                              axis=axis)
            else:
                new_weights = reference_bin._weights.copy()

        precalc = False
        if reference_bin._good_segments is not None:
            precalc = True
        
        return cls(new_counts, axes=new_axes, count_uncerts=new_uncerts, 
                   weights=new_weights, precalc_good_segments=precalc)

    def rebin(self, bin_func, *args, axis=0, start=None, stop=None, atol=1e-8, 
              **kwargs):
        """Rebin a BaseBins object along an axis given a binning function and 
        return a new Bins object.
        
        The binning function should take as input an array of counts, 
        array of exposures, and an array of bin edges. Additional arguments 
        specific to the function are allowed. The function should return an 
        array of the new counts, new exposure, and new edges.
        
        Args:
            bin_func (<function>): A binning function
            *args: Arguments to be passed to the binning function
            axis (int): The dimension along which to rebin the data
            start (float, optional): The value where rebinning begins. The 
                                     default is the beginning of the 
                                     available data.
            stop (float, optional): The value where rebinning ends.  The 
                                     default is the end of the available data.     
            atol (float): Tolerance for validating bin boundaries
        
        Returns:
            (:class:`BaseBins`)
        """
        if axis < 0 or axis >= len(self._axes):
            raise ValueError(f'Invalid axis: {axis}.')

        target_axis = self._axes[axis]
        num_bins = len(target_axis.lo_edges)
        
        # determine the array indices for the start and stop boundaries
        if start is not None:
            start_idx = target_axis.index(start)
            if start_idx is None:
                return self
        else:
            start_idx = 0

        if stop is not None:
            stop_idx = target_axis.index(stop)
            if stop_idx is None:
                return self
            else:
                stop_idx += 1
        else:
            stop_idx = num_bins

        if start_idx >= stop_idx:
            raise ValueError(f'Invalid rebin range: start ({start}) > ' \
                             f'stop ({stop}).')

        counts_parts, uncerts_parts, weights_parts = [], [], []
        lo_parts, hi_parts = [], []
        has_axis_weights = (self._weights is not None \
                            and axis < self._weights.ndim)

        def _append_raw_slice(s):
            idx = [slice(None)] * self.ndim
            idx[axis] = s
            idx = tuple(idx)
            counts_parts.append(self._counts[idx])
            uncerts_parts.append(self._count_uncerts[idx])
            if has_axis_weights:
                weights_parts.append(self._weights[idx[:self._weights.ndim]])
            lo_parts.append(target_axis.lo_edges[s])
            hi_parts.append(target_axis.hi_edges[s])
        
        # extract window before binning
        if start_idx > 0:
            _append_raw_slice(slice(0, start_idx))

        # extract window for binning
        idx = [slice(None)] * self.ndim
        idx[axis] = slice(start_idx, stop_idx)
        window_obj = self[tuple(idx)]

        # split into contiguous bins
        con_bins = window_obj.contiguous_bins()
        segments = con_bins if self.ndim == 1 else con_bins[axis]
        
        # rebin each contiguous segment independently
        for segment in segments:
            seg_axis = segment._axes[axis]
            old_edges = np.append(seg_axis.lo_edges, seg_axis.hi_edges[-1])

            # extract a 1D slice of the segment for binning
            indexer = [0] * self.ndim
            indexer[axis] = slice(None)
            indexer = tuple(indexer)

            counts_1d = segment._counts[indexer]
            uncert_1d = segment._count_uncerts[indexer]
            
            if segment._weights is not None and axis < segment._weights.ndim:
                weights_1d = segment._weights[indexer[:segment._weights.ndim]]
            else:
                weights_1d = segment._axes[axis].widths

            # call the binning algorithm
            _, _, _, new_edges = bin_func(counts_1d, uncert_1d, weights_1d, 
                                          old_edges, *args, **kwargs)

            # if the algorithm drops all bins in this segment, ignore it
            if len(new_edges) <= 1:
                continue

            # find where the new edges map to the segment's existing edges
            edge_indices = np.searchsorted(old_edges, new_edges[:-1])

            # apply the new index map to the full array
            counts_parts.append(
                np.add.reduceat(segment._counts, edge_indices, axis=axis)
            )
            uncerts_parts.append(
                np.sqrt(np.add.reduceat(segment._count_uncerts**2, edge_indices, 
                                        axis=axis))
            )
            if has_axis_weights:
                weights_parts.append(
                    np.add.reduceat(segment._weights, edge_indices, axis=axis)
                )
            lo_parts.append(new_edges[:-1])
            hi_parts.append(new_edges[1:])                                            
            
        # extract window after binning
        if stop_idx < num_bins:
            _append_raw_slice(slice(stop_idx, num_bins))
        
        new_counts = np.concatenate(counts_parts, axis=axis)
        new_uncerts = np.concatenate(uncerts_parts, axis=axis)
        if has_axis_weights:
            new_weights = np.concatenate(weights_parts, axis=axis)
        elif self._weights is not None:
            new_weights = self._weights.copy()
        else:
            new_weights = None
        
        axis_class = type(target_axis)
        new_axes = list(self._axes)
        new_axes[axis] = axis_class(np.concatenate(lo_parts), 
                                    np.concatenate(hi_parts),
                                    scale=target_axis.scale)
        
        precalc = False
        if self._good_segments is not None:
            precalc = True
        
        return self.__class__(new_counts, axes=tuple(new_axes), 
                              count_uncerts=new_uncerts, weights=new_weights,
                              precalc_good_segments=precalc)

        # merge the segments
        return self.__class__.merge(parts_to_merge, axis=axis)
        
    def slice_axis(self, lo_edge, hi_edge, axis=0):
        """Perform a slice over the range of bins on a given axis and return a
        new Bins object.  Note that lo_edge and hi_edge values that fall inside
        a bin will result in that bin being included.
        
        Args:
            lo_edge (float): The start of the slice
            hi_edge (float): The end of the slice
            axis (int): The index of the axis to slice
            
        Returns:
            (:class:`Bins`)
        """
        if axis < 0 or axis >= len(self._axes):
            raise ValueError(f'Invalid axis: {axis}. Max axis is {len(self._axes)-1}')

        # get the slice mask from the appropriate axis
        idx_slice = self._axes[axis].slice_mask(lo_edge, hi_edge)

        # create the indexer to determine the axis we are slicing
        indexer = [slice(None)] * self._counts.ndim
        indexer[axis] = idx_slice
        
        # perform the index slice        
        return self[tuple(indexer)]

    @classmethod
    def sum(cls, bins_list, atol=1e-8, sum_weights=False):
        """Sum multiple Bins objects together if they have the same bin edges.
  
        Note:
            Count uncertainties are summed in quadrature.
      
        Args:
            bins_list (list): A list of Bins objects to sum
            atol (float): Tolerance for validating that the axes match
            sum_weights (bool, optional): If True, sum the weights, otherwise,
                                          average them.
            
        Returns:
            (:class:`Bins`)
        """            
        if len(bins_list) == 1:
            return bins_list[0]

        # use the first object as the reference
        reference_bin = bins_list[0]
        
        if not isinstance(reference_bin, cls):
            raise TypeError(f'Expected objects of type {cls.__name__}, '
                            f'but got {type(reference_bin).__name__}')

        # make sure the other objects are the correct type
        for i, other_bin in enumerate(bins_list[1:], start=1):
            if not isinstance(other_bin, cls):
                raise TypeError(f'Item at index {i} is not a {cls.__name__}')
                
            # check that the bin edges match on all axes
            for axis_idx, (ref_axis, other_axis) \
                in enumerate(zip(reference_bin._axes, other_bin._axes)):
                if not ref_axis.is_identical(other_axis, atol=atol):
                    raise ValueError(f'Bin edges do not match on axis ' \
                                     f'{axis_idx} for item at index {i}.')

        total_counts = np.add.reduce([bins._counts for bins in bins_list])
        count_uncerts = np.sqrt(
            np.add.reduce([np.square(bins._count_uncerts) for bins in bins_list])
        )
        precalc = reference_bin._good_segments is not None

        # sum or average the weights
        new_weights = None
        if reference_bin._weights is not None:
            total_weights = np.add.reduce([bins._weights for bins in bins_list])
            new_weights = total_weights if sum_weights \
                          else total_weights / len(bins_list)
             
        return cls(total_counts, axes=reference_bin._axes, 
                   count_uncerts=count_uncerts, weights=new_weights, 
                   precalc_good_segments=precalc)

    @staticmethod
    def _compute_norm(axes, weights=None):
        """Calculate the normalization array from axes and optional weights."""
        ndim = len(axes)
        
        if weights is not None:
            weights = np.asarray(weights)
            # reshape to broadcast across trailing dimensions if 
            # weights.ndim < ndim e.g., (T,) -> (T, 1) for a 2D (T, E) array
            w_shape = weights.shape + (1,) * (ndim - weights.ndim)
            return weights.reshape(w_shape)
        
        if ndim == 1:
            return axes[0].widths
            
        # for N-D without weights, broadcast and multiply the 1D axis widths
        grids = np.ix_(*[ax.widths for ax in axes])
        total_norm = grids[0]
        for g in grids[1:]:
            total_norm = total_norm * g
            
        return total_norm
    
    def __getitem__(self, s):
        """Return an index slice of the Bins object.
        
        Args:
            s (int, slice): The index or slice into the Bins array
        """
        if not isinstance(s, tuple):
            s = (s,)
        
        sliced_counts = self._counts[s]
        sliced_uncerts = self._count_uncerts[s]

        sliced_axes = list(self._axes)
        for i, k in enumerate(s):
            if (k is not ...) and (k is not None) and (i < len(self._axes)):
                if not (isinstance(k, slice) and k == slice(None)):
                    sliced_axes[i] = self._axes[i][k]
        
        sliced_weights = None
        if self._weights is not None:
            w_slice = s[:self._weights.ndim]
            sliced_weights = self._weights[w_slice] if w_slice else self._weights
        
        precalc = False
        if self._good_segments is not None:
            precalc = True
        
        return type(self)(sliced_counts, axes=tuple(sliced_axes), 
                          count_uncerts=sliced_uncerts, 
                          weights=sliced_weights,
                          precalc_good_segments=precalc)

    def __iter__(self):
        """Default iteration over the primary axis (axis 0)."""
        return self.iter_axis(axis=0)
    
    def __len__(self):
        return len(self._axes[0])
    
    def __repr__(self):
        s = f'<{self.__class__.__name__}: {len(self)} bins;\n'
        s += f' range {self.range}>'
        return s


class Bins(BaseBins):
    """1D histogram containing counts.  Either `lo_edges` and `hi_edges` must
    be set, or `axes` must be set.
    
    Parameters:
        counts (np.array): The array of counts in each bin
        lo_edges (np.array, optional): The lower boundary edges of the bins
        hi_edges (np.array, optional): The upper boundary edges of the bins
        axes (tuple, optional): One or more BinAxis objects (e.g. TimeBinAxis)
        count_uncerts (np.array, optional): An array the same length as `counts`
                                            if the uncertainty is not Poisson.
        precalc_good_segments (bool, optional): If set, the contiguous segments
                                                are calculated upon initialization
    """
    _axis_class = BinAxis

    def __init__(self, counts, lo_edges=None, hi_edges=None, axes=None, 
                 **kwargs):
        
        if axes is None:
            if (lo_edges is None) or (hi_edges is None):
                raise ValueError('Must provide either (low_edges, high_edges) '\
                                 'or (axes)')
            axes = ( self._axis_class(lo_edges, hi_edges, 
                                      scale=kwargs.pop('scale', 'linear')), )
        
        super().__init__(counts, axes, **kwargs)
    
    @classmethod
    def from_rates(cls, rates, rate_uncerts, lo_edges=None, hi_edges=None, 
                   axes=None, **kwargs):
        """Create a Bins object from count rates and uncertainties.
        
        Args:
            rates (np.array): The count rates
            rate_uncerts (np.array): The count rate uncertainties
            lo_edges (np.array, optional): The lower boundary edges of the bins
            hi_edges (np.array, optional): The upper boundary edges of the bins
            axes (tuple, optional): One or more BinAxis objects (e.g. TimeBinAxis)
        
        Returns:
            (:class:`Bins`)
        """
        if axes is None:
            if (lo_edges is None) or (hi_edges is None):
                raise ValueError('Must provide either (low_edges, high_edges) '\
                                 'or (axes)')
            axes = ( cls._axis_class(lo_edges, hi_edges, 
                                     scale=kwargs.pop('scale', 'linear')), )
        
        return super().from_rates(rates, rate_uncerts, axes, **kwargs)
        
    def slice(self, lo_edge, hi_edge):
        """Slice the Bins object
        
        Args:
            lo_edge (float): The start of the slice
            hi_edge (float): The end of the slice
        
        Returns:
            (:class:`Bins`)
        """
        return super().slice_axis(lo_edge, hi_edge, axis=0)


class BaseExposureBins(BaseBins):
    """A primitive class defining a set of histogram bins with exposure.
    The number of counts in each bin are assumed to be represented by a Poisson
    distribution unless the `count_uncerts` argument is specified with the 
    defined count uncertainties.
    
    Parameters:
        counts (np.array): The array of counts in each bin
        axes (tuple): One or more BinAxis objects (e.g. TimeBinAxis)
        exposure (np.array): The exposure array
        count_uncerts (np.array, optional): An array the same length as `counts`
                                            if the uncertainty is not Poisson.
        precalc_good_segments (bool, optional): If set, the contiguous segments
                                                are calculated upon initialization
    """
    def __init__(self, counts, axes, exposure=None, count_uncerts=None, 
                 precalc_good_segments=True, **kwargs):            

        if exposure is None:
            exposure = kwargs.pop('weights', None)
        else:
            kwargs.pop('weights', None)
        
        if exposure is None:
            raise ValueError('exposure must be specified')

        super().__init__(counts, axes, count_uncerts=count_uncerts, 
                         weights=exposure, 
                         precalc_good_segments=precalc_good_segments)

    @property
    def exposure(self):
        """(np.array): The exposure of each bin"""
        return self._weights
    
    @classmethod
    def from_rates(cls, rates, rate_uncerts, axes, exposure, **kwargs):
        """Create a BaseExposureBins object from count rates and uncertainties.
        
        Args:
            rates (np.array): The count rates
            rate_uncerts (np.array): The count rate uncertainties
            axes (tuple): One or more BinAxis objects (e.g. TimeBinAxis)
            exposure (np.array): The exposure array
        
        Returns:
            (:class:`BaseExposureBins`)
        """
        return super().from_rates(rates, rate_uncerts, axes, 
                                  weights=exposure, **kwargs)
        
        
class ExposureBins(BaseExposureBins):
    """1D histogram containing counts, modified with exposure information.  
    Either `lo_edges` and `hi_edges` must be set, or `axes` must be set.
    
    Parameters:
        counts (np.array): The array of counts in each bin
        lo_edges (np.array, optional): The lower boundary edges of the bins
        hi_edges (np.array, optional): The upper boundary edges of the bins
        exposure (np.array): The exposure array
        axes (tuple, optional): One or more BinAxis objects (e.g. TimeBinAxis)
        count_uncerts (np.array, optional): An array the same length as `counts`
                                            if the uncertainty is not Poisson.
        precalc_good_segments (bool, optional): If set, the contiguous segments
                                                are calculated upon initialization
    """
    _axis_class = BinAxis
    
    def __init__(self, counts, lo_edges=None, hi_edges=None, exposure=None,
                 axes=None, **kwargs):
        
        if axes is None:
            if (lo_edges is None) or (hi_edges is None):
                raise ValueError('Must provide either (low_edges, high_edges) '\
                                 'or (axes)')
            axes = ( self._axis_class(lo_edges, hi_edges, 
                                      scale=kwargs.pop('scale', 'linear')), )
        
        super().__init__(counts, axes, exposure, **kwargs)

    @classmethod
    def from_rates(cls, rates, rate_uncerts, lo_edges=None, hi_edges=None, 
                   exposure=None, axes=None, **kwargs):
        """Create an ExposureBins object from count rates and uncertainties.
        
        Args:
            rates (np.array): The count rates
            rate_uncerts (np.array): The count rate uncertainties
            lo_edges (np.array, optional): The lower boundary edges of the bins
            hi_edges (np.array, optional): The upper boundary edges of the bins
            exposure (np.array): The exposure array
            axes (tuple, optional): One or more BinAxis objects (e.g. TimeBinAxis)
        
        Returns:
            (:class:`ExposureBins`)
        """
        if axes is None:
            if (lo_edges is None) or (hi_edges is None):
                raise ValueError('Must provide either (low_edges, high_edges) '\
                                 'or (axes)')
            axes = ( cls._axis_class(lo_edges, hi_edges, 
                                     scale=kwargs.pop('scale', 'linear')), )
        
        return super().from_rates(rates, rate_uncerts, axes, exposure=exposure,
                                  **kwargs)
        
    def slice(self, lo_edge, hi_edge):
        """Slice the Bins object
        
        Args:
            lo_edge (float): The start of the slice
            hi_edge (float): The end of the slice
        
        Returns:
            (:class:`ExposureBins`)
        """
        return super().slice_axis(lo_edge, hi_edge, axis=0)
    
    def __repr__(self):
        s = '<{0}: {1} bins;\n'.format(self.__class__.__name__, self.size)
        s += ' range {0};\n'.format(self.range)
        if self._good_segments is not None:
            s += ' {0} contiguous segments>'.format(len(self._good_segments))
        return s


class ChannelBins(ExposureBins):
    """A class defining a set of Energy Channel bins.

    Parameters:
        counts (np.array): The array of counts in each bin
        lo_edges (np.array): The low-value edges of the bins
        hi_edges (np.array): The high-value edges of the bins
        exposure (np.array): The exposure of each bin
        count_uncerts (np.array, optional): An array the same length as `counts`
                                            if the uncertainty is not Poisson.
        precalc_good_segments (bool, optional): If True, calculates contiguous
                                                bin segments on initialization.
                                                Default is True.
    """
    _axis_class = ChannelBinAxis
    
    @property
    def chan_nums(self):
        """(np.array): The channel numbers"""
        return self.axes.chan_nums

    @classmethod
    def sum(cls, bins_list, atol=1e-8):
        """Sum multiple ChannelBins objects together if they have the same bin 
        edges.
  
        Note:
            Count uncertainties are summed in quadrature.
      
        Args:
            bins_list (list): A list of ChannelBins objects to sum
            atol (float): Tolerance for validating that the axes match
            
        Returns:
            (:class:`ChannelBins`)
        """
        return super().sum(bins_list, atol=atol, sum_weights=True)     


class TimeBins(ExposureBins):
    """A class defining a set of Time History (lightcurve) bins.

    Parameters:
        counts (np.array): The array of counts in each bin
        lo_edges (np.array): The low-value edges of the bins
        hi_edges (np.array): The high-value edges of the bins
        exposure (np.array): The exposure of each bin
        count_uncerts (np.array, optional): An array the same length as `counts`
                                            if the uncertainty is not Poisson.
        precalc_good_segments (bool, optional): If True, calculates contiguous
                                                bin segments on initialization.
                                                Default is True.
    """
    _axis_class = TimeBinAxis

    def rebin(self, bin_func, *args, axis=0, start=None, stop=None, atol=1e-8, 
              **kwargs):

        # for backwards compatibility
        if 'tstart' in kwargs:
            start = kwargs.pop('tstart')
        if 'tstop' in kwargs:
            stop = kwargs.pop('tstop')
        return super().rebin(bin_func, *args, axis=axis, start=start, stop=stop,
                             atol=1e-8, **kwargs)
 

class EnergyBins(ExposureBins):
    """A class defining a set of Energy (count spectra) bins.

    Parameters:
        counts (np.array): The array of counts in each bin
        lo_edges (np.array): The low-value edges of the bins
        hi_edges (np.array): The high-value edges of the bins
        exposure (np.array): The exposure of each bin
        count_uncerts (np.array, optional): An array the same length as `counts`
                                            if the uncertainty is not Poisson.
        precalc_good_segments (bool, optional): If True, calculates contiguous
                                                bin segments on initialization.
                                                Default is True.
    """
    _axis_class = EnergyBinAxis
 
    @property
    def rates_per_kev(self):
        """(np.array): Differential count rate"""
        return self.rates / self.widths

    @property
    def rate_uncertainty_per_kev(self):
        """(np.array): Differential rate uncertainty"""
        return self.rate_uncertainty / self.widths

    def rebin(self, bin_func, *args, axis=0, start=None, stop=None, atol=1e-8, 
              **kwargs):
        
        # for backwards compatibility
        if 'emin' in kwargs:
            start = kwargs.pop('emin')
        if 'emax' in kwargs:
            stop = kwargs.pop('emax')
        return super().rebin(bin_func, *args, axis=axis, start=start, stop=stop,
                             atol=1e-8, **kwargs)
    
    @classmethod
    def sum(cls, bins_list, atol=1e-8):
        """Sum multiple EnergyBins objects together if they have the same bin 
        edges.
  
        Note:
            Count uncertainties are summed in quadrature.
      
        Args:
            bins_list (list): A list of EnergyBins objects to sum
            atol (float): Tolerance for validating that the axes match
            
        Returns:
            (:class:`EnergyBins`)
        """
        return super().sum(bins_list, atol=atol, sum_weights=True)     


class BaseTimeSpectraBins(BaseExposureBins):
    """Intermediate base class for 2D Time-Channel and Time-Energy bins.
    Manages the shared Time axis (axis 0), exposure, and spectrum quality flags.
    """
    def __init__(self, counts, axes=None, exposure=None, quality=None, **kwargs):
        
        super().__init__(counts, axes=axes, exposure=exposure, **kwargs)
        
        if quality is not None:
            try:
                iter(quality)
                self._quality = np.asarray(quality).ravel()
            except:
                raise TypeError('quality must be an iterable')
            if self._quality.size != self.num_times:
                raise ValueError('quality must be same length as tstart')
        else:
            self._quality = np.zeros(self.num_times)

    @property
    def num_chans(self):
        """(int): The number of energy channels"""
        return len(self._axes[1])

    @property
    def num_times(self):
        """(int): The number of time bins"""
        return len(self._axes[0])

    @property
    def quality(self):
        """(np.array): The spectrum quality flag"""
        return self._quality

    @property
    def time_axis(self):
        """(:class:`TimeBinAxis`): The time axis (axis 0)"""
        return self._axes[0]

    @property
    def time_centroids(self):
        """(np.array): The centroids of the time bins"""
        return self._axes[0].centroids

    @property
    def time_range(self):
        """(float, float): The (low, high) time range"""
        return self._axes[0].range

    @property
    def time_widths(self):
        """(np.array): The widths of the time bins"""
        return self._axes[0].widths

    @property
    def tstart(self):
        """(np.array): The start times of the time bins"""
        return self._axes[0].lo_edges

    @property
    def tstop(self):
        """(np.array): The stop times of the time bins"""
        return self._axes[0].hi_edges

    def contiguous_time_bins(self):
        """Return a list of TimeEnergyBins, each one containing a contiguous
        time segment of data.  This is done by comparing the edges of each time
        bin, and if thereis a gap between edges, the data is split into 
        separate TimeEnergyBin objects, each containing a time-contiguous set 
        of data.
        
        Returns:
            (list of :class:`BaseTimeSpectraBins`)
        """
        return self.contiguous_bins(axis=0)

    def get_exposure(self, time_ranges=None, scale=False):
        """Calculate the total exposure of a time range or time ranges of data
        
        Args:
            time_ranges ([(float, float), ...], optional): 
                The time range or time ranges over which to calculate the 
                exposure. If omitted, calculates the total exposure of the data        
            scale (bool, optional): 
                If True and the time ranges don't match up with the data binning, 
                will scale the exposure based on the requested time range. 
                Default is False.
        
        Returns:
            (float)
        """
        if time_ranges is None:
            time_ranges = [self.time_range]
        try:
            iter(time_ranges[0])
        except:
            time_ranges = [time_ranges]
        exposure = 0.0

        for i in range(len(time_ranges)):
            mask = self.axes[0].slice_mask(*self._assert_range(time_ranges[i]))
            dt = (time_ranges[i][1] - time_ranges[i][0])
            data_exp = self.exposure[mask].sum()
            dts = self.time_widths[mask].sum()
            if dts > 0:
                if scale:
                    exposure += data_exp * (dt / dts)
                else:
                    exposure += data_exp

        return exposure

    def integrate_time(self, tstart=None, tstop=None):
        """Integrate the histogram over the time axis (producing a count rate
        spectrum). Limits on the integration smaller than the full range can 
        be set.
        
        Args:
            tstart (float, optional): 
                The low end of the integration range. If not set, uses the 
                lowest time edge of the histogram
            tstop (float, optional): 
                The high end of the integration range. If not set, uses the 
                highest time edge of the histogram
        
        Returns:           
            (:class:`EnergyBins` or :class:`ChannelBins`)
        """
        return self.integrate(axis=0, start=tstart, stop=tstop)

    def rebin_time(self, method, *args, tstart=None, tstop=None, **kwargs):
        """Rebin the BaseTimeSpectraBins object along the time axis given a 
        binning function and return a new BaseTimeSpectraBins object 
        
        The binning function should take as input an array of counts, 
        array of exposures, and an array of bin edges. Additional arguments 
        specific to the function are allowed. The function should return an 
        array of the new counts, new exposure, and new edges.
        
        Args:
            method (<function>): A binning function
            *args:  Arguments to be passed to the binning function
            tstart (float, optional): 
                If set, defines the start time of the BaseTimeSpectraBins to be 
                binned, otherwise binning will begin at the time of the first 
                bin edge.
            tstop (float, optional): 
                If set, defines the end time of the BaseTimeSpectraBins to be 
                binned, otherwise binning will end at the time of the last 
                bin edge.
        
        Returns:       
            (:class:`BaseTimeSpectraBins`)
        """
        return self.rebin(method, *args, axis=0, start=tstart, stop=tstop, 
                          **kwargs)
    
    def slice_time(self, tstart, tstop):
        """Perform a slice over a time range and return a new BaseTimeSpectraBins 
        object. Note that tstart and tstop values that fall inside a bin will 
        result in that bin being included.
        
        Args:
            tstart (float): The start of the slice
            tstop (float): The end of the slice
        
        Returns:           
            (:class:`BaseTimeSpectraBins`)
        """
        return self.slice_axis(tstart, tstop, axis=0)

    @classmethod
    def merge_time(cls, histos, atol=1e-8):
        """Merge multiple BaseTimeSpectraBins together along the time axis.
        
        Args:
            histos (list of :class:`BaseTimeSpectraBins`): 
                A list containing the BaseTimeSpectraBins to be merged
        
        Returns:
            (:class:`BaseTimeSpectraBins`)
        """
        return cls.merge(histos, axis=0, atol=atol)

    def _assert_range(self, valrange):
        assert valrange[0] <= valrange[1], \
            'Range must be in increasing order: (lo, hi)'
        return valrange


class TimeChannelBins(BaseTimeSpectraBins):
    """A class defining a set of 2D Time/Energy-Channel bins.

    Parameters:
        counts (np.array): The array of counts in each bin
        tstart (np.array): The low-value edges of the time bins
        tstop (np.array): The high-value edges of the time bins
        exposure (np.array): The exposure of each bin
        chan_nums (np.array): The channel numbers in ascending order
        axes (tuple, optional): A 2-tuple of (TimeBinAxis, ChannelBinAxis)
        count_uncerts (np.array, optional): An array the same length as `counts`
                                            if the uncertainty is not Poisson.
        quality (np.array, optional): The spectrum quality flag
        precalc_good_segments (bool, optional): If True, calculates the 
                                                good time and channel segments 
                                                on initialization.    
    """
    _integrate_map = {0: ChannelBins, 1: TimeBins}
    
    def __init__(self, counts, tstart=None, tstop=None, exposure=None, 
                 chan_nums=None, axes=None, quality=None, **kwargs):

        if axes is None:
            if any(x is None for x in (tstart, tstop, chan_nums)):
                raise ValueError('Must provide either (tstart, tstop, chan_nums) '
                                 'or axes')
            time_axis = TimeBinAxis(tstart, tstop)
            channel_axis = ChannelBinAxis(chan_lo=chan_nums, chan_hi=chan_nums)
            axes = (time_axis, channel_axis)
        
        super().__init__(counts, axes=axes, exposure=exposure, quality=quality,
                         **kwargs)
                         
    @property
    def chan_nums(self):
        """(np.array): The channel numbers"""
        return self._axes[1].chan_nums

    @property
    def channel_axis(self):
        """(:class:`ChannelBinAxis`): The channel axis (axis 1)"""
        return self._axes[1]
    
    @property
    def channel_range(self):
        """(int, int): The channel number range"""
        return self.axes[1].range
    
    def apply_ebounds(self, ebounds):
        """Apply an energy bounds calibration and return a TimeEnergyBins 
        object.
        
        Args:
            ebounds (:class:`Ebounds`): The energy bounds. Must match the number
                                        of channels as this object.
        
        Returns:
            (:class:`TimeEnergyBins`)
        """
        if not isinstance(ebounds, Ebounds):
            raise TypeError('ebounds must be an Ebounds object')

        if ebounds.num_intervals != self.num_chans:
            raise ValueError('ebounds must have the same number of channels ' \
                             'as this object.')

        return TimeEnergyBins(self.counts, self.tstart, self.tstop,
                              self.exposure, ebounds.low_edges(),
                              ebounds.high_edges(), 
                              count_uncerts=self.count_uncertainty,
                              quality=self._quality)

    def contiguous_channel_bins(self):
        """Return a list of TimeChannelBins, each one containing a contiguous
        channel segment of data.  This is done by comparing adjacent channel 
        numbers, and if there is a gap between channels, the data is split into 
        separate TimeChannelBins objects, each containing a 
        channel-contiguous set of data.
        
        Returns:
            (list of :class:`TimeChannelBins`)
        """
        return self.contiguous_bins(axis=1)

    def integrate_channels(self, chan_min=None, chan_max=None):
        """Integrate the histogram over the channel axis (producing a 
        lightcurve). Limits on the integration smaller than the full range can 
        be set.
        
        Args:
            chan_min (int, optional): 
                The low end of the integration range. If not set, uses the 
                lowest energy channel of the histogram
            chan_max (int, optional): 
                The high end of the integration range. If not set, uses the 
                highest energy channel of the histogram
        
        Returns:           
            (:class:`TimeBins`)
        """
        return self.integrate(axis=1, start=chan_min, stop=chan_max)

    def rebin_channels(self, method, *args, chan_min=None, chan_max=None, 
                       **kwargs):
        """Rebin the TimeChannelBins object along the energy axis given a 
        binning function and return a new TimeChannelBins object.
        
        The binning function should take as input an array of counts, 
        array of exposures, and an array of bin edges. Additional arguments 
        specific to the function are allowed. The function should return an 
        array of the new counts, new exposure, and new edges.
        
        Args:
            method (<function>):  A binning function
            *args:  Arguments to be passed to the binning function
            chan_min (int, optional): 
                If set, defines the starting channel of the TimeChannelBins 
                to be binned, otherwise binning will begin at the the first 
                channel.
            chan_max (int, optional): 
                If set, defines the ending channel of the TimeChannelBins to 
                be binned, otherwise binning will end at the last channel.
        
        Returns:        
            (:class:`TimeChannelBins`)
        """
        return self.rebin(method, *args, axis=1, start=chan_min, stop=chan_max,
                          **kwargs)

    def slice_channels(self, chan_min, chan_max):
        """Perform a slice over an energy range and return a new TimeChannelBins 
        object. Note that chan_min and chan_max values that fall inside a bin will 
        result in that bin being included.
        
        Args:
            emin (float): The start of the slice
            emax (float): The end of the slice
        
        Returns:           
            (:class:`TimeChannelBins`)
        """
        return self.slice_axis(chan_min, chan_max, axis=1)

    @classmethod
    def from_rates(cls, rates, rate_uncerts, tstart=None, tstop=None, 
                   exposure=None, chan_nums=None, axes=None, **kwargs):
        """Create an TimeChannelBins object from count rates and uncertainties.
        
        Args:
            rates (np.array): The count rates
            rate_uncerts (np.array): The count rate uncertainties
            tstart (np.array): The low-value edges of the time bins
            tstop (np.array): The high-value edges of the time bins
            exposure (np.array): The exposure of each bin
            chan_nums (np.array): The channel numbers in ascending order
            axes (tuple, optional): A 2-tuple of (TimeBinAxis, ChannelBinAxis)
            quality (np.array, optional): The spectrum quality flag
            precalc_good_segments (bool, optional): If True, calculates the 
                                                    good time and energy 
                                                    segments on initialization.    
        
        Returns:
            (:class:`TimeChannelBins`)
        """
        if axes is None:
            if any(x is None for x in (tstart, tstop, chan_nums)):
                raise ValueError('Must provide either (tstart, tstop, chan_nums) '
                                 'or (axes)')
            axes = (TimeBinAxis(tstart, tstop), 
                    ChannelBinAxis(chan_nums, chan_nums))

        return super().from_rates(rates, rate_uncerts, axes, exposure=exposure,
                                  **kwargs)        
        
    @classmethod
    def merge_channels(cls, histos, atol=1e-8):
        """Merge multiple TimeChannelBins together along the channel axis.
        
        Args:
            histos (list of :class:`TimeChannelBins`): 
                A list containing the TimeChannelBins to be merged
        
        Returns:
            (:class:`TimeChannelBins`)
        """
        return cls.merge(histos, axis=1, atol=atol)

    def __repr__(self):
        s = '<{0}: {1} time bins;\n'.format(self.__class__.__name__,
                                            self.num_times)
        s += ' time range {0};\n'.format(self.time_range)
        if self._good_segments is not None:
            s += ' {0} time segments;\n'.format(len(self._good_segments[0]))

        s += ' {0} channels;\n'.format(self.num_chans)
        s += ' channel range {0}'.format(self.channel_range)
        if self._good_segments is not None:
            s += ';\n {0} channel segments'.format(len(self._good_segments[1]))

        return s+'>'


class TimeEnergyBins(BaseTimeSpectraBins):
    """A class defining a set of 2D Time-Energy bins.
    
    Parameters:
        counts (np.array): The 2D array of counts with shape (num_times, num_chans)
        tstart (np.array, optional): The lower time edges of the bins (num_times,)
        tstop (np.array, optional): The upper time edges of the bins (num_times,)
        exposure (np.array, optional): The exposure of each time bin (num_times,)
        emin (np.array, optional): The lower energy edges of the bins (num_chans,)
        emax (np.array, optional): The upper energy edges of the bins (num_chans,)
        axes (tuple, optional): A 2-tuple of (TimeBinAxis, EnergyBinAxis)
        count_uncerts (np.array, optional): 2D array of count uncertainties of
                                            shape (num_times, num_chans) if the
                                            uncertainty is not Poisson.
        quality (np.array, optional): The spectrum quality flag (num_times,)
        precalc_good_segments (bool, optional): If set, contiguous segments are 
                                                calculated upon initialization   
    """
    _integrate_map = {0: EnergyBins, 1: TimeBins}
    
    def __init__(self, counts, tstart=None, tstop=None, exposure=None,
                 emin=None, emax=None, axes=None, quality=None, **kwargs):
        
        if axes is None:
            if any(x is None for x in (tstart, tstop, emin, emax)):
                raise ValueError('Must provide either (tstart, tstop, emin, ' \
                                 'emax) or axes')
            time_axis = TimeBinAxis(tstart, tstop)
            energy_axis = EnergyBinAxis(emin, emax)
            axes = (time_axis, energy_axis)
        
        super().__init__(counts, axes=axes, exposure=exposure, quality=quality,
                         **kwargs)
            
    @property
    def chan_widths(self):
        """(np.array): The widths of the energy channels"""
        return self._axes[1].widths

    @property
    def emax(self):
        """(np.array): The upper edges of the energy bins"""
        return self._axes[1].hi_edges

    @property
    def emin(self):
        """(np.array): The lower edges of the energy bins"""
        return self._axes[1].lo_edges
    
    @property
    def energy_axis(self):
        """(:class:`EnergyBinAxis`): The energy axis (axis 1)"""
        return self._axes[1]

    @property
    def energy_centroids(self):
        """(np.array): The centroids of the energy channels"""
        return self._axes[1].centroids

    @property
    def energy_range(self):
        """(float, float): The (low, high) energy range"""
        return self._axes[1].range

    @property
    def rates_per_kev(self):
        """(np.array): The differential rates in units of counts/s/keV"""
        return self.counts / (self._weights[:, np.newaxis] \
                              * self.chan_widths[np.newaxis,:])
    
    @property
    def rate_uncertainty_per_kev(self):
        """The differential rate uncertainty in units of counts/s/keV"""
        return self.rate_uncertainty / self.chan_widths[np.newaxis, :]

    def contiguous_energy_bins(self):
        """Return a list of TimeEnergyBins, each one containing a contiguous
        energy segment of data.  This is done by comparing the edges of each
        energy bin, and if thereis a gap between edges, the data is split into 
        separate TimeEnergyBin objects, each containing an energy-contiguous set 
        of data.
        
        Returns:
            (list of :class:`TimeEnergyBins`)
        """
        return self.contiguous_bins(axis=1)

    def integrate_energy(self, emin=None, emax=None):
        """Integrate the histogram over the energy axis (producing a lightcurve).
        Limits on the integration smaller than the full range can be set.
        
        Args:
            emin (float, optional): 
                The low end of the integration range. If not set, uses the 
                lowest energy edge of the histogram
            emax (float, optional): 
                The high end of the integration range. If not set, uses the 
                highest energy edge of the histogram
        
        Returns:           
            (:class:`TimeBins`)
        """
        return self.integrate(axis=1, start=emin, stop=emax)

    def rebin_energy(self, method, *args, emin=None, emax=None, **kwargs):
        """Rebin the TimeEnergyBins object along the energy axis given a binning 
        function and return a new TimeEnergyBins object.
        
        The binning function should take as input an array of counts, 
        array of exposures, and an array of bin edges. Additional arguments 
        specific to the function are allowed. The function should return an 
        array of the new counts, new exposure, and new edges.
        
        Args:
            method (<function>):  A binning function
            *args:  Arguments to be passed to the binning function
            emin (float, optional): 
                If set, defines the starting edge of the TimeEnergyBins to be 
                binned, otherwise binning will begin at the the first bin edge.
            emax (float, optional): 
                If set, defines the ending edge of the TimeEnergyBins to be 
                binned, otherwise binning will end at the last bin edge.
        
        Returns:        
            (:class:`TimeEnergyBins`)
        """
        return self.rebin(method, *args, axis=1, start=emin, stop=emax, 
                          **kwargs)
    
    def slice_energy(self, emin, emax):
        """Perform a slice over an energy range and return a new TimeEnergyBins 
        object. Note that emin and emax values that fall inside a bin will 
        result in that bin being included.
        
        Args:
            emin (float): The start of the slice
            emax (float): The end of the slice
        
        Returns:           
            (:class:`TimeEnergyBins`)
        """
        return self.slice_axis(emin, emax, axis=1)

    @classmethod
    def from_rates(cls, rates, rate_uncerts, tstart=None, tstop=None, 
                   exposure=None, emin=None, emax=None, axes=None, **kwargs):
        """Create an TimeEnergyBins object from count rates and uncertainties.
        
        Args:
            rates (np.array): The count rates
            rate_uncerts (np.array): The count rate uncertainties
            tstart (np.array): The lower time edges of the bins (num_times,)
            tstop (np.array): The upper time edges of the bins (num_times,)
            exposure (np.array): The exposure of each time bin (num_times,)
            emin (np.array): The lower energy edges of the bins (num_chans,)
            emax (np.array): The upper energy edges of the bins (num_chans,)
            axes (tuple, optional): A 2-tuple of (TimeBinAxis, EnergyBinAxis)
            quality (np.array, optional): The spectrum quality flag (num_times,)
            precalc_good_segments (bool, optional): If True, calculates the 
                                                    good time and energy 
                                                    segments on initialization.        

        Returns:
            (:class:`TimeEnergyBins`)
        """
        if axes is None:
            if any(x is None for x in (tstart, tstop, emin, emax)):
                raise ValueError('Must provide either (tstart, tstop, emin, ' \
                                 'emax) or (axes)')
            axes = (TimeBinAxis(tstart, tstop), EnergyBinAxis(emin, emax))
            
        return super().from_rates(rates, rate_uncerts, axes, 
                                  exposure=exposure, **kwargs)

    @classmethod
    def merge_energy(cls, histos, atol=1e-8):
        """Merge multiple TimeEnergyBins together along the energy axis.
        
        Args:
            histos (list of :class:`TimeEnergyBins`): 
                A list containing the TimeEnergyBins to be merged
        
        Returns:
            (:class:`TimeEnergyBins`)
        """
        return cls.merge(histos, axis=1, atol=atol)

    def __repr__(self):
        s = '<{0}: {1} time bins;\n'.format(self.__class__.__name__,
                                            self.num_times)
        s += ' time range {0};\n'.format(self.time_range)
        if self._good_segments is not None:
            s += ' {0} time segments;\n'.format(len(self._good_segments[0]))

        s += ' {0} energy bins;\n'.format(self.num_chans)
        s += ' energy range {0}'.format(self.energy_range)
        if self._good_segments is not None:
            s += ';\n {0} energy segments'.format(len(self._good_segments[1]))

        return s+'>'
