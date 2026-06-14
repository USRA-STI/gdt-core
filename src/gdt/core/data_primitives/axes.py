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
from .ranges import Range, TimeRange, EnergyRange, ChannelRange

from .intervals import Intervals, Ebounds

__all__ = ['BinAxis', 'ChannelBinAxis', 'EnergyBinAxis', 'TimeBinAxis']


class BaseBinAxis:
    """The base class for an axis (e.g. time, energy) of binned data.
        
    Parameters:
        lo_edges (np.array): The low-value edges of the bins
        hi_edges (np.array): The high-value edges of the bins
        scale (str, optional): The scale of the axis, either 'linear' or 'log'.
                               Default is 'linear'.
    """
    def __init__(self, lo_edges, hi_edges, scale='linear'):
        
        try:
            self._lo_edges = np.asarray(lo_edges).flatten()
        except:
            raise TypeError('lo_edges must be an iterable')

        try:
            self._hi_edges = np.asarray(hi_edges).flatten()
        except:
            raise TypeError('hi_edges must be an iterable')
        
        if self._lo_edges.size != self._hi_edges.size:
            raise ValueError('lo_edges and hi_edges must be the same size')
        
        if scale not in ['linear', 'log']:
            raise ValueError('scale must be either "linear" or "log"')
        self._scale = scale
    
    @property
    def centroids(self):
        """(np.array): The bin centroids"""
        if self.scale == 'linear':
            return (self.hi_edges + self.lo_edges) / 2.0
        else:
            return np.sqrt(self.hi_edges * self.lo_edges)
    
    @property
    def hi_edges(self):
        """(np.array): The high-value edges"""
        return self._hi_edges
    
    @property
    def lo_edges(self):
        """(np.array): The low-value edges"""
        return self._lo_edges
    
    @property
    def range(self):
        """(float, float): The (low, high) range of the axis"""
        if len(self) > 0:
            return (self.lo_edges[0], self.hi_edges[-1])
    
    @property
    def scale(self):
        """(str): The axis scale, either 'linear' or 'log'"""
        return self._scale
    
    @property
    def widths(self):
        """(np.array): The bin widths"""
        return self.hi_edges - self.lo_edges

    def closest_edge(self, val, which='either'):
        """Return the closest bin edge
        
        Args:
            val (float): Input value
            which (str, optional): Options are: 
                
                * 'either' - closest edge to val; 
                * 'low' - closest edge lower than val; or 
                * 'high' - closest edge higher than val. Default is 'either'
        
        Returns:        
            (float)
        """
        edges = np.concatenate((self.lo_edges, [self.hi_edges[-1]]))
        idx = np.abs(val - edges).argmin()
        if which == 'low' and (idx - 1) >= 0:
            if edges[idx] > val:
                idx -= 1
        elif (which == 'high') and (idx + 1) < edges.size:
            if edges[idx] < val:
                idx += 1
        else:
            pass
        
        return edges[idx]

    def contiguous_segments(self):
        """Determines where the binned axis is non-contiguous and splits the
        axis into contiguous segments. A list of contiguous BinAxes is returned.

        Returns:
            (list of :class:`BinAxis`)
        """               
        mask = (self.lo_edges[1:] != self.hi_edges[:-1])
        if mask.sum() == 0:
            return [self]
            
        edges = np.concatenate(([self.lo_edges[0]], self.hi_edges[:-1][mask],
                                 self.lo_edges[1:][mask], [self.hi_edges[-1]]))
        edges.sort()
        segments = edges.reshape(-1, 2).tolist()
        axes = [self.slice(*segment) for segment in segments]
        return axes
    
    @classmethod
    def from_intervals(cls, intervals, **kwargs):
        """Create a BinAxis object from an Intervals object.
        
        Args:
            intervals (:class:`Intervals`): The input Intervals object
            **kwargs: The scale of the BinAxis object
        
        Returns:
            (:class:`BinAxis`)
        """
        obj = cls(intervals.low_edges(), intervals.high_edges(), **kwargs)
        return obj        
    
    def index(self, value):
        """Return the index of the interval that contains the value.
        
        Note :
            If the value is precisely on the boundary of two intervals, the
            first interval index will be returned.
        
        Args:
            value (float): The input value
        
        Returns:
            (int)
        """
        return self.to_intervals().index(value)
    
    def is_identical(self, other, atol=1e-8):
        """Check if this axis is identical to another axis within a tolerance.
        
        Args:
            other (:class:`BinAxis``): The other axis to compare against
            atol (float): Absolute tolerance for floating-point comparison
            
        Returns:
           (bool): True if the bin edges match, False otherwise
        """
        if not isinstance(other, type(self)):
            return False
            
        if len(self) != len(other):
            return False
            
        # check that all lower bounds, upper bounds, and scaling match
        bounds_match = (
            np.all(np.isclose(self.lo_edges, other.lo_edges, atol=atol)) and
            np.all(np.isclose(self.hi_edges, other.hi_edges, atol=atol))
        )
        
        return bounds_match and self.scale == other.scale
    
    @classmethod
    def merge(cls, axes):
        """Merge multiple BinAxis objects together.
        
        Args:
            axes (list of :class:`BinAxis`): 
                A list containing the BinAxis objects to be merged
        
        Returns:        
            (:class:`BinAxis`)
        """
        merged = axes[0].to_intervals()
        for next_axis in axes[1:]:
            merged = Intervals.merge(merged, next_axis.to_intervals())
        
        return cls.from_intervals(merged)

    def slice(self, lo_edge, hi_edge):
        """Perform a slice over the range of the bins and return a new BinAxis
        object. Note that lo_edge and hi_edge values that fall inside a bin will
        result in that bin being included.
        
        Args:
            lo_edge (float): The start of the slice
            hi_edge (float): The end of the slice
        
        Returns:
            (:class:`BinAxis`)
        """
        mask = self.slice_mask(lo_edge, hi_edge)
        return self[mask]

    def slice_mask(self, lo_edge, hi_edge):
        """Perform a slice over the range of the bins and return a Boolean mask. 
        Note that lo_edge and hi_edge values that fall inside a bin will result 
        in that bin being included.
        
        Args:
            lo_edge (float): The start of the slice
            hi_edge (float): The end of the slice
        
        Returns:
            (np.array(dtype=bool))
        """                
        lo_snap = self.closest_edge(lo_edge, which='low')
        hi_snap = self.closest_edge(hi_edge, which='high')
        if lo_snap == hi_snap:
            mask = (self.lo_edges < hi_snap) & (self.hi_edges >= lo_snap)
        else:
            mask = (self.lo_edges < hi_snap) & (self.hi_edges > lo_snap)
        
        return mask

    def to_intervals(self):
        """Convert the BinAxis object to an Intervals object.
        
        Returns:
            (:class:`Intervals`)
        """
        return Intervals.from_bounds(self.lo_edges, self.hi_edges)
    
    def __getitem__(self, s):
        """Return a slice of the BinAxis
        
        Args:
            s (int, slice): The index or slice into the BinAxis array
        
        Returns:
            (:class:`BinAxis`)
        """
        obj = type(self)(np.asarray(self.lo_edges[s]).reshape(-1), 
                         np.asarray(self.hi_edges[s]).reshape(-1))
        obj._scale = self.scale
        return obj
        
    def __iter__(self):
        """Iterates through each bin"""
        for idx in range(len(self)):
            yield self[idx]
    
    def __len__(self):
        """The number of bins"""
        return self._lo_edges.size
    
    def __repr__(self):
        s = f'<{self.__class__.__name__}: {len(self)} bins;\n'
        s += f' range {self.range}>'
        return s


class BinAxis(BaseBinAxis):
    """A class for an arbitrary axis of binned data.
    
    A BinAxis object contains a sequence of bins, each of which can be accessed
    via indexing and iterating.
        
    Parameters:
        lo_edges (np.array): The low-value edges of the bins
        hi_edges (np.array): The high-value edges of the bins
        scale (str, optional): The scale of the axis, either 'linear' or 'log'.
                               Default is 'linear'.
    """
    pass


class ChannelBinAxis(BaseBinAxis):
    """A class for the energy channel axis of binned data.
    
    A ChannelBinAxis object contains a sequence of bins, each of which can be 
    accessed via indexing and iterating.
        
    Parameters:
        chan_lo (np.array): The low-value edges of the bins
        chan_hi (np.array): The high-value edges of the bins
    """
    def __init__(self, chan_lo, chan_hi):
        super().__init__(chan_lo, chan_hi, scale='linear')
        
    @property
    def chan_nums(self):
        """(np.array): The channel numbers"""
        return self.lo_edges

    def contiguous_segments(self):
        """Determines where the binned axis is non-contiguous and splits the
        axis into contiguous segments. A list of contiguous ChannelBinAxis is 
        returned.

        Returns:
            (list of :class:`ChannelBinAxis`)
        """               
        mask = (self.lo_edges[1:] != self.hi_edges[:-1] + 1)
        if mask.sum() == 0:
            return [self]
            
        edges = np.concatenate(([self.lo_edges[0]], self.hi_edges[:-1][mask],
                                 self.lo_edges[1:][mask], [self.hi_edges[-1]]))
        edges.sort()
        segments = edges.reshape(-1, 2).tolist()
        axes = [self.slice(*segment) for segment in segments]
        return axes
    
    def slice_mask(self, lo_edge, hi_edge):
        """Perform a slice over the range of the bins and return a Boolean mask. 
        Note that lo_edge and hi_edge values that fall inside a bin will result 
        in that bin being included.
        
        Args:
            lo_edge (float): The start of the slice
            hi_edge (float): The end of the slice
        
        Returns:
            (np.array(dtype=bool))
        """        
        lo_snap = self.closest_edge(lo_edge, which='low')
        hi_snap = self.closest_edge(hi_edge, which='high')
        mask = (self.lo_edges <= hi_snap) & (self.hi_edges >= lo_snap)
        return mask
    

class TimeBinAxis(BaseBinAxis):
    """A class for the time axis of binned data.
    
    A TimeBinAxis object contains a sequence of bins, each of which can be 
    accessed via indexing and iterating.
        
    Parameters:
        tstarts (np.array): The low-value edges of the bins
        tstops (np.array): The high-value edges of the bins
    """
    def __init__(self, tstarts, tstops):
        super().__init__(tstarts, tstops, scale='linear')
    
    @property
    def tstarts(self):
        """(np.array): The starting time of each bin"""
        return self.lo_edges
    
    @property
    def tstops(self):
        """(np.array): The stopping time of each bin"""
        return self.hi_edges


class EnergyBinAxis(BaseBinAxis):
    """A class for the energy axis of binned data.
    
    An EnergyBinAxis object contains a sequence of bins, each of which can be 
    accessed via indexing and iterating.
        
    Parameters:
        emin (np.array): The low-value edges of the bins
        emax (np.array): The high-value edges of the bins
    """
    def __init__(self, emin, emax):
        super().__init__(emin, emax, scale='log')

    @property
    def emin(self):
        """(np.array): The lower energy of each bin"""
        return self.lo_edges
    
    @property
    def emax(self):
        """(np.array): The upper energy of each bin"""
        return self.hi_edges

