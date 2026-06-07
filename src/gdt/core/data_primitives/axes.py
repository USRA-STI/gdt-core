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
from .ranges import Range
from .intervals import Intervals, Ebounds

__all__ = ['EnergyBinAxis', 'TimeBinAxis']


class BaseBinAxis:
    def __init__(self, lo_edges, hi_edges, scale='linear'):
        
        try:
            iter(lo_edges)
            self._lo_edges = np.asarray(lo_edges).flatten()
        except:
            raise TypeError('lo_edges must be an iterable')

        try:
            iter(hi_edges)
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
        if self.scale == 'linear':
            return (self.hi_edges + self.lo_edges) / 2.0
        else:
            return np.sqrt(self.hi_edges * self.lo_edges)
    
    @property
    def hi_edges(self):
        return self._hi_edges
    
    @property
    def lo_edges(self):
        return self._lo_edges
    
    @property
    def range(self):
        if len(self) > 0:
            return (self.lo_edges[0], self.hi_edges[-1])
    
    @property
    def scale(self):
        return self._scale
    
    @property
    def widths(self):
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
        """Calculates the ranges of the axis that are contiguous segments.

        Returns:
            ([(float, float), ...])
        """               
        mask = (self.lo_edges[1:] != self.hi_edges[:-1])
        if mask.sum() == 0:
            return self
            
        edges = np.concatenate(([self.lo_edges[0]], self.hi_edges[:-1][mask],
                                 self.lo_edges[1:][mask], [self.hi_edges[-1]]))
        edges.sort()
        segments = edges.reshape(-1, 2).tolist()
        axes = [self.slice(*segment) for segment in segments]
        return axes
    
    @classmethod
    def from_intervals(cls, intervals, **kwargs):
        obj = cls(intervals.low_edges(), intervals.high_edges(), **kwargs)
        return obj

    @classmethod
    def merge(cls, axes, **kwargs):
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
        lo_snap = self.closest_edge(lo_edge, which='low')
        hi_snap = self.closest_edge(hi_edge, which='high')
        if lo_snap == hi_snap:
            mask = (self.lo_edges < hi_snap) & (self.hi_edges >= lo_snap)
        else:
            mask = (self.lo_edges < hi_snap) & (self.hi_edges > lo_snap)
        
        obj = type(self)(self.lo_edges[mask], self.hi_edges[mask])
        obj._scale = self.scale
        return obj
    
    def to_intervals(self):
        return Intervals.from_bounds(self.lo_edges, self.hi_edges)
    
    def __getitem__(self, idx):
        return Range(self.lo_edges[idx], self.hi_edges[idx])
    
    def __iter__(self):
        for idx in range(len(self)):
            yield self[idx]
    
    def __len__(self):
        return self._lo_edges.size
    
    def __repr__(self):
        s = f'<{self.__class__.__name__}: {len(self)} bins;\n'
        s += f' range {self.range}>'
        return s


class TimeBinAxis(BaseBinAxis):
    def __init__(self, tstarts, tstops):
        super().__init__(tstarts, tstops, scale='linear')
    
    @property
    def tstarts(self):
        return self.lo_edges
    
    @property
    def tstops(self):
        return self.hi_edges


class EnergyBinAxis(BaseBinAxis):
    def __init__(self, emin, emax):
        super().__init__(emin, emax, scale='log')

    @property
    def emin(self):
        return self.lo_edges
    
    @property
    def emax(self):
        return self.hi_edges

