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
from bisect import bisect_left, bisect_right
import numpy as np
from .ranges import Range, TimeRange, EnergyRange

__all__ = ['Intervals', 'Gti', 'Ebounds']


class Intervals():
    """A primitive class defining a set of intervals or ranges.
    
    An interval may be accessed by using indices.
    
    Parameters:
        interval (:class:`Range`, optional): An interval to initialize with
    """
    _range_class = Range
    def __init__(self, interval=None):
        self._intervals = [interval] if interval is not None else []

    @property
    def intervals(self):
        """(list): The list of intervals"""
        return self._intervals

    @property
    def num_intervals(self):
        """(int): The number of intervals"""
        return len(self._intervals)

    @property
    def range(self):
        """(float, float): The full range spanned by the intervals"""
        if self._intervals:
            return (self._intervals[0]._low, self._intervals[-1]._high)
 
    def as_list(self):
        """Return the intervals as a list of tuples.
        
        Returns:     
            [(float, float), ...]
        """
        return [interval.as_tuple() for interval in self._intervals]

    def contains(self, value, inclusive=True):
        """Determine if the intervals contains a value.
        
        Args:
            value (float): The input value to check
            inclusive (bool, optional): 
                If True, then includes the edges of the range for the check, 
                otherwise it is edge-exclusive. Default is True.
        
        Returns:           
            bool: True if the value is in the intervals, False otherwise
        """
        # empty set
        if not self._intervals:
            return False
        
        idx = bisect_right(self._intervals, value, key=lambda r: r._low) - 1
        if idx >= 0 and self._intervals[idx].contains(value, inclusive=inclusive):
            return True
        
        # if value is on boundary of non-continguous intervals
        if inclusive and idx + 1 < len(self._intervals):
            return self._intervals[idx + 1].contains(value, inclusive=True)
        
        return False
        
    def high_edges(self):
        """Return a list of the high edges.
        
        Returns:     
            (list)
        """
        return [interval._high for interval in self._intervals]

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
        # empty set
        if not self._intervals:
            return None
        
        idx = bisect_left(self._intervals, value, key=lambda r: r._high)
        if idx < len(self._intervals) and self._intervals[idx].contains(value,
                                                                inclusive=True):
            return idx
        
        return None

    def insert(self, interval):
        """Insert a new interval
        
        Args:
            interval (:class:`Range`): The interval to insert
        """
        
        # empty set
        if not self._intervals:
            self._intervals.append(interval)
            return
        
        low, high = interval._low, interval._high
        
        # find the first existing interval where _high > low
        start = bisect_right(self._intervals, low, key=lambda r: r._high)
        
        # find the first existing interval where _low >= high
        end = bisect_left(self._intervals, high, key=lambda r: r._low)
                
        if start < end:
            # do nothing on duplicate insertion
            if start + 1 == end and self._intervals[start] == interval:
                return 
            
            # overlaps multiple existing intervals or is contained inside 
            # existing interval; merge
            new_low = min(low, self._intervals[start]._low)
            new_high = max(high, self._intervals[end - 1]._high)
            merged = type(interval)._from_ordered(new_low, new_high)
            self._intervals[start:end] = [merged]
        else:
            # do nothing on duplicate insertion, zero-width interval
            if end < len(self._intervals) and self._intervals[end] == interval:
                return
            
            # new, non-overlapping interval
            self._intervals.insert(start, interval)
        
    def low_edges(self):
        """Return a list of the low edges.
        
        Returns:     
            (list)
        """
        return [interval._low for interval in self._intervals]

    @classmethod
    def from_bounds(cls, low_bounds, high_bounds):
        """Create a new Intervals object from a list of lower and upper bounds.
        
        Args:
            low_bounds (list): The lower bounds of the intervals
            high_bounds (list): The upper bounds of the intervals
        
        Returns:           
            :class:`Intervals`
        """
        low_arr = np.asarray(low_bounds).ravel()
        high_arr = np.asarray(high_bounds).ravel()
        if low_arr.size != high_arr.size:
            raise ValueError('low_bounds and high_bounds must be of same size')
        
        range_cls = cls._range_class
        obj = cls()
        obj._intervals = [range_cls(lo, hi) for lo, hi in zip(low_arr.tolist(),
                                                              high_arr.tolist())
                         ]
        return obj

    @classmethod
    def from_list(cls, interval_list):
        """Create a new Intervals object from a list of tuples.
        
        Args:
            interval_list ([(float, float), ...]):  A list of interval tuples
        
        Returns:           
            :class:`Intervals`
        """
        range_cls = cls._range_class
        obj = cls()
        obj._intervals = [range_cls(*interval) for interval in interval_list]
        return obj

    @classmethod
    def intersection(cls, intervals1, intervals2):
        """Return a new Intervals object that is the intersection of two 
        existing Intervals objects.
        
        Args:
            intervals1 (:class:`Intervals`): Intervals to be intersected
            intervals2 (:class:`Intervals`): Intervals to be intersected
           
        Returns:
            :class:`Intervals`
        """
        _intervals1 = intervals1._intervals
        _intervals2 = intervals2._intervals
        new_intervals = []
        range_cls = cls._range_class
        
        i = j = 0
        n1, n2 = len(_intervals1), len(_intervals2)
        while i < n1 and j < n2:
            iv1, iv2 = _intervals1[i], _intervals2[j]
            low = iv1._low if iv1._low > iv2._low else iv2._low
            high = iv1._high if iv1._high < iv2._high else iv2._high
            if low <= high:
                new_intervals.append(range_cls(low, high))
            
            if iv1._high < iv2._high:
                i += 1
            else:
                j += 1
        
        obj = cls()
        obj._intervals = new_intervals
        return obj
    
    @classmethod
    def merge(cls, intervals1, intervals2):
        """Return a new Intervals object that is a merge of two existing 
        Intervals objects.
        
        Args:
            intervals1 (:class:`Intervals`): Intervals to be merged
            intervals2 (:class:`Intervals`): Intervals to be merged
           
        Returns:
            (:class:`Intervals`)
        """
        combined = sorted(intervals1._intervals + intervals2._intervals, 
                          key=lambda r: (r._low, r._high))
        obj = cls()
        
        # intervals1 and intervals2 are both empty
        if not combined:
            return obj
        
        range_cls = cls._range_class
        merged = [combined[0]]
        for current in combined[1:]:
            prev = merged[-1]
            # skip duplicate intervals
            if current == prev:
                continue
           
            # merge overlapping intervals
            if current._low < prev._high:
                # extends previous interval, otherwise it is contained within
                # previous interval, in which case we ignore
                if current._high > prev._high:
                    merged[-1] = range_cls(prev._low, current._high)
            # new interval that does not overlap previous interval
            else:
                merged.append(current)
        
        obj._intervals = merged
        return obj

    def __len__(self):
        return len(self._intervals)
    
    def __iter__(self):
        return iter(self._intervals)

    def __getitem__(self, index):
        try:
            return self._intervals[index]
        except IndexError:
            raise IndexError(f'Requested {index}th interval and only '\
                             f'{self.num_intervals} intervals exist') from None

    def __repr__(self):
        return f'<{self.__class__.__name__}: {self.num_intervals} intervals; '\
               f'range {self.range}>'


class Gti(Intervals):
    """A primitive class defining a set of Good Time Intervals (GTIs).
    
    An interval may be accessed by using indices.
    
    Parameters:
        interval (:class:`TimeRange`, optional): An interval to initialize with
    """
    _range_class = TimeRange

    @classmethod
    def from_boolean_mask(cls, times, mask):
        """Create a new GTI object from a list of times and a Boolean mask
        Splits the boolean mask into segments of contiguous values and applies
        to array of times to create a GTI object.
        
        Args:
            times (np.array): An array of times
            mask (np.array(dtype=bool)): The boolean array. Must be the same 
                                         size as times.
        
        Returns:           
            :class:`Gti`: The new GTI object
        """
        times = np.asarray(times).ravel()
        mask = np.asarray(mask, dtype=bool).ravel()
        
        if mask.size == 0 or not np.any(mask):
            return Gti()
        
        # pad with False on both ends to detect True segment boundaries
        padded = np.empty(mask.size + 2, dtype=bool)
        padded[0] =  False
        padded[1:-1] = mask
        padded[-1] = False
        
        transitions = np.flatnonzero(padded[1:] != padded[:-1])
        starts = times[transitions[0::2]].tolist()
        stops = times[transitions[1::2] - 1].tolist()
        
        obj = cls()
        obj._intervals = [TimeRange(start, stop) for start, stop in \
                          zip(starts, stops)]
        return obj


class Ebounds(Intervals):
    """A primitive class defining a set of energy bounds.
    
    An interval may be accessed by using indices.
    
    Parameters:
        interval (:class:`EnergyRange`, optional): An interval to initialize with
    """
    _range_class = EnergyRange
