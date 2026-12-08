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
import unittest
import numpy as np
from gdt.core.data_primitives.axes import BinAxis, ChannelBinAxis, TimeBinAxis,\
                                          EnergyBinAxis


class TestBinAxis(unittest.TestCase):
    
    def setUp(self):
        self.lo = np.array([0.0, 10.0, 20.0, 40.0, 50.0, 100.0])
        self.hi = np.array([10.0, 20.0, 30.0, 50.0, 100.0, 110.0])
        self.axis = BinAxis(self.lo, self.hi, scale='linear')
        
    def test_centroids(self):
        assert np.isclose(self.axis.centroids, 
                          np.array([5.0, 15.0, 25.0, 45.0, 75.0, 105.0])).all()

    def test_hi_edges(self):
        assert (self.axis.hi_edges == self.hi).all()

    def test_lo_edges(self):
        assert (self.axis.lo_edges == self.lo).all()
    
    def test_range(self):
        assert self.axis.range == (0.0, 110.0)
    
    def test_scale(self):
        assert self.axis.scale == 'linear'
    
    def test_widths(self):
        assert np.isclose(self.axis.widths, 
                          np.array([10.0, 10.0, 10.0, 10.0, 50.0, 10.0])).all()

    def test_closest_edge(self):
        
        assert self.axis.closest_edge(12.0) == 10.0
        assert self.axis.closest_edge(15.0, which='low') == 10.0  
        assert self.axis.closest_edge(17.0, which='low') == 10.0
        assert self.axis.closest_edge(20.0, which='high') == 20.0  

        assert self.axis.closest_edge(-5.0) == 0.0
        assert self.axis.closest_edge(1000.0) == 110.0
    
    def test_contiguous_segments(self):
        
        axes = self.axis.contiguous_segments()
        assert len(axes) == 2
        assert axes[0].range == (0.0, 30.0)
        assert axes[1].range == (40.0, 110.0)
    
    def test_from_intervals(self):
        intervals = self.axis.to_intervals()
        axis = BinAxis.from_intervals(intervals, scale='linear')
        assert np.isclose(axis.lo_edges, self.axis.lo_edges).all()
        assert np.isclose(axis.hi_edges, self.axis.hi_edges).all()
        assert axis.scale == 'linear'
    
    def test_index(self):
        assert self.axis.index(5.0) == 0
        assert self.axis.index(20.0) == 1
        assert self.axis.index(-5.0) is None
        assert self.axis.index(35.0) is None
        assert self.axis.index(200.0) is None
    
        zero_axis = BinAxis(np.array([]), np.array([]))
        assert zero_axis.index(0.0) is None
    
    def test_is_identical(self):
        intervals = self.axis.to_intervals()
        axis = BinAxis.from_intervals(intervals, scale='linear')
        assert axis.is_identical(self.axis)
        assert self.axis.is_identical(axis)
        
        axis = BinAxis.from_intervals(intervals, scale='log')
        assert not axis.is_identical(self.axis)
        assert not self.axis.is_identical(axis)
        
        assert not self.axis.is_identical(self.axis[0:2])
        
        assert not self.axis.is_identical(self.axis.lo_edges)
        
        assert self.axis.is_identical(self.axis)
    
    def test_merge(self):
        axis1 = self.axis[0:2]
        axis2 = self.axis[-2:]
        
        axis_merged = BinAxis.merge([axis1, axis2])
        assert len(axis_merged) == 4
        assert axis_merged.range == (0.0, 110.0)

    def test_slice(self):
        axis = self.axis.slice(5.0, 15.0)
        assert len(axis) == 2
        assert axis.range == (0.0, 20.0)
            
    def test_slice_mask(self):
        # middle slice
        assert ( self.axis.slice_mask(5.0, 15.0) \
                 == np.array([True, True, False, False, False, False])).all()
        
        # slice below lower boundary
        assert ( self.axis.slice_mask(-10., 2.0) \
                 == np.array([True, False, False, False, False, False])).all()

        # slice above upper boundary
        assert ( self.axis.slice_mask(102.0, 250.0) \
                 == np.array([False, False, False, False, False, True])).all()

        # slice covering full range
        assert ( self.axis.slice_mask(-10.0, 250.0) \
                 == np.array([True, True, True, True, True, True])).all()

        # slice one bin
        assert ( self.axis.slice_mask(10.0, 11.0) \
                 == np.array([False, True, False, False, False, False])).all()

        # slice fully outside range
        assert ( self.axis.slice_mask(-10.0, -4.0) \
                 == np.array([False, False, False, False, False, False])).all()

        # slice on bin boundaries
        assert ( self.axis.slice_mask(10.0, 20.0) \
                 == np.array([False, True, False, False, False, False])).all()

        # zero-width slice at bin boundary
        assert ( self.axis.slice_mask(10.0, 10.0) \
                 == np.array([False, False, False, False, False, False])).all()
 
    def test_to_intervals(self):
        intervals = self.axis.to_intervals()
        assert intervals.num_intervals == 6

    def test__get_item__(self):
        axis = self.axis[0]
        assert len(axis) == 1
        assert axis.lo_edges == np.array([0.0])
        assert axis.hi_edges == np.array([10.0])
        assert axis.scale == 'linear'
        
        axis = self.axis[-1]
        assert len(axis) == 1
        assert axis.lo_edges == np.array([100.0])
        assert axis.hi_edges == np.array([110.0])

        axis = self.axis[0:3]
        assert len(axis) == 3
        assert (axis.lo_edges == np.array([0.0, 10.0, 20.0])).all()
        assert (axis.hi_edges == np.array([10.0, 20.0, 30.0])).all()

    def test__iter__(self):
        for i, ax in enumerate(self.axis):
            assert ax.lo_edges == self.lo[i]
            assert ax.hi_edges == self.hi[i]

    def test__len__(self):
        assert len(self.axis) == 6
    
    def test_errors(self):
        
        with self.assertRaises(ValueError):
            BinAxis(0.0, self.hi)
        
        with self.assertRaises(ValueError):
            BinAxis(self.lo, self.hi, scale='semilog')

    def test_repr(self):
        repr = '<BinAxis: 6 bins;\n range (np.float64(0.0), np.float64(110.0))>'
        assert self.axis.__repr__() == repr


class TestChannelBinAxis(unittest.TestCase):
    
    def setUp(self):
        self.lo = np.array([0, 1, 3, 4, 5, 6])
        self.hi = np.array([0, 1, 3, 4, 5, 6])
        self.axis = ChannelBinAxis(self.lo, self.hi)
    
    def test_chan_nums(self):
        assert (self.axis.chan_nums == self.lo).all()
    
    def test_contiguous_segments(self):
        axes = self.axis.contiguous_segments()
        assert len(axes) == 2
        assert axes[0].range == (0, 1)
        assert axes[1].range == (3, 6)
    
    def test_range(self):
        assert self.axis.range == (0, 6)
    
    def test_slice_mask(self):
        # middle slice
        assert ( self.axis.slice_mask(1, 3) \
                 == np.array([False, True, True, False, False, False])).all()
        
        # slice below lower boundary
        assert ( self.axis.slice_mask(-1, 0) \
                 == np.array([True, False, False, False, False, False])).all()

        # slice above upper boundary
        assert ( self.axis.slice_mask(6, 7) \
                 == np.array([False, False, False, False, False, True])).all()

        # slice covering full range
        assert ( self.axis.slice_mask(-1, 7) \
                 == np.array([True, True, True, True, True, True])).all()

        # slice one bin
        assert ( self.axis.slice_mask(1, 1) \
                 == np.array([False, True, False, False, False, False])).all()
        
        # slice completely outside of range
        assert ( self.axis.slice_mask(10, 20) \
                 == np.array([False, False, False, False, False, False])).all()

    def test_repr(self):
        repr = '<ChannelBinAxis: 6 bins;\n range (np.int64(0), np.int64(6))>'
        assert self.axis.__repr__() == repr


class TestChannelBinAxisMultichannelBin(unittest.TestCase):

    def setUp(self):
        # note that the second bin spans channel 1 to 2.
        self.lo = np.array([0, 1, 3, 4, 5, 6])
        self.hi = np.array([0, 2, 3, 4, 5, 6])
        self.axis = ChannelBinAxis(self.lo, self.hi)
    
    def assert_chan_nums(self):
        assert self.axis.chan_nums == self.lo
    
    def test_contiguous_segments(self):
        axes = self.axis.contiguous_segments()
        assert len(axes) == 1
        assert axes[0].range == (0, 6)

    def test__get_item__(self):
        assert self.axis[0].range == (0, 0)
        assert self.axis[1].range == (1, 2)
        assert self.axis[2].range == (3, 3)

    def test_repr(self):
        repr = '<ChannelBinAxis: 6 bins;\n range (np.int64(0), np.int64(6))>'
        assert self.axis.__repr__() == repr


class TestTimeBinAxis(unittest.TestCase):
    
    def setUp(self):
        self.lo = np.array([0.0, 1.0, 2.5, 3.5])
        self.hi = np.array([1.0, 2.0, 3.5, 4.5])
        self.axis = TimeBinAxis(self.lo, self.hi)
    
    def test_scale(self):
        assert self.axis.scale == 'linear'
    
    def test_tstarts(self):
        assert (self.axis.tstarts == self.lo).all()

    def test_tstops(self):
        assert (self.axis.tstops == self.hi).all()

    def test_repr(self):
        repr = '<TimeBinAxis: 4 bins;\n range (np.float64(0.0), np.float64(4.5))>'
        assert self.axis.__repr__() == repr
    

class TestEnergyBinAxis(unittest.TestCase):
    
    def setUp(self):
        self.lo = np.array([10., 50., 180., 320., 500.])
        self.hi = np.array([50., 180., 320., 500., 1000.])
        self.axis = EnergyBinAxis(self.lo, self.hi)
    
    def test_centroids(self):
        centroids = [22.360680, 94.868330, 240.0, 400.0, 707.106781]
        for i, c in enumerate(self.axis.centroids):
            assert round(c, 6) == centroids[i]
    
    def test_scale(self):
        assert self.axis.scale == 'log'
    
    def test_emin(self):
        assert (self.axis.emin == self.lo).all()

    def test_emax(self):
        assert (self.axis.emax == self.hi).all()
    
    def test_repr(self):
        repr = '<EnergyBinAxis: 5 bins;\n range (np.float64(10.0), np.float64(1000.0))>'
        assert self.axis.__repr__() == repr
