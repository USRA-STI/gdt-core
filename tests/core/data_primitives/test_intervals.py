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
from gdt.core.data_primitives.ranges import Range, TimeRange, EnergyRange
from gdt.core.data_primitives.intervals import Intervals, Gti, Ebounds


class TestIntervals(unittest.TestCase):
    
    def setUp(self):
        low = (0.0, 10.0, 20.0, 50.0)
        high = (10.0, 20.0, 30.0, 100.0)
        self.intervals = Intervals.from_bounds(low, high)
        
    def test_intervals(self):
        assert self.intervals.intervals[0].as_tuple() == (0.0, 10.0)
        assert self.intervals.intervals[1].as_tuple() == (10.0, 20.0)
        assert self.intervals.intervals[2].as_tuple() == (20.0, 30.0)
        assert self.intervals.intervals[3].as_tuple() == (50.0, 100.0)
    
    def test_access(self):
        assert self.intervals[0].as_tuple() == (0.0, 10.0)
        assert self.intervals[1].as_tuple() == (10.0, 20.0)
        assert self.intervals[2].as_tuple() == (20.0, 30.0)
        assert self.intervals[3].as_tuple() == (50.0, 100.0)
        
        # incorrect index
        with self.assertRaises(IndexError):
            self.intervals[5]
    
    def test_num_intervals(self):
        self.assertEqual(self.intervals.num_intervals, 4)
    
    def test_range(self):
        self.assertTupleEqual(self.intervals.range, (0.0, 100.0))
    
    def test_as_list(self):
        vals = [(0.0, 10.0), (10.0, 20.0), (20.0, 30.0), (50.0, 100.0)]
        lst = self.intervals.as_list()
        for i in range(4):
            self.assertTupleEqual(lst[i], vals[i])

    def test_contains(self):
        self.assertTrue(self.intervals.contains(1.0, inclusive=False))
        self.assertFalse(self.intervals.contains(10.0, inclusive=False))
        self.assertFalse(self.intervals.contains(35.0, inclusive=False))

        self.assertTrue(self.intervals.contains(1.0, inclusive=True))
        self.assertTrue(self.intervals.contains(10.0, inclusive=True))
        self.assertFalse(self.intervals.contains(35.0, inclusive=True))
        
        # empty interval
        assert not Intervals().contains(10)

    def test_high_edges(self):
        self.assertListEqual(self.intervals.high_edges(), [10.0, 20.0, 30.0, 100.0])

    def test_index(self):
        assert self.intervals.index(5.0) == 0
        assert self.intervals.index(20.0) == 1
        assert self.intervals.index(-5.0) is None
        assert self.intervals.index(150.0) is None
        
        # empty interval
        assert Intervals().index(10.0) is None

    def test_insert(self):
    
        # insert a duplicate
        self.intervals.insert(Range(0.0, 10.0))
        vals = [(0.0, 10.0), (10.0, 20.0), (20.0, 30.0), (50.0, 100.0)]
        lst = self.intervals.as_list()
        for i in range(4):
            self.assertTupleEqual(lst[i], vals[i])

        # insert at end
        self.intervals.insert(Range(130.0, 140.0))
        vals = [(0.0, 10.0), (10.0, 20.0), (20.0, 30.0), (50.0, 100.0),
                (130.0, 140.0)]
        lst = self.intervals.as_list()
        for i in range(5):
            self.assertTupleEqual(lst[i], vals[i])
        
        # insert at beginning
        self.intervals.insert(Range(-10.0, -1.0))
        vals = [(-10.0, -1.0), (0.0, 10.0), (10.0, 20.0), (20.0, 30.0), 
                (50.0, 100.0), (130.0, 140.0)]
        lst = self.intervals.as_list()
        for i in range(6):
            self.assertTupleEqual(lst[i], vals[i])
        
        # insert in middle and overlapping
        self.intervals.insert(Range(15.0, 25.0))
        vals = [(-10.0, -1.0), (0.0, 10.0), (10.0, 30.0), (50.0, 100.0), 
                (130.0, 140.0)]
        lst = self.intervals.as_list()
        for i in range(5):
            self.assertTupleEqual(lst[i], vals[i])

        # insert zero-width
        self.intervals.insert(Range(200.0, 200.0))
        vals = [(-10.0, -1.0), (0.0, 10.0), (10.0, 30.0), (50.0, 100.0), 
                (130.0, 140.0), (200.0, 200.0)]
        lst = self.intervals.as_list()
        for i in range(6):
            self.assertTupleEqual(lst[i], vals[i])        

        # insert zero-width again
        self.intervals.insert(Range(200.0, 200.0))
        vals = [(-10.0, -1.0), (0.0, 10.0), (10.0, 30.0), (50.0, 100.0), 
                (130.0, 140.0), (200.0, 200.0)]
        lst = self.intervals.as_list()
        for i in range(6):
            self.assertTupleEqual(lst[i], vals[i])        

                
        # insert in empty intervals
        empty = Intervals()
        empty.insert(Range(0.0, 10.0))
        lst = empty.as_list()
        assert lst[0] == (0.0, 10.0)
        
    def test_low_edges(self):
        self.assertListEqual(self.intervals.low_edges(), [0.0, 10.0, 20.0, 50.0])
    
    def test_from_bounds(self):
        # incorrect len(low) != len(high)
        with self.assertRaises(ValueError):
            Intervals.from_bounds((0.0, 10.0, 20.0), (10.0, 20.0, 30.0, 100.0))
    
    def test_from_list(self):
        lst = [(0.0, 10.0), (10.0, 20.0), (20.0, 30.0), (50.0, 100.0)]
        intervals = Intervals.from_list(lst)
        self.assertListEqual(intervals.low_edges(), [0.0, 10.0, 20.0, 50.0])
        self.assertListEqual(intervals.high_edges(), [10.0, 20.0, 30.0, 100.0])
    
    def test_intersection(self):
        # overlapping
        intervals2 = Intervals.from_list([(-5.0, 5.0), (25.0, 35.0)])
        intervals_intersect = Intervals.intersection(self.intervals, intervals2)
        self.assertListEqual(intervals_intersect.high_edges(), [5.0, 30.0])
        self.assertListEqual(intervals_intersect.low_edges(), [0.0, 25.0])

        # flip order
        intervals_intersect = Intervals.intersection(intervals2, self.intervals)
        self.assertListEqual(intervals_intersect.high_edges(), [5.0, 30.0])
        self.assertListEqual(intervals_intersect.low_edges(), [0.0, 25.0])

        # one encompasses the other
        intervals2 = Intervals(Range(-10.0, 50.0))
        intervals_intersect = Intervals.intersection(self.intervals, intervals2)
        self.assertListEqual(intervals_intersect.high_edges(), [10.0, 20.0, 30.0, 50.0])
        self.assertListEqual(intervals_intersect.low_edges(), [0.0, 10.0, 20.0, 50.0])
        
        # no overlap
        intervals2 = Intervals(Range(150.0, 200.0))
        intervals_intersect = Intervals.intersection(self.intervals, intervals2)
        self.assertListEqual(intervals_intersect.high_edges(), [])
        self.assertListEqual(intervals_intersect.low_edges(), [])

    def test_merge(self):
        # overlapping
        intervals2 = Intervals.from_list([(-5.0, 5.0), (25.0, 35.0)])
        intervals_merged = Intervals.merge(self.intervals, intervals2)
        self.assertListEqual(intervals_merged.high_edges(), [10.0, 20.0, 35.0, 100.0])
        self.assertListEqual(intervals_merged.low_edges(), [-5.0, 10.0, 20.0, 50.0])

        # flip order
        intervals_merged = Intervals.merge(intervals2, self.intervals)
        self.assertListEqual(intervals_merged.high_edges(), [10.0, 20.0, 35.0, 100.0])
        self.assertListEqual(intervals_merged.low_edges(), [-5.0, 10.0, 20.0, 50.0])

        # one encompasses the other
        intervals2 = Intervals(Range(-10.0, 50.0))
        intervals_merged = Intervals.merge(self.intervals, intervals2)
        self.assertListEqual(intervals_merged.high_edges(), [50.0, 100.0])
        self.assertListEqual(intervals_merged.low_edges(), [-10.0, 50.0])

        # no overlap
        intervals2 = Intervals(Range(150.0, 200.0))
        intervals_merged = Intervals.merge(self.intervals, intervals2)
        self.assertListEqual(intervals_merged.high_edges(), [10.0, 20.0, 30.0, 100.0, 200.0])
        self.assertListEqual(intervals_merged.low_edges(), [0.0, 10.0, 20.0, 50.0, 150.0])

        # merging two empty intervals
        intervals_merged = Intervals.merge(Intervals(), Intervals())
        assert len(intervals_merged) == 0
        
        # duplicate intervals
        intervals_merged = Intervals.merge(self.intervals, self.intervals)
        for i, interval in enumerate(intervals_merged):
            assert interval == self.intervals[i]

    def test__repr__(self):
        assert repr(self.intervals) == '<Intervals: 4 intervals; range (0.0, 100.0)>'
        

class TestGti(unittest.TestCase):
    
    def setUp(self):
        self.times = [0.0, 10.0, 20.0, 30.0, 40.0, 50.0]
    
    def test_all_true(self):
        mask = np.ones(6, dtype=bool)
        gti = Gti.from_boolean_mask(self.times, mask)        
        assert gti.range == (0.0, 50.0)
        assert len(gti) == 1
    
    def test_all_false(self):
        mask = np.zeros(6, dtype=bool)
        gti = Gti.from_boolean_mask(self.times, mask)
        assert gti.range is None
        assert len(gti) == 0     

    def test_false_ends(self):
        mask = np.array([False, True, True, True, True, False])
        gti = Gti.from_boolean_mask(self.times, mask)
        assert gti.range == (10.0, 40.0)
        assert len(gti) == 1
    
    def test_false_interior(self):
        mask = np.array([True, False, False, False, False, True])
        gti = Gti.from_boolean_mask(self.times, mask)
        assert gti.range == (0.0, 50.0)
        assert len(gti) == 2
    
    def test_two_intervals(self):
        mask = np.array([True, True, False, True, True, False])
        gti = Gti.from_boolean_mask(self.times, mask)
        assert gti.range == (0.0, 40.0)
        assert len(gti) == 2
        
