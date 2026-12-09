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
from gdt.core.data_primitives.ranges import Range, TimeRange, EnergyRange, ChannelRange


class TestRange(unittest.TestCase):
    
    def setUp(self):
        self.range = Range(0.0, 10.0)
    
    def test_init_swapped(self):
        range2 = Range(10.0, 0.0)
        assert range2.low == self.range.low
        assert range2.high == self.range.high
    
    def test_center(self):
        self.assertEqual(self.range.center, 5.0)
    
    def test_width(self):
        self.assertEqual(self.range.width, 10.0)
    
    def test_as_tuple(self):
        self.assertTupleEqual(self.range.as_tuple(), (0.0, 10.0))
    
    def test_contains(self):
        self.assertTrue(self.range.contains(1.0, inclusive=False))
        self.assertFalse(self.range.contains(10.0, inclusive=False))
        self.assertFalse(self.range.contains(0.0, inclusive=False))
        self.assertFalse(self.range.contains(20.0, inclusive=False))

        self.assertTrue(self.range.contains(1.0, inclusive=True))
        self.assertTrue(self.range.contains(10.0, inclusive=True))
        self.assertTrue(self.range.contains(0.0, inclusive=True))
        self.assertFalse(self.range.contains(20.0, inclusive=False))
    
    def test_intersection(self):
        # intersect on high end
        range2 = Range(5.0, 15.0)
        range_intersect = Range.intersection(self.range, range2)
        self.assertTupleEqual(range_intersect.as_tuple(), (5.0, 10.0))
        
        # flip order
        range_intersect = Range.intersection(range2, self.range)
        self.assertTupleEqual(range_intersect.as_tuple(), (5.0, 10.0))
        
        # intersect on low end
        range2 = Range(-5.0, 5.0)
        range_intersect = Range.intersection(self.range, range2)
        self.assertTupleEqual(range_intersect.as_tuple(), (0.0, 5.0))
        
        # one range contained inside other
        range2 = Range(5.0, 6.0)
        range_intersect = Range.intersection(self.range, range2)
        self.assertTupleEqual(range_intersect.as_tuple(), (5.0, 6.0))
        
        # no intersection
        range2 = Range(20.0, 30.0)
        range_intersect = Range.intersection(self.range, range2)
        self.assertIsNone(range_intersect)
        
    def test_union(self):
        # union on high end
        range2 = Range(5.0, 15.0)
        range_union = Range.union(self.range, range2)        
        self.assertTupleEqual(range_union.as_tuple(), (0.0, 15.0))
        
        # flip order
        range_union = Range.union(range2, self.range)
        self.assertTupleEqual(range_union.as_tuple(), (0.0, 15.0))

        # union on low end
        range2 = Range(-5.0, 5.0)
        range_union = Range.union(self.range, range2)
        self.assertTupleEqual(range_union.as_tuple(), (-5.0, 10.0))

        # one range contained inside other
        range2 = Range(5.0, 6.0)
        range_union = Range.union(self.range, range2)
        self.assertTupleEqual(range_union.as_tuple(), (0.0, 10.0))

    def test_equal(self):
        self.assertTrue(self.range == self.range)
        
        range2 = Range(1.0, 10.0)
        self.assertFalse(range2 == self.range)
        self.assertFalse(self.range == range2)
        
        # incorrect object type
        assert not self.range == 1.0

    def test_translate_negative(self):
        range2 = self.range.translate(-5.0)
        self.assertTupleEqual(range2.as_tuple(), (-5.0, 5.0))

    def test_translate_positive(self):
        range2 = self.range.translate(5.0)
        self.assertTupleEqual(range2.as_tuple(), (5.0, 15.0))

    def test__repr__(self):
        assert repr(self.range) == '<Range: (0.0, 10.0)>'        


class TestTimeRange(unittest.TestCase):
    
    def setUp(self):
        self.range = TimeRange(-5.0, 100.0)
    
    def test_duration(self):
        self.assertEqual(self.range.duration, 105.0)
    
    def test_tstart(self):
        self.assertEqual(self.range.tstart, -5.0)

    def test_tstop(self):
        self.assertEqual(self.range.tstop, 100.0)
    
    def test_errors(self):
        with self.assertRaises(TypeError):
            range = TimeRange('', 1.0)
        with self.assertRaises(TypeError):
            range = TimeRange(1.0, '')


class TestEnergyRange(unittest.TestCase):
    
    def setUp(self):
        self.range = EnergyRange(10.0, 1000.0)
    
    def test_emax(self):
        self.assertEqual(self.range.emax, 1000.0)

    def test_emin(self):
        self.assertEqual(self.range.emin, 10.0)
    
    def test_log_center(self):
        self.assertEqual(self.range.log_center, 100.0)
    
    def test_errors(self):
        with self.assertRaises(TypeError):
            range = EnergyRange('', 1.0)
        with self.assertRaises(TypeError):
            range = EnergyRange(1.0, '')
        

class TestChannelRange(unittest.TestCase):

    def setUp(self):
        self.range = ChannelRange(0, 128)
    
    def test_chan_hi(self):
        assert self.range.chan_hi == 128
    
    def test_chan_lo(self):
        assert self.range.chan_lo == 0
    
    def test_num_chans(self):
        assert self.range.num_chans == 129
    
    def test_init_errors(self):
        with self.assertRaises(ValueError):
            ChannelRange(-2, 128)

        with self.assertRaises(ValueError):
            ChannelRange(128, -2)