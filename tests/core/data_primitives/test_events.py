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
from gdt.core.binning.binned import combine_by_factor
from gdt.core.binning.unbinned import bin_by_time

from gdt.core.data_primitives.axes import ChannelBinAxis, EnergyBinAxis
from gdt.core.data_primitives.bins import TimeChannelBins, TimeEnergyBins, \
                                          ChannelBins, EnergyBins
from gdt.core.data_primitives.events import ChannelEventList, EnergyEventList, \
                                            EventList, PixelChannelEventList, \
                                            PixelEnergyEventList, \
                                            SkyChannelEventList, \
                                            SkyEnergyEventList                                    
from gdt.core.data_primitives.intervals import Ebounds, Gti
from gdt.core.data_primitives.ranges import TimeRange


class TestChannelEventList(unittest.TestCase):
    
    def setUp(self):
        self.times = [0.706, 1.640, 3.185, 3.512, 5.540, 
                      7.790, 9.602, 9.726, 10.45, 10.61]
        self.chans = [0, 3, 2, 3, 2, 2, 3, 2, 2, 2]
        ebounds = Ebounds.from_bounds([10.0, 20.0, 40.0, 80.0], 
                                      [20.0, 40.0, 80.0, 160.0])
        self.ev = ChannelEventList(times=self.times, channels=self.chans, 
                                   ebounds=ebounds)
    
    def test_channel_axis(self):
        assert isinstance(self.ev.channel_axis, ChannelBinAxis)
        assert (self.ev.channel_axis.lo_edges == [0, 1, 2, 3]).all()
        
        # initialize with ChannelBinAxis
        chan_axis = ChannelBinAxis([0, 1, 2, 3], [0, 1, 2, 3])
        ev = ChannelEventList(times=self.times, channels=self.chans, 
                              channel_axis=chan_axis)
        assert (ev.channel_axis.lo_edges == [0, 1, 2, 3]).all()
        
        # invalid object for channel_axis
        with self.assertRaises(TypeError):
            ev = ChannelEventList(times=self.times, channels=self.chans, 
                                  channel_axis=[0,1,2,3])
         
    def test_channel_range(self):
        self.assertTupleEqual(self.ev.channel_range, (0, 3))
    
    def test_channels(self):
        self.assertListEqual(self.ev.channels.tolist(), 
                             [0, 3, 2, 3, 2, 2, 3, 2, 2, 2])

    def test_ebounds(self):
        self.assertIsInstance(self.ev.ebounds, Ebounds)
        
        ev = ChannelEventList(times=self.ev.times, channels=self.ev.channels)
        assert ev.ebounds is None
        
        with self.assertRaises(TypeError):
            ev.ebounds = [10.0, 20.0, 40.0, 80.0]
        
        ev.ebounds = self.ev.ebounds
        for i, _ in enumerate(self.ev.ebounds):
            assert ev.ebounds[i] == self.ev.ebounds[i]
        
        # ebounds doesn't match length channel_axis
        with self.assertRaises(ValueError):
            ebounds = Ebounds.from_bounds([20.0, 40.0, 80.0], [40.0, 80.0, 160.])
            self.ev.ebounds = ebounds
        
        # set ebounds on zero-size channel axis
        chan_axis = ChannelBinAxis([], [])
        ev = ChannelEventList(channel_axis=chan_axis)
        ev.ebounds = self.ev.ebounds
        for i, _ in enumerate(self.ev.ebounds):
            assert ev.ebounds[i] == self.ev.ebounds[i]
                
        # set ebounds to None
        self.ev.ebounds = None
        assert self.ev.ebounds is None
        assert self.ev.energy_axis is None
        
    def test_emax(self):
        self.assertEqual(self.ev.emax, 160.0)
        
        # zero size
        assert ChannelEventList().emax is None

    def test_emin(self):
        self.assertEqual(self.ev.emin, 10.0)

        # zero size
        assert ChannelEventList().emin is None

    def test_energy_range(self):
        self.assertTupleEqual(self.ev.energy_range, (10.0, 160.0))
        
        # remove ebounds, which sets energy axis to None
        self.ev.ebounds = None
        assert self.ev.energy_range is None
    
    def test_fields(self):
        assert self.ev.fields == ('TIME', 'PHA')
    
    def test_is_time_sorted(self):
        assert self.ev.is_time_sorted
        
        assert ChannelEventList().is_time_sorted
    
    def test_num_chans(self):
        self.assertEqual(self.ev.num_chans, 4)
        
        # no ebounds
        ev = ChannelEventList(events=self.ev.events)
        assert ev.num_chans == 4
    
    def test_size(self):
        self.assertEqual(self.ev.size, 10)
        assert len(self.ev) == 10
    
    def test_time_range(self):
        self.assertTupleEqual(self.ev.time_range, (0.706, 10.61))

    def test_times(self):
        self.assertListEqual(self.ev.times.tolist(), 
                             [0.706, 1.640, 3.185, 3.512, 5.540, 
                              7.790, 9.602, 9.726, 10.45, 10.61])

    def test_bin(self):
        
        # full range, no deadtime, bin into 1 s starting at 0
        bins = self.ev.bin(bin_by_time, 1.0, time_ref=0.0, event_deadtime=0.0, 
                           overflow_deadtime=0.0)
        self.assertEqual(bins.num_chans, 4)
        self.assertEqual(bins.num_times, 11)
        counts = [[1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 0, 0], [0, 0, 1, 1],
                  [0, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 0], [0, 0, 1, 0],
                  [0, 0, 0, 0], [0, 0, 1, 1], [0, 0, 2, 0]]
        for i in range(11):
             self.assertListEqual(bins.counts[i].tolist(), counts[i])
        self.assertListEqual(bins.exposure.tolist(), [1.0]*11)

        # full range, event deadtime, no overflow deadtime
        bins = self.ev.bin(bin_by_time, 1.0, time_ref=0.0, event_deadtime=0.1, 
                           overflow_deadtime=0.0)
        self.assertEqual(bins.num_chans, 4)
        self.assertEqual(bins.num_times, 11)
        self.assertListEqual(bins.exposure.tolist(), [0.9, 1.0, 1.0, 0.9, 1.0, 
                                                      0.9, 1.0, 0.9, 1.0, 0.9, 
                                                      0.8])        

        # full range, event deadtime, and overflow deadtime
        bins = self.ev.bin(bin_by_time, 1.0, time_ref=0.0, event_deadtime=0.1, 
                           overflow_deadtime=0.2)
        self.assertEqual(bins.num_chans, 4)
        self.assertEqual(bins.num_times, 11)
        self.assertListEqual(bins.exposure.tolist(), [0.9, 0.8, 1.0, 0.7, 1.0, 
                                                      0.9, 1.0, 0.9, 1.0, 0.7, 
                                                      0.8])

        # bin starting at tstart
        bins = self.ev.bin(bin_by_time, 1.0, time_ref=2.0, event_deadtime=0.0, 
                           overflow_deadtime=0.0, tstart=2.0)
        self.assertEqual(bins.num_chans, 4)
        self.assertEqual(bins.num_times, 9)
        counts = [[0, 0, 0, 0], [0, 0, 1, 1], [0, 0, 0, 0], [0, 0, 1, 0], 
                  [0, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 0], [0, 0, 1, 1], 
                  [0, 0, 2, 0]]
        for i in range(9):
             self.assertListEqual(bins.counts[i].tolist(), counts[i])
    
        # bin ending at tstop
        bins = self.ev.bin(bin_by_time, 1.0, time_ref=0.0, event_deadtime=0.0, 
                           overflow_deadtime=0.0, tstop=9.0)
        self.assertEqual(bins.num_chans, 4)
        self.assertEqual(bins.num_times, 9)
        counts = [[1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 0, 0], [0, 0, 1, 1],
                  [0, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 0], [0, 0, 1, 0],
                  [0, 0, 0, 0]]
        for i in range(9):
             self.assertListEqual(bins.counts[i].tolist(), counts[i])


        # bin starting at tstart and ending at tstop
        bins = self.ev.bin(bin_by_time, 1.0, time_ref=2.0, event_deadtime=0.0, 
                           overflow_deadtime=0.0, tstart=2.0, tstop=9.0)
        self.assertEqual(bins.num_chans, 4)
        self.assertEqual(bins.num_times, 7)
        counts = [[0, 0, 0, 0], [0, 0, 1, 1], [0, 0, 0, 0], [0, 0, 1, 0], 
                  [0, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 0]]
        for i in range(7):
             self.assertListEqual(bins.counts[i].tolist(), counts[i])

        # bin outside of range
        bins = self.ev.bin(bin_by_time, 1.0, time_ref=20.0, event_deadtime=0.0, 
                           overflow_deadtime=0.0, tstart=20.0, tstop=22.0)
        self.assertEqual(bins.num_chans, 4)
        self.assertEqual(bins.num_times, 2)
        counts = [[0, 0, 0, 0], [0, 0, 0, 0]]
        for i in range(2):
             self.assertListEqual(bins.counts[i].tolist(), counts[i])
    
        # no ebounds
        ev = EventList(times=self.ev.times, channels=self.ev.channels)
        bins = ev.bin(bin_by_time, 1.0, time_ref=0.0, event_deadtime=0.0, 
                      overflow_deadtime=0.0)
        assert isinstance(bins, TimeChannelBins)
        self.assertEqual(bins.num_chans, 4)
        self.assertEqual(bins.num_times, 11)
        counts = [[1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 0, 0], [0, 0, 1, 1],
                  [0, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 0], [0, 0, 1, 0],
                  [0, 0, 0, 0], [0, 0, 1, 1], [0, 0, 2, 0]]
        for i in range(11):
            self.assertListEqual(bins.counts[i].tolist(), counts[i])
        self.assertListEqual(bins.exposure.tolist(), [1.0]*11)
    
    def test_channel_slice(self):
        
        # slice at end of range
        ev2 = self.ev.channel_slice(2, 5)
        self.assertEqual(ev2.size, 9)        
        self.assertTupleEqual(ev2.channel_range, (2,3))        
        
        # slice at beginning of range
        ev2 = self.ev.channel_slice(0, 1)
        self.assertEqual(ev2.size, 1)        
        self.assertTupleEqual(ev2.channel_range, (0,1))        

        # slice single channel
        ev2 = self.ev.channel_slice(2, 2)
        self.assertEqual(ev2.size, 6)        
        self.assertTupleEqual(ev2.channel_range, (2,2))        

        # slice outside range
        ev2 = self.ev.channel_slice(5, 10)
        self.assertEqual(ev2.size, 0)        
        self.assertIsNone(ev2.channel_range) 
        
    def test_count_spectrum(self):
        # no deadtime
        bins = self.ev.count_spectrum()
        self.assertEqual(bins.size, 4)  
        self.assertListEqual(bins.counts.tolist(), [1, 0, 6, 3])    
        self.assertListEqual(bins.lo_edges.tolist(), [10.0, 20.0, 40.0, 80.0])
        self.assertListEqual(bins.hi_edges.tolist(), [20.0, 40.0, 80.0, 160.0])
        assert bins.exposure == 9.904
        
        # deadtime
        bins = self.ev.count_spectrum(event_deadtime=0.1, overflow_deadtime=0.2)
        self.assertEqual(bins.size, 4)  
        self.assertListEqual(bins.counts.tolist(), [1, 0, 6, 3])    
        assert bins.exposure == 8.604
        
        # no ebounds
        ev = EventList(times=self.ev.times, channels=self.ev.channels)
        bins = ev.count_spectrum()
        assert isinstance(bins, ChannelBins)
        self.assertEqual(bins.size, 4)  
        self.assertListEqual(bins.counts.tolist(), [1, 0, 6, 3])
        self.assertListEqual(bins.chan_nums.tolist(), [0, 1, 2, 3])  
        assert bins.exposure == 9.904
        
        # time range
        bins = self.ev.count_spectrum(time_ranges=[1.0, 5.0])
        assert bins.size == 4
        assert (bins.counts == [0, 0, 1, 2]).all()
        
        # TimeRange
        bins = self.ev.count_spectrum(time_ranges=TimeRange(1.0, 5.0))
        assert bins.size == 4
        assert (bins.counts == [0, 0, 1, 2]).all()
        
        # Gti
        gti = Gti.from_bounds((1.0, 5.0), (3.0, 7.0))
        bins = self.ev.count_spectrum(time_ranges=gti)
        assert bins.size == 4
        assert (bins.counts == [0, 0, 1, 1]).all()
        
        bins = self.ev.count_spectrum(time_ranges=[(1.0, 3.0), (5.0, 7.0)])
        assert bins.size == 4
        assert (bins.counts == [0, 0, 1, 1]).all()  
        
    def test_energy_slice(self):
        
        # slice at end of range
        ev2 = self.ev.energy_slice(50., 300.0)
        self.assertEqual(ev2.size, 9)        
        self.assertTupleEqual(ev2.channel_range, (2,3))        

        # slice at beginning of range
        ev2 = self.ev.energy_slice(15.0, 25.0)
        self.assertEqual(ev2.size, 1)        
        self.assertTupleEqual(ev2.channel_range, (0,1))        

        # slice single channel
        ev2 = self.ev.energy_slice(50.0, 50.0)
        self.assertEqual(ev2.size, 6)        
        self.assertTupleEqual(ev2.channel_range, (2,2))        

        # slice outside range
        ev2 = self.ev.energy_slice(300.0, 1000.0)
        self.assertEqual(ev2.size, 0)        
        self.assertIsNone(ev2.channel_range)
        
    def test_filter_gti(self):
        
        gti = Gti.from_bounds((0.0, 5.0), (2.0, 10.0))
        ev_filtered = self.ev.filter_gti(gti)
        assert ev_filtered.size == 6
        assert ev_filtered.times.tolist() == [0.706, 1.640, 5.540, 7.790, 
                                              9.602, 9.726]
        
        # zero-size GTI
        ev_filtered = self.ev.filter_gti(Gti())
        assert ev_filtered.size == 0
    
        # incorrect GTI type
        with self.assertRaises(TypeError):
            self.ev.filter_gti((0.0, 5.0))
          
    def test_get_exposure(self):
        
        # full range, no deadtime
        self.assertEqual(self.ev.get_exposure(), 9.904)
        
        # full range, event deadtime, no overflow deadtime
        self.assertEqual(self.ev.get_exposure(event_deadtime=0.1), 9.204)
        
        # full range, event and overflow deadtime
        self.assertEqual(self.ev.get_exposure(event_deadtime=0.1,
                                              overflow_deadtime=0.2), 8.604)
        
        # one time range
        self.assertEqual(self.ev.get_exposure(time_ranges=[1.0, 3.0]), 2.0)

        # two time ranges
        self.assertEqual(self.ev.get_exposure(time_ranges=[[1.0, 3.0],
                                                           [5.0, 7.0]]), 4.0)

        # input is a TimeRange
        assert self.ev.get_exposure(time_ranges=TimeRange(1.0, 3.0)) == 2.0

        # input is an Intervals (Gti)
        gti = Gti.from_bounds((1.0, 5.0), (3.0, 7.0))
        assert self.ev.get_exposure(time_ranges=gti) == 4.0
        
        # exposure of an empty eventlist
        assert ChannelEventList().get_exposure() == 0.0
        
        # wrong order
        with self.assertRaises(ValueError):
            self.ev.get_exposure(time_ranges=[3.0, 1.0])
     
    def test_merge(self):
        times = [2.060, 2.971, 4.688, 4.938, 6.870, 
                 7.536, 8.200, 9.456, 10.91, 12.43]
        chans = [0, 0, 1, 3, 0, 1, 2, 2, 3, 0]
        ev2 = EventList(times=times, channels=chans, ebounds=self.ev.ebounds)

        # force unique
        ev_merged = EventList.merge([self.ev, ev2], sort=False)
        self.assertEqual(ev_merged.size, 20)
        self.assertListEqual(ev_merged.times.tolist(), 
                             [0.706, 1.640, 2.060, 2.971, 3.185, 3.512, 4.688, 
                              4.938, 5.540, 6.870, 7.536, 7.790, 8.200, 9.456, 
                              9.602, 9.726, 10.45, 10.61, 10.91, 12.43])
        
        # flip order
        ev_merged = EventList.merge([ev2, self.ev], sort=False)
        self.assertListEqual(ev_merged.times.tolist(), 
                             [0.706, 1.640, 2.060, 2.971, 3.185, 3.512, 4.688, 
                              4.938, 5.540, 6.870, 7.536, 7.790, 8.200, 9.456, 
                              9.602, 9.726, 10.45, 10.61, 10.91, 12.43])
        
        # do not force unique and sort
        ev_merged = EventList.merge([ev2, self.ev], sort=True, force_unique=False)
        self.assertEqual(ev_merged.size, 12)
        self.assertListEqual(ev_merged.times.tolist(), 
                             [0.706, 1.640, 3.185, 3.512, 5.540, 7.790, 9.602, 
                              9.726, 10.45, 10.61, 10.91, 12.43])
        
        # add a duplicate time
        times.append(3.185)
        chans.append(2)
        ev3 = EventList(times=times, channels=chans, ebounds=self.ev.ebounds)
        ev_merged = EventList.merge([self.ev, ev3], sort=False)
        self.assertEqual(ev_merged.size, 20)
        self.assertListEqual(ev_merged.times.tolist(), 
                             [0.706, 1.640, 2.060, 2.971, 3.185, 3.512, 4.688, 
                              4.938, 5.540, 6.870, 7.536, 7.790, 8.200, 9.456, 
                              9.602, 9.726, 10.45, 10.61, 10.91, 12.43])

        # non-matching types
        with self.assertRaises(TypeError):
            EnergyEventList.merge([self.ev, ev2])
        
        # merging empty lists
        ev4 = ChannelEventList()
        ev5 = ChannelEventList()
        ev_merged = ChannelEventList.merge([ev4, ev5])
        assert ev_merged.size == 0
        
        # test operator overloading
        ev_merged = self.ev + ev2
        assert ev_merged.size == 20
        
        # single list
        assert ChannelEventList.merge([self.ev]).size == self.ev.size
        
        # no ebounds
        ev = EventList(times=self.ev.times, channels=self.ev.channels)
        ev1 = ev.time_slice(0.0, 5.0)
        ev2 = ev.time_slice(5.0, 11.0)
        ev_merged = ChannelEventList.merge([ev1, ev2])
        assert (ev_merged.times == ev.times).all()
        assert (ev_merged.channels == ev.channels).all()

        # inconsistent energy bounds
        ev1.ebounds = self.ev.ebounds
        ev2.ebounds = Ebounds.from_bounds([5.0, 25.0, 50.0, 100.0], 
                                          [25.0, 50.0, 100.0, 160.0])
        with self.assertRaises(ValueError):
            ChannelEventList.merge([ev1, ev2])
        
        # merge non-contiguous channels
        test_times = [0.706, 1.640, 3.512, 9.602]
        test_chans = [0, 3, 3, 3]
        
        ev1 = self.ev.channel_slice(0, 1)
        ev2 = self.ev.channel_slice(3, 3)
        ev2a = ev2.time_slice(0.0, 5.0)
        ev2b = ev2.time_slice(5.0, 11.0)
        ev_merged = ChannelEventList.merge([ev1, ev2a, ev2b])
        assert (ev_merged.times == test_times).all()
        assert (ev_merged.channels == test_chans).all()    

        # merge non-contiguous channels when some are uncalibrated
        # uncalibrated channels all map to existing calibrated channels in 
        # other lists
        ev1 = self.ev.channel_slice(0, 1)
        ev2 = self.ev.channel_slice(3, 3)
        ev2a = ev2.time_slice(0.0, 5.0)
        ev2a.ebounds = None
        ev2b = ev2.time_slice(5.0, 11.0)
        ev_merged = ChannelEventList.merge([ev1, ev2a, ev2b])
        assert (ev_merged.times == test_times).all()
        assert (ev_merged.channels == test_chans).all()

        # merge non-contiguous channels when some have inconsistent calibration
        ev1 = self.ev.channel_slice(0, 1)
        ev2 = self.ev.channel_slice(3, 3)
        ev2a = ev2.time_slice(0.0, 5.0)
        ev2a.ebounds = Ebounds.from_bounds([90.0], [170.0])
        ev2b = ev2.time_slice(5.0, 11.0)
        with self.assertRaises(ValueError):
            ChannelEventList.merge([ev1, ev2a, ev2b])
    
        # merge event lists with grouped channels if the channel groupings 
        # conflict
        ev1 = ChannelEventList(times=self.ev.times, channels=self.ev.channels,
                               channel_axis=ChannelBinAxis([0, 2], [1, 3]))
        ev2 = ChannelEventList(times=self.ev.times, channels=self.ev.channels,
                               channel_axis=ChannelBinAxis([0], [3]))
        with self.assertRaises(ValueError):
            ChannelEventList.merge([ev1, ev2])
        
        # merging without ebounds
        ev1 = self.ev.channel_slice(0, 2)
        ev2 = self.ev.channel_slice(3, 3)
        ev1.ebounds = None
        ev2.ebounds = None
        ev_merged = ChannelEventList.merge([ev1, ev2])
        assert (ev_merged.times == self.ev.times).all()
        assert (ev_merged.channels == self.ev.channels).all()

        # non-contiguous channels where some are calibrated and some are not,
        # but the uncalibrated introduce new channels, which cannot be merged
        ev1 = self.ev.channel_slice(0, 1)
        ev2 = self.ev.channel_slice(3, 3)
        ev2.ebounds = None
        with self.assertRaises(ValueError):
            ChannelEventList.merge([ev1, ev2])
        

    def test_rebin_energy(self):
        
        ev2 = self.ev.rebin_energy(combine_by_factor, 2)
        self.assertEqual(ev2.size, 10)
        self.assertEqual(ev2.num_chans, 2)
        self.assertListEqual(ev2.channels.tolist(), 
                             [0, 1, 1, 1, 1, 1, 1, 1, 1, 1])
                             
        # number of energy channels is zero
        ev = ChannelEventList()
        assert ev.rebin_energy(combine_by_factor, 2).size == 0
        
        ev2 = self.ev.rebin_energy(combine_by_factor, 5)
        assert ev2.size == 10
        assert ev2.num_chans == 1
        
    def test_sort(self):
        self.ev.sort_channels()
        self.assertListEqual(self.ev.channels.tolist(), 
                             [0, 2, 2, 2, 2, 2, 2, 3, 3, 3])
        self.assertListEqual(self.ev.times.tolist(),
                            [0.706, 3.185, 5.540, 7.790, 9.726, 10.45, 10.61,
                             1.640, 3.512, 9.602])

        self.ev.sort_time()
        self.assertListEqual(self.ev.channels.tolist(), 
                             [0, 3, 2, 3, 2, 2, 3, 2, 2, 2])
        self.assertListEqual(self.ev.times.tolist(),
                            [0.706, 1.640, 3.185, 3.512, 5.540, 
                             7.790, 9.602, 9.726, 10.45, 10.61])
        
        # sort descending
        self.ev.sort(field='TIME', ascending=False)
        assert self.ev.times.tolist() == [10.61, 10.45, 9.726, 9.602, 7.790,
                                          5.540, 3.512, 3.185, 1.640, 0.706]

        self.ev.sort_time()
    
    def test_sort_preserves_event_order_within_ties(self):
        times = [2., 2., 1., 1., 3., 3.]
        channels = [2, 1, 0, 2, 1, 0]
        by_time = ChannelEventList(times=times, channels=channels)
        by_time.sort_time()
        self.assertEqual(list(zip(by_time.times, by_time.channels)),
                         [(1., 0), (1., 2), (2., 2), (2., 1), (3., 1), (3., 0)])

        by_channel = ChannelEventList(times=times, channels=channels)
        by_channel.sort_channels()
        self.assertEqual(list(zip(by_channel.times, by_channel.channels)),
                         [(1., 0), (3., 0), (2., 1), (3., 1), (2., 2), (1., 2)])

    def test_time_slice(self):
        
        # slice at end of range
        ev2 = self.ev.time_slice(9.0, 15.0)
        self.assertEqual(ev2.size, 4)        
        self.assertTupleEqual(ev2.time_range, (9.602, 10.61))        

        # slice at beginning of range
        ev2 = self.ev.time_slice(0.0, 4.0)
        self.assertEqual(ev2.size, 4)        
        self.assertTupleEqual(ev2.time_range, (0.706, 3.512))        

        # slice middle
        ev2 = self.ev.time_slice(5.0, 8.0)
        self.assertEqual(ev2.size, 2)        
        self.assertTupleEqual(ev2.time_range, (5.540, 7.790))        

        # slice outside range
        ev2 = self.ev.time_slice(15., 20.)
        self.assertEqual(ev2.size, 0)        
        self.assertIsNone(ev2.time_range)     
        
        # only specify tstart
        ev2 = self.ev.time_slice(tstart=9.0)
        assert ev2.size == 4
        assert ev2.time_range == (9.602, 10.61)  

        # only specify tstop
        ev2 = self.ev.time_slice(tstop=4.0)
        assert ev2.size == 4
        assert ev2.time_range == (0.706, 3.512)  
        
        # specify neither tstart nor tstop
        ev2 = self.ev.time_slice()
        assert ev2.size == 10
        assert ev2.time_range == (0.706, 10.61)
    
    def test_init_errors(self):
        with self.assertRaises(ValueError):
            EventList(times=self.ev.times[1:], channels=self.ev.channels)
        
        with self.assertRaises(TypeError):
            EventList(times=self.ev.times, channels=self.ev.channels, ebounds=1)
        
        with self.assertRaises(AttributeError):
            ev = EventList(times=self.ev.times, channels=self.ev.channels)
            ev.energy_slice(50.0, 300.0)
        
        with self.assertRaises(ValueError):
            ChannelEventList(times=self.ev.times)

    def test_init_empty(self):
        
        ev = ChannelEventList()
        assert ev.size == 0
    
    def test_init_with_array(self):
        
        event_arr = self.ev.events
        ev = ChannelEventList(events=event_arr)
        assert ev.size == 10

    def test__getitem__(self):
        # get columns
        assert (self.ev['TIME'] == self.times).all()
        assert (self.ev['PHA'] == self.chans).all()
        
        # get an event
        event = self.ev[1]
        event.size == 1
        event['TIME'] == 1.640
        event['PHA'] == 3
        
        # get range of events
        events = self.ev[1:4]
        assert events.size == 3
        assert events['TIME'].tolist() == [1.640, 3.185, 3.512]
        assert events['PHA'].tolist() == [3, 2, 3]

    def test__iter__(self):
        for i, event in enumerate(self.ev):
            assert event['TIME'] == self.times[i]
            assert event['PHA'] == self.chans[i]
    
    def test__repr__(self):
        r = '<ChannelEventList: 10 events;\n time range (0.706, 10.61);\n ' \
            'channel range (np.int64(0), np.int64(3))>'
        assert repr(self.ev) == r


class TestEnergyEventList(unittest.TestCase):
    
    def setUp(self):
        self.times = [0.706, 1.640, 3.185, 3.512, 5.540, 
                      7.790, 9.602, 9.726, 10.45, 10.61]
        self.energies = [500.257, 891.767, 667.441, 636.760, 100.774, 
                         760.264, 326.014, 726.079, 610.919, 218.840]
        self.ev = EnergyEventList(times=self.times, energies=self.energies) 

    def test_emax(self):
        assert self.ev.emax == 891.767
    
    def test_emin(self):
        assert self.ev.emin == 100.774
    
    def test_energy_range(self):
        assert self.ev.energy_range == (100.774, 891.767)
    
    def test_bin(self):
        
        e_edges = np.geomspace(100.0, 1000.0, 11)
        
        # full range, no deadtime, bin into 1 s starting at 0
        bins = self.ev.bin(bin_by_time, 1.0, energy_edges=e_edges, time_ref=0.0, 
                           event_deadtime=0.0, overflow_deadtime=0.0)
        self.assertEqual(bins.num_chans, 10)
        self.assertEqual(bins.num_times, 11)
        counts = [[0, 0, 0, 0, 0, 0, 1, 0, 0, 0], 
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 1], 
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0], 
                  [0, 0, 0, 0, 0, 0, 0, 0, 2, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0], 
                  [1, 0, 0, 0, 0, 0, 0, 0, 0, 0], 
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0], 
                  [0, 0, 0, 0, 0, 0, 0, 0, 1, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0], 
                  [0, 0, 0, 0, 0, 1, 0, 0, 1, 0], 
                  [0, 0, 0, 1, 0, 0, 0, 1, 0, 0]]
        for i in range(11):
             self.assertListEqual(bins.counts[i].tolist(), counts[i])
        self.assertListEqual(bins.exposure.tolist(), [1.0]*11)

        
        # full range, event deadtime, no overflow deadtime
        bins = self.ev.bin(bin_by_time, 1.0, energy_edges=e_edges, time_ref=0.0,
                           event_deadtime=0.1, overflow_deadtime=0.0)
        self.assertEqual(bins.num_chans, 10)
        self.assertEqual(bins.num_times, 11)
        self.assertListEqual(bins.exposure.tolist(), [0.9, 1.0, 1.0, 0.8, 1.0, 
                                                      0.9, 1.0, 0.9, 1.0, 0.8, 
                                                      0.8])

        # full range, event deadtime, and overflow deadtime
        bins = self.ev.bin(bin_by_time, 1.0, energy_edges=e_edges, time_ref=0.0, 
                           event_deadtime=0.1, overflow_deadtime=0.2)
        self.assertEqual(bins.num_chans, 10)
        self.assertEqual(bins.num_times, 11)
        self.assertListEqual(bins.exposure.tolist(), [0.9, 0.8, 1.0, 0.8, 1.0, 
                                                      0.9, 1.0, 0.9, 1.0, 0.8, 
                                                      0.8])

        # bin starting at tstart
        bins = self.ev.bin(bin_by_time, 1.0, energy_edges=e_edges, time_ref=2.0, 
                           event_deadtime=0.0, overflow_deadtime=0.0, tstart=2.0)
        self.assertEqual(bins.num_chans, 10)
        self.assertEqual(bins.num_times, 9)
        counts = [[0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0, 2, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0, 0, 0, 0, 0], 
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0, 1, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 1, 0, 0, 1, 0], 
                  [0, 0, 0, 1, 0, 0, 0, 1, 0, 0]]
        for i in range(9):
             self.assertListEqual(bins.counts[i].tolist(), counts[i])
    
        # bin ending at tstop
        bins = self.ev.bin(bin_by_time, 1.0, energy_edges=e_edges, time_ref=0.0, 
                           event_deadtime=0.0, overflow_deadtime=0.0, tstop=9.0)
        self.assertEqual(bins.num_chans, 10)
        self.assertEqual(bins.num_times, 9)
        counts = [[0, 0, 0, 0, 0, 0, 1, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0, 0, 1], 
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0, 2, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0, 0, 0, 0, 0], 
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0, 1, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]] 
        for i in range(9):
             self.assertListEqual(bins.counts[i].tolist(), counts[i])

        # bin starting at tstart and ending at tstop
        bins = self.ev.bin(bin_by_time, 1.0, energy_edges=e_edges, time_ref=2.0, 
                           event_deadtime=0.0, overflow_deadtime=0.0, tstart=2.0,
                           tstop=9.0)
        self.assertEqual(bins.num_chans, 10)
        self.assertEqual(bins.num_times, 7)
        counts = [[0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0, 2, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0, 0, 0, 0, 0], 
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0, 1, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]] 
        for i in range(7):
             self.assertListEqual(bins.counts[i].tolist(), counts[i])

        # bin outside of range
        bins = self.ev.bin(bin_by_time, 1.0, energy_edges=e_edges, time_ref=20.0,
                           event_deadtime=0.0, overflow_deadtime=0.0, tstart=20.0, 
                           tstop=22.0)
        self.assertEqual(bins.num_chans, 10)
        self.assertEqual(bins.num_times, 2)
        counts = [[0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]]
        for i in range(2):
             self.assertListEqual(bins.counts[i].tolist(), counts[i])
        
        # don't define energy_edges
        with self.assertRaises(ValueError):
            self.ev.bin(bin_by_time, 1.0, time_ref=0.0)

    def test_count_spectrum(self):
        
        e_edges = np.geomspace(100.0, 1000.0, 11)

        # no deadtime
        bins = self.ev.count_spectrum(e_edges)
        self.assertEqual(bins.size, 10)  
        assert (bins.counts == [1, 0, 0, 1, 0, 1, 1, 1, 4, 1]).all()
        assert bins.exposure == 9.904
        
        # deadtime
        bins = self.ev.count_spectrum(e_edges, event_deadtime=0.1, 
                                      overflow_deadtime=0.2)
        self.assertEqual(bins.size, 10)  
        assert bins.exposure == 8.904
                
        # time range
        bins = self.ev.count_spectrum(e_edges, time_ranges=[1.0, 5.0])
        assert bins.size == 10
        assert (bins.counts == [0, 0, 0, 0, 0, 0, 0, 0, 2, 1]).all()
        
        # TimeRange
        bins = self.ev.count_spectrum(e_edges, time_ranges=TimeRange(1.0, 5.0))
        assert bins.size == 10
        assert (bins.counts == [0, 0, 0, 0, 0, 0, 0, 0, 2, 1]).all()
        
        # Gti
        gti = Gti.from_bounds((1.0, 5.0), (3.0, 7.0))
        bins = self.ev.count_spectrum(e_edges, time_ranges=gti)
        assert bins.size == 10
        assert (bins.counts == [1, 0, 0, 0, 0, 0, 0, 0, 0, 1]).all()
        
        bins = self.ev.count_spectrum(e_edges, time_ranges=[(1.0, 3.0), (5.0, 7.0)])
        assert bins.size == 10
        assert (bins.counts == [1, 0, 0, 0, 0, 0, 0, 0, 0, 1]).all()

        # using ebounds
        ebounds = Ebounds.from_bounds(e_edges[:-1], e_edges[1:])
        bins = self.ev.count_spectrum(ebounds)
        self.assertEqual(bins.size, 10)  
        assert (bins.counts == [1, 0, 0, 1, 0, 1, 1, 1, 4, 1]).all()
        assert bins.exposure == 9.904
        
    def test_energy_slice(self):
        ev2 = self.ev.energy_slice(700.0, 1000.0)
        assert ev2.size == 3
    
    def test_sort_energy(self):
        self.ev.sort_energy()
        assert self.ev.energies[0] == 100.774
        assert self.ev.times[0] == 5.540
        assert self.ev.energies[-1] == 891.767
        assert self.ev.times[-1] == 1.640

    def test__repr__(self):
        r = '<EnergyEventList: 10 events;\n time range (0.706, 10.61);\n ' \
            'energy range (100.774, 891.767)>'
        assert repr(self.ev) == r


class TestPixelChannelEventList(unittest.TestCase):
    
    def setUp(self):
        self.times = [0.706, 1.640, 3.185, 3.512, 5.540, 
                      7.790, 9.602, 9.726, 10.45, 10.61]
        self.chans = [0, 3, 2, 3, 2, 2, 3, 2, 2, 2]     
        self.det_x = [9, 4, 2, 1, 6, 9, 7, 7, 5, 5]
        self.det_y = [1, 6, 0, 2, 5, 3, 8, 3, 5, 4]
        ebounds = Ebounds.from_bounds([10.0, 20.0, 40.0, 80.0], 
                                      [20.0, 40.0, 80.0, 160.0])
        self.ev = PixelChannelEventList(times=self.times, channels=self.chans, 
                                        detx=self.det_x, dety=self.det_y,
                                        ebounds=ebounds)

    def test_detx(self):
        assert (self.ev.detx == self.det_x).all()

    def test_detx_axis(self):
        assert isinstance(self.ev.detx_axis, ChannelBinAxis)

    def test_dety(self):
        assert (self.ev.dety == self.det_y).all()

    def test_dety_axis(self):
        assert isinstance(self.ev.dety_axis, ChannelBinAxis)
    
    def test_detx_range(self):
        assert self.ev.detx_range == (1, 9)
        # zero-size
        assert PixelChannelEventList().detx_range is None

    def test_dety_range(self):
        assert self.ev.dety_range == (0, 8)
        # zero-size
        assert PixelChannelEventList().dety_range is None

    def test_image(self):
        img = self.ev.image()
        assert img.range == ((1, 9), (0, 8))
        assert img.size == (9, 9)
        counts = [[0, 0, 1, 0, 0, 0, 0, 0, 0],
                  [1, 0, 0, 0, 0, 0, 0, 0, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0],
                  [0, 0, 0, 0, 0, 0, 1, 0, 0],
                  [0, 0, 0, 0, 1, 1, 0, 0, 0],
                  [0, 0, 0, 0, 0, 1, 0, 0, 0],
                  [0, 0, 0, 1, 0, 0, 0, 0, 1],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0],
                  [0, 1, 0, 1, 0, 0, 0, 0, 0]]
        assert (img.counts == counts).all()
        
        gti = Gti.from_bounds([2.0], [5.0])
        img = self.ev.image(time_ranges=gti)
        assert img.range == ((1, 9), (0, 8))
        assert img.size == (9, 9)
        assert img.counts.sum() == 2
    
    def test_integrate_pixels(self):
        ev2 = self.ev.integrate_pixels(detx_range=(0, 4), dety_range=(0,4))
        assert isinstance(ev2, ChannelEventList)
        assert ev2.size == 2
        assert (ev2.times == [3.185, 3.512]).all()
        assert (ev2.channels == [2, 3]).all()
            
    def test_pixel_slice(self):
        ev2 = self.ev.pixel_slice(detx_range=(0, 4), dety_range=(0, 4))
        assert ev2.size == 2
        assert (ev2.times == [3.185, 3.512]).all()
        assert (ev2.channels == [2, 3]).all()
        
        ev2 = self.ev.pixel_slice(detx_range=(0, 4))
        assert ev2.size == 3
        assert (ev2.times == [1.640, 3.185, 3.512]).all()
        assert (ev2.channels == [3, 2, 3]).all()

        ev2 = self.ev.pixel_slice(dety_range=(0, 4))
        assert ev2.size == 6
        assert (ev2.times == [0.706, 3.185, 3.512, 7.790, 9.726, 10.61]).all()
        assert (ev2.channels == [0, 2, 3, 2, 2, 2]).all()
    
        ev2 = self.ev.pixel_slice(detx_range=(20, 30))
        assert ev2.size == 0
    
    def test_init_errors(self):
        
        ev = PixelChannelEventList(times=self.times, channels=self.chans,
                                   detx=self.det_x, dety=self.det_y,
                                   detx_axis=self.ev.detx_axis)
        assert ev.detx_axis == self.ev.detx_axis
                                   
        with self.assertRaises(TypeError):
            PixelChannelEventList(times=self.times, channels=self.chans,
                                  detx=self.det_x, dety=self.det_y, 
                                  detx_axis=(1, 9))

        ev = PixelChannelEventList(times=self.times, channels=self.chans,
                                   detx=self.det_x, dety=self.det_y,
                                   dety_axis=self.ev.dety_axis)
        assert ev.dety_axis == self.ev.dety_axis

        with self.assertRaises(TypeError):
            PixelChannelEventList(times=self.times, channels=self.chans,
                                  detx=self.det_x, dety=self.det_y, 
                                  dety_axis=(0, 8))


class TestPixelEnergyEventList(unittest.TestCase):
    
    def setUp(self):
        self.times = [0.706, 1.640, 3.185, 3.512, 5.540, 
                      7.790, 9.602, 9.726, 10.45, 10.61]
        self.energies = [500.257, 891.767, 667.441, 636.760, 100.774, 
                         760.264, 326.014, 726.079, 610.919, 218.840]
        self.det_x = [9, 4, 2, 1, 6, 9, 7, 7, 5, 5]
        self.det_y = [1, 6, 0, 2, 5, 3, 8, 3, 5, 4]

        self.ev = PixelEnergyEventList(times=self.times, energies=self.energies,
                                       detx=self.det_x, dety=self.det_y) 

    def test_detx(self):
        assert (self.ev.detx == self.det_x).all()

    def test_dety(self):
        assert (self.ev.dety == self.det_y).all()
    
    def test_detx_range(self):
        assert self.ev.detx_range == (1, 9)
        # zero-size
        assert PixelChannelEventList().detx_range is None

    def test_dety_range(self):
        assert self.ev.dety_range == (0, 8)
        # zero-size
        assert PixelChannelEventList().dety_range is None

    def test_integrate_pixels(self):
        ev2 = self.ev.integrate_pixels(detx_range=(0, 4), dety_range=(0,4))
        assert isinstance(ev2, EnergyEventList)
        assert ev2.size == 2
        assert (ev2.times == [3.185, 3.512]).all()
        assert (ev2.energies == [667.441, 636.760]).all()
        
    def test_pixel_slice(self):
        ev2 = self.ev.pixel_slice(detx_range=(0, 4), dety_range=(0, 4))
        assert ev2.size == 2
        assert (ev2.times == [3.185, 3.512]).all()
        assert (ev2.energies == [667.441, 636.760]).all()

        ev2 = self.ev.pixel_slice(detx_range=(20, 30))
        assert ev2.size == 0


class TestSkyChannelEventList(unittest.TestCase):
    
    def setUp(self):
        self.times = [0.706, 1.640, 3.185, 3.512, 5.540, 
                      7.790, 9.602, 9.726, 10.45, 10.61]
        self.chans = [0, 3, 2, 3, 2, 2, 3, 2, 2, 2]     
        self.ra = [34.45, 32.19, 34.74, 33.78, 33.52, 
                   31.17, 33.59, 30.01, 33.40, 34.19]
        self.dec = [2.77, 4.23, 0.42, 3.94, 1.52,
                    2.49, 1.42, 2.46, 3.65, 2.98]
        ebounds = Ebounds.from_bounds([10.0, 20.0, 40.0, 80.0], 
                                      [20.0, 40.0, 80.0, 160.0])
        self.ev = SkyChannelEventList(times=self.times, channels=self.chans, 
                                      ra=self.ra, dec=self.dec, ebounds=ebounds)
                                        
    def test_dec(self):
        assert (self.ev.dec == self.dec).all()

    def test_ra(self):
        assert (self.ev.ra == self.ra).all()

    def test_dec_range(self):
        assert self.ev.dec_range == (0.42, 4.23)
        # zero-size
        assert SkyChannelEventList().dec_range is None

    def test_ra_range(self):
        assert self.ev.ra_range == (30.01, 34.74)
        # zero-size
        assert SkyChannelEventList().ra_range is None

    def test_integrate_sky(self):
        ev2 = self.ev.integrate_sky(ra_range=(30.0, 32.0), dec_range=(0.0, 3.0))
        assert isinstance(ev2, ChannelEventList)
        assert ev2.size == 2
        assert (ev2.times == [7.790, 9.726]).all()
        assert (ev2.channels == [2, 2]).all()
        
        ev2 = self.ev.integrate_sky(ra_center=35.0, dec_center=0.0, radius=1.0)
        assert isinstance(ev2, ChannelEventList)
        assert ev2.size == 1
        assert ev2.times[0] == 3.185
        assert ev2.channels[0] == 2
       
    def test_sky_slice(self):
        ev2 = self.ev.sky_slice(ra_range=(30.0, 32.0), dec_range=(0.0, 3.0))
        assert ev2.size == 2
        assert (ev2.times == [7.790, 9.726]).all()
        assert (ev2.channels == [2, 2]).all()
    
    def test_cone_slice(self):
        ev2 = self.ev.cone_slice(35.0, 0.0, 1.0)
        assert ev2.size == 1
        assert ev2.times[0] == 3.185
        assert ev2.channels[0] == 2
        assert ev2.ra[0] == 34.74
        assert ev2.dec[0] == 0.42
        
        # empty
        ev = SkyChannelEventList()
        ev2 = ev.cone_slice(35.0, 0.0, 1.0)
        assert ev2.size == 0
        
        # slice is far away from all events in event list
        ev2 = self.ev.cone_slice(0.0, -50.0, 5.0)
        assert ev2.size == 0
        

class TestSkyEnergyEventList(unittest.TestCase):
    
    def setUp(self):
        self.times = [0.706, 1.640, 3.185, 3.512, 5.540, 
                      7.790, 9.602, 9.726, 10.45, 10.61]
        self.ra = [34.45, 32.19, 34.74, 33.78, 33.52, 
                   31.17, 33.59, 30.01, 33.40, 34.19]
        self.dec = [2.77, 4.23, 0.42, 3.94, 1.52,
                    2.49, 1.42, 2.46, 3.65, 2.98]
        self.energies = [500.257, 891.767, 667.441, 636.760, 100.774, 
                         760.264, 326.014, 726.079, 610.919, 218.840]
        self.ev = SkyEnergyEventList(times=self.times, energies=self.energies, 
                                     ra=self.ra, dec=self.dec)
                                        
    def test_dec(self):
        assert (self.ev.dec == self.dec).all()

    def test_ra(self):
        assert (self.ev.ra == self.ra).all()

    def test_dec_range(self):
        assert self.ev.dec_range == (0.42, 4.23)
        # zero-size
        assert SkyEnergyEventList().dec_range is None

    def test_ra_range(self):
        assert self.ev.ra_range == (30.01, 34.74)
        # zero-size
        assert SkyEnergyEventList().ra_range is None

    def test_integrate_sky(self):
        ev2 = self.ev.integrate_sky(ra_range=(30.0, 32.0), dec_range=(0.0, 3.0))
        assert isinstance(ev2, EnergyEventList)
        assert ev2.size == 2
        assert (ev2.times == [7.790, 9.726]).all()
        assert (ev2.energies == [760.264, 726.079]).all()
        
        ev2 = self.ev.integrate_sky(ra_center=35.0, dec_center=0.0, radius=1.0)
        assert isinstance(ev2, EnergyEventList)
        assert ev2.size == 1
        assert ev2.times[0] == 3.185
        assert ev2.energies[0] == 667.441
       
    def test_sky_slice(self):
        ev2 = self.ev.sky_slice(ra_range=(30.0, 32.0), dec_range=(0.0, 3.0))
        assert ev2.size == 2
        assert (ev2.times == [7.790, 9.726]).all()
        assert (ev2.energies == [760.264, 726.079]).all()
    
    def test_cone_slice(self):
        ev2 = self.ev.cone_slice(35.0, 0.0, 1.0)
        assert ev2.size == 1
        assert ev2.times[0] == 3.185
        assert ev2.energies[0] == 667.441
        assert ev2.ra[0] == 34.74
        assert ev2.dec[0] == 0.42

        # empty
        ev = SkyEnergyEventList()
        ev2 = ev.cone_slice(35.0, 0.0, 1.0)
        assert ev2.size == 0

        # slice is far away from all events in event list
        ev2 = self.ev.cone_slice(0.0, -50.0, 5.0)
        assert ev2.size == 0
