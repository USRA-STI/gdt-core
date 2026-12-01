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
from gdt.core.data_primitives.axes import BinAxis, TimeBinAxis, EnergyBinAxis, \
                                          ChannelBinAxis
                          
from gdt.core.data_primitives.bins import Bins, ExposureBins, ChannelBins, \
                                          TimeBins, EnergyBins, TimeEnergyBins, \
                                          TimeChannelBins
from gdt.core.data_primitives.intervals import Ebounds


class TestBins(unittest.TestCase):
    
    def setUp(self):
        self.counts = [0, 20, 12, 3, 20, 12]
        self.lo = [0.0, 1.0, 2.5, 3.5, 4.5, 5.5]
        self.hi = [1.0, 2.0, 3.5, 4.5, 5.5, 6.5]
        self.bins = Bins(self.counts, self.lo, self.hi)
    
    def test_axes(self):
        assert isinstance(self.bins.axes, BinAxis)
        assert len(self.bins.axes) == len(self.bins)
    
    def test_centroids(self):
        assert self.bins.centroids.tolist() == [0.5, 1.5, 3.0, 4.0, 5.0, 6.0]
    
    def test_counts(self):
        assert (self.bins.counts == self.counts).all()
    
    def test_count_uncertainty(self):
        uncerts = np.array([0.0, 4.47213595, 3.46410162, 1.73205081, 4.47213595,
                            3.46410162])
        assert np.isclose(self.bins.count_uncertainty, uncerts, atol=1e-6).all()

    def test_hi_edges(self):
        assert (self.bins.hi_edges == self.hi).all()

    def test_lo_edges(self):
        assert (self.bins.lo_edges == self.lo).all()
    
    def test_ndim(self):
        assert self.bins.ndim == 1
    
    def test_range(self):
        assert self.bins.range == (0.0, 6.5)
    
    def test_rates(self):
        rates = np.array([0.0 / 1.0, 20.0 / 1.0, 12.0 / 1.0, 3.0 / 1.0, 
                          20.0 / 1.0, 12 / 1.0])
        assert (self.bins.rates == rates).all()

    def test_rate_uncertainty(self):
        uncerts = np.array([0.0, 4.47213595, 3.46410162, 1.73205081, 4.47213595,
                            3.46410162])    
        assert np.isclose(self.bins.rate_uncertainty, uncerts, atol=1e-6).all()

    def test_shape(self):
        assert self.bins.shape == (6,)
    
    def test_size(self):
        assert self.bins.size == 6

    def test_widths(self):
        widths = np.repeat(1.0, 6)
        assert (self.bins.widths == widths).all()

    def test_contiguous_bins(self):
        cont_bins = self.bins.contiguous_bins()
        assert len(cont_bins) == 2
        assert cont_bins[0].range == (0.0, 2.0)
        assert cont_bins[1].range == (2.5, 6.5)
        
        # don't precalculate contiguous segments
        bins = Bins(self.counts, self.lo, self.hi, precalc_good_segments=False)
        cont_bins = bins.contiguous_bins()
        assert len(cont_bins) == 2
        assert cont_bins[0].range == (0.0, 2.0)
        assert cont_bins[1].range == (2.5, 6.5)

    def test_from_rates(self):
        bins = Bins.from_rates(self.bins.rates, self.bins.rate_uncertainty,
                               lo_edges=self.bins.lo_edges, 
                               hi_edges=self.bins.hi_edges)
       
        assert (bins.counts == self.bins.counts).all()
        assert (bins.count_uncertainty == self.bins.count_uncertainty).all()
        assert (bins.lo_edges == self.bins.lo_edges).all()
        assert (bins.hi_edges == self.bins.hi_edges).all()
        
        # not specifying edges or axes
        with self.assertRaises(ValueError):
            Bins.from_rates(self.bins.rates, self.bins.rate_uncertainty)

    def test_integrate(self):
        int_bin = self.bins.integrate()
        
        assert len(int_bin) == 1
        assert int_bin.counts == 67
        assert np.isclose(int_bin.count_uncertainty, 8.18535277, atol=1e-6)
        assert int_bin.lo_edges == 0.0
        assert int_bin.hi_edges == 6.5
        
        # integration starts before the data range
        int_bin = self.bins.integrate(start=-1)
        assert int_bin.counts == 67
        assert np.isclose(int_bin.count_uncertainty, 8.18535277, atol=1e-6)
        assert int_bin.lo_edges == 0.0
        assert int_bin.hi_edges == 6.5

        # integration ends after the data range
        int_bin = self.bins.integrate(stop=10.0)
        assert int_bin.counts == 67
        assert np.isclose(int_bin.count_uncertainty, 8.18535277, atol=1e-6)
        assert int_bin.lo_edges == 0.0
        assert int_bin.hi_edges == 6.5
        
        # invalid axis
        with self.assertRaises(ValueError):
            self.bins.integrate(axis=-2)
        with self.assertRaises(ValueError):
            self.bins.integrate(axis=2)
            
        # invalid start >= stop
        with self.assertRaises(ValueError):
            self.bins.integrate(start=3.0, stop=2.0)        
    
    def test_iter(self):
        
        for i, bin in enumerate(self.bins):
            assert bin.counts == self.counts[i]
            assert bin.lo_edges == self.lo[i]
            assert bin.hi_edges == self.hi[i]
    
    def test_iter_axis(self):
        
        for i, bin in enumerate(self.bins.iter_axis(axis=0)):
            assert bin.counts == self.counts[i]
            assert bin.lo_edges == self.lo[i]
            assert bin.hi_edges == self.hi[i]
        
        # invalid axis
        with self.assertRaises(ValueError):
            list(self.bins.iter_axis(axis=-1))            
        with self.assertRaises(ValueError):
            list(self.bins.iter_axis(axis=2))            

    def test_merge(self):
        
        counts = [5, 7, 8]
        
        # merge at high end
        low = [6.5, 7.5, 8.5]
        high = [7.5, 8.5, 9.5]
        bins2 = Bins(counts, low, high)
        bins_merged = Bins.merge([self.bins, bins2])
        assert bins_merged.hi_edges.tolist() == [1.0, 2.0, 3.5, 4.5, 5.5, 6.5, 
                                                 7.5, 8.5, 9.5]
        assert bins_merged.lo_edges.tolist() == [0.0, 1.0, 2.5, 3.5, 4.5, 5.5, 
                                                 6.5, 7.5, 8.5]

        # flip order
        bins_merged = Bins.merge([bins2, self.bins])
        assert bins_merged.hi_edges.tolist() == [1.0, 2.0, 3.5, 4.5, 5.5, 6.5, 
                                                 7.5, 8.5, 9.5]
        assert bins_merged.lo_edges.tolist() == [0.0, 1.0, 2.5, 3.5, 4.5, 5.5, 
                                                 6.5, 7.5, 8.5]
        
        # merge at low end
        low = [-3.0, -2.0, -1.0]
        high = [-2.0, -1.0, 0.0]
        bins2 = Bins(counts, low, high)
        bins_merged = Bins.merge([self.bins, bins2])
        assert bins_merged.hi_edges.tolist() == [-2.0, -1.0, 0.0, 1.0, 2.0, 3.5, 
                                                 4.5, 5.5, 6.5]
        assert bins_merged.lo_edges.tolist() == [-3.0, -2.0, -1.0, 0.0, 1.0, 
                                                 2.5, 3.5, 4.5, 5.5]
        
        # only merging one Bins
        bins_merged = Bins.merge([self.bins])
        assert bins_merged == self.bins
        
        # overlapping merge (not allowed)
        low = [-1.5, -0.5, 0.5]
        high = [-0.5, 0.5, 1.5]
        bins2 = Bins(counts, low, high)
        with self.assertRaises(ValueError):
            bins_merged = Bins.merge([self.bins, bins2])
        with self.assertRaises(ValueError):
            bins_merged = Bins.merge([bins2, self.bins])
        
        # invalid axis
        with self.assertRaises(ValueError):
            Bins.merge([self.bins, bins2], axis=2)
        
        # invalid object type on merge
        counts = [0, 20, 12, 3, 20, 12]
        exposure = [0.9, 0.8, 0.75, 0.75, 0.8, 0.8]
        low = [0.0, 1.0, 2.5, 3.5, 4.5, 5.5]
        high = [1.0, 2.0, 3.5, 4.5, 5.5, 6.5]
        exp_bins = ExposureBins(counts, low, high, exposure)
        with self.assertRaises(TypeError):
            Bins.merge([self.bins, exp_bins])
        with self.assertRaises(TypeError):
            Bins.merge([exp_bins, self.bins])        

        # invalid object type on sum
        counts = [0, 20, 12, 3, 20, 12]
        exposure = [0.9, 0.8, 0.75, 0.75, 0.8, 0.8]
        low = [0.0, 1.0, 2.5, 3.5, 4.5, 5.5]
        high = [1.0, 2.0, 3.5, 4.5, 5.5, 6.5]
        exp_bins = ExposureBins(counts, low, high, exposure)
        with self.assertRaises(TypeError):
            Bins.sum([self.bins, exp_bins])
        with self.assertRaises(TypeError):
            Bins.sum([exp_bins, self.bins])        
        
    def test_rebin(self):
        
        # rebin full range
        rebinned = self.bins.rebin(combine_by_factor, 2)
        assert rebinned.size == 3
        assert rebinned.hi_edges.tolist() == [2.0, 4.5, 6.5]
        assert rebinned.lo_edges.tolist() == [0.0, 2.5, 4.5]
        assert rebinned.counts.tolist() == [20, 15, 32]
        
        # rebin from start through end of range        
        rebinned = self.bins.rebin(combine_by_factor, 2, start=2.7)
        assert rebinned.size == 4
        assert rebinned.hi_edges.tolist() == [1.0, 2.0, 4.5, 6.5]
        assert rebinned.lo_edges.tolist() == [0.0, 1.0, 2.5, 4.5]
        assert rebinned.counts.tolist() == [0, 20, 15, 32]
        
        # rebin from beginning of range through stop       
        rebinned = self.bins.rebin(combine_by_factor, 2, stop=1.7)
        assert rebinned.size == 5
        assert rebinned.hi_edges.tolist() == [2.0, 3.5, 4.5, 5.5, 6.5]
        assert rebinned.lo_edges.tolist() == [0.0, 2.5, 3.5, 4.5, 5.5]
        assert rebinned.counts.tolist() == [20, 12, 3, 20, 12]

        # rebin middle      
        rebinned = self.bins.rebin(combine_by_factor, 2, start=0.5, stop=3.7)
        assert rebinned.size == 4
        assert rebinned.hi_edges.tolist() == [2.0, 4.5, 5.5, 6.5]
        assert rebinned.lo_edges.tolist() == [0.0, 2.5, 4.5, 5.5]
        assert rebinned.counts.tolist() == [20, 15, 20, 12]
        
        # rebin outside range
        rebinned = self.bins.rebin(combine_by_factor, 2, start=7.0, stop=10.)
        assert rebinned.size == 6
        self.assertListEqual(rebinned.hi_edges.tolist(), [1.0, 2.0, 3.5, 4.5, 5.5, 6.5])
        self.assertListEqual(rebinned.lo_edges.tolist(), [0.0, 1.0, 2.5, 3.5, 4.5, 5.5])
        self.assertListEqual(rebinned.counts.tolist(), [0, 20, 12, 3, 20, 12])

        rebinned = self.bins.rebin(combine_by_factor, 2, stop=-10.0)
        assert rebinned.size == 6        
        self.assertListEqual(rebinned.hi_edges.tolist(), [1.0, 2.0, 3.5, 4.5, 5.5, 6.5])
        self.assertListEqual(rebinned.lo_edges.tolist(), [0.0, 1.0, 2.5, 3.5, 4.5, 5.5])
        self.assertListEqual(rebinned.counts.tolist(), [0, 20, 12, 3, 20, 12])

        # incorrect start >= stop
        with self.assertRaises(ValueError):
            rebinned = self.bins.rebin(combine_by_factor, 2, start=5.0, stop=1.0)

        # invalid axis
        with self.assertRaises(ValueError):
            self.bins.rebin(combine_by_factor, 2, axis=-1)
        with self.assertRaises(ValueError):
            self.bins.rebin(combine_by_factor, 2, axis=2)

    def test_slice(self):
        # middle slice       
        bins2 = self.bins.slice(1.3, 2.7)
        assert bins2.range == (1.0, 3.5)
        
        # slice below lower boundary
        bins2 = self.bins.slice(-1.0, 2.7)
        assert bins2.range == (0.0, 3.5)
        
        # slice above upper boundary
        bins2 = self.bins.slice(1.3, 7.0)
        assert bins2.range == (1.0, 6.5)
        
        # slice covering full range
        bins2 = self.bins.slice(-1.0, 7.0)
        assert bins2.range == (0.0, 6.5)
        
        # slice one bin
        bins2 = self.bins.slice(1.9, 1.9)
        assert bins2.range == (1.0, 2.0)
        
        # slice fully outside range
        bins2 = self.bins.slice(-2.0, -1.0)
        assert bins2.range is None

    def test_slice_axis(self):
        bins2 = self.bins.slice_axis(1.3, 2.7)
        assert bins2.range == (1.0, 3.5)
        
        # invalid axis
        with self.assertRaises(ValueError):
            self.bins.slice_axis(1.3, 2.7, axis=-1)
        with self.assertRaises(ValueError):
            self.bins.slice_axis(1.3, 2.7, axis=2)
    
    def test_sum(self):
        
        bins2 = Bins(self.counts, self.lo, self.hi)
        bins_summed = Bins.sum([self.bins, bins2])
        assert bins_summed.counts.tolist() == [0, 40, 24, 6, 40, 24]
        
        # wrong number of bins
        bins2 = Bins(self.counts[1:], self.lo[1:], self.hi[1:])
        with self.assertRaises(ValueError):
            bins_summed = Bins.sum([self.bins, bins2])

        # non-matching bin edges
        bins2 = Bins(self.counts, self.bins.lo_edges+0.1,
                     self.bins.hi_edges+0.1)
        with self.assertRaises(ValueError):
            bins_summed = Bins.sum([self.bins, bins2])

        # only summing one Bins
        bins2 = Bins.sum([self.bins])
        assert bins2 == self.bins

        # summing wrong type
        with self.assertRaises(TypeError):
            bins_summed = Bins.sum([self.bins, self.bins.axes])

    def test__get_item__(self):
        bins = self.bins[0]
        assert len(bins) == 1
        assert bins.lo_edges == np.array([0.0])
        assert bins.hi_edges == np.array([1.0])
        assert bins.counts == np.array([0])
        
        bins = self.bins[-1]
        assert len(bins) == 1
        assert bins.lo_edges == np.array([5.5])
        assert bins.hi_edges == np.array([6.5])
        assert bins.counts == np.array([12])

        bins = self.bins[0:3]
        assert len(bins) == 3
        assert (bins.lo_edges == np.array([0.0, 1.0, 2.5])).all()
        assert (bins.hi_edges == np.array([1.0, 2.0, 3.5])).all()
        assert (bins.counts == np.array([0, 20, 12])).all()
    
    def test__len__(self):
        assert len(self.bins) == 6
    
    def test_init_errors(self):
        with self.assertRaises(ValueError):
            Bins(1.0, self.lo, self.hi)
        
        with self.assertRaises(ValueError):
            Bins(self.counts, 1.0, self.hi)

        with self.assertRaises(ValueError):
            Bins(self.counts, self.lo, 1.0)

        with self.assertRaises(ValueError):
            Bins(self.counts[1:], self.lo, self.hi)
        
        with self.assertRaises(ValueError):
            Bins(self.counts)

    def test_repr(self):
        repr = '<Bins: 6 bins;\n range (np.float64(0.0), np.float64(6.5))>'
        assert self.bins.__repr__() == repr


class Test2DBins(unittest.TestCase):
    
    def setUp(self):
        counts = [[50, 5, 10], [100, 10, 20], [10, 1, 2], [20, 2, 4]]
        tstart = [0.0, 1.0, 3.0, 4.0]
        tstop = [1.0, 2.0, 4.0, 5.0]
        emin = [10.0, 50.0, 300.0]
        emax = [50.0, 150., 500.0]
        axes = (BinAxis(tstart, tstop), BinAxis(emin, emax))
        self.bins = Bins(counts, axes=axes)
    
    def test_rates(self):
        rates = np.array([[1.25, 0.05, 0.05],
                          [2.50, 0.10, 0.10],
                          [0.25, 0.01, 0.01],
                          [0.50, 0.02, 0.02]]
                )
        assert (self.bins.rates == rates).all()


class TestBinsWithCountUncerts(unittest.TestCase):
    
    def setUp(self):
        counts = [0, 9, 16, 4]
        low = [0.0, 1.0, 2.0, 3.0]
        high = [1.0, 2.0, 3.0, 4.0]
        count_uncerts = [0, 2, 2, 1]
        self.bins = Bins(counts, low, high, count_uncerts=count_uncerts)
    
    def test_centroids(self):
        self.assertListEqual(self.bins.centroids.tolist(), [0.5, 1.5, 2.5, 3.5])
    
    def test_counts(self):
        self.assertListEqual(self.bins.counts.tolist(), [0, 9, 16, 4])

    def test_count_uncertainty(self):
        self.assertListEqual(self.bins.count_uncertainty.tolist(), [0, 2, 2, 1])

    def test_hi_edges(self):
        self.assertListEqual(self.bins.hi_edges.tolist(), [1.0, 2.0, 3.0, 4.0])

    def test_lo_edges(self):
        self.assertListEqual(self.bins.lo_edges.tolist(), [0.0, 1.0, 2.0, 3.0])

    def test_range(self):
        self.assertTupleEqual(self.bins.range, (0.0, 4.0))

    def test_rates(self):
        self.assertListEqual(self.bins.rates.tolist(), [0.0, 9.0, 16.0, 4.0])

    def test_rate_uncertainty(self):
        self.assertListEqual(self.bins.rate_uncertainty.tolist(), 
                             [0.0, 2.0, 2.0, 1.0])

    def test_size(self):
        self.assertEqual(self.bins.size, 4)
    
    def test_widths(self):
        self.assertListEqual(self.bins.widths.tolist(), [1.0, 1.0, 1.0, 1.0])

    def test_slice(self):
        # middle slice       
        bins2 = self.bins.slice(1.3, 2.3)
        self.assertTupleEqual(bins2.range, (1.0, 3.0))
        assert bins2.count_uncertainty.tolist() == [2, 2]
        
        # slice below lower boundary
        bins2 = self.bins.slice(-1.0, 2.3)
        self.assertTupleEqual(bins2.range, (0.0, 3.0))
        assert bins2.count_uncertainty.tolist() == [0, 2, 2]

        # slice above upper boundary
        bins2 = self.bins.slice(1.3, 5.0)
        self.assertTupleEqual(bins2.range, (1.0, 4.0))
        assert bins2.count_uncertainty.tolist() == [2, 2, 1]
        
        # slice covering full range
        bins2 = self.bins.slice(-1.0, 5.0)
        self.assertTupleEqual(bins2.range, (0.0, 4.0))
        assert bins2.count_uncertainty.tolist() == [0, 2, 2, 1]

        # slice one bin
        bins2 = self.bins.slice(2.1, 2.1)
        self.assertTupleEqual(bins2.range, (2.0, 3.0))
        assert bins2.count_uncertainty.tolist() == [2]

        # slice fully outside range
        bins2 = self.bins.slice(-2.0, -1.0)
        self.assertIsNone(bins2.range)
        
    def test_init_errors(self):        
        with self.assertRaises(ValueError):
            Bins(self.bins.counts, self.bins.lo_edges, self.bins.hi_edges, 
                 count_uncerts=self.bins.count_uncertainty[:1])


class TestExposureBins(unittest.TestCase):
    
    def setUp(self):
        counts = [0, 20, 12, 3, 20, 12]
        exposure = [0.9, 0.8, 0.75, 0.75, 0.8, 0.8]
        low = [0.0, 1.0, 2.5, 3.5, 4.5, 5.5]
        high = [1.0, 2.0, 3.5, 4.5, 5.5, 6.5]
        self.bins = ExposureBins(counts, low, high, exposure)
    
    def test_exposure(self):
        self.assertListEqual(self.bins.exposure.tolist(), 
                             [0.9, 0.8, 0.75, 0.75, 0.8, 0.8])

    def test_rates(self):
        self.assertListEqual(self.bins.rates.tolist(), 
                             [0.0, 25.0, 16.0, 4.0, 25.0, 15.0])

    def test_rate_uncertainty(self):
        uncert = self.bins.rate_uncertainty.tolist()
        test = [0.0, 5.59, 4.62, 2.31, 5.59, 4.33]
        for i in range(4):
            self.assertAlmostEqual(uncert[i], test[i], places=2)
    
    def test_contiguous_bins(self):
        cont_bins = self.bins.contiguous_bins()
        self.assertEqual(len(cont_bins), 2)
        self.assertTupleEqual(cont_bins[0].range, (0.0, 2.0))
        self.assertTupleEqual(cont_bins[1].range, (2.5, 6.5))
        
        self.assertEqual(len(cont_bins[0].contiguous_bins()), 1)
    
    def test_from_rates(self):
        bins = ExposureBins.from_rates(self.bins.rates, self.bins.rate_uncertainty,
                                       self.bins.lo_edges, self.bins.hi_edges,
                                       self.bins.exposure)
        assert np.all(bins.counts == self.bins.counts)
        assert np.all(bins.count_uncertainty == self.bins.count_uncertainty)
        assert np.all(bins.lo_edges == self.bins.lo_edges)
        assert np.all(bins.hi_edges == self.bins.hi_edges)
        assert np.all(bins.exposure == self.bins.exposure)
        
        with self.assertRaises(ValueError):
            ExposureBins.from_rates(self.bins.rates, self.bins.rate_uncertainty,
                                    exposure=self.bins.exposure)
    
    def test_rebin(self):

        # rebin full range
        rebinned = self.bins.rebin(combine_by_factor, 2)
        self.assertEqual(rebinned.size, 3)
        self.assertListEqual(rebinned.hi_edges.tolist(), [2.0, 4.5, 6.5])
        self.assertListEqual(rebinned.lo_edges.tolist(), [0.0, 2.5, 4.5])
        self.assertListEqual(rebinned.counts.tolist(), [20, 15, 32])
        exp = [1.7, 1.5, 1.6]
        for i in range(3):
            self.assertAlmostEqual(rebinned.exposure[i], exp[i], places=2)

        # rebin from start through end of range        
        rebinned = self.bins.rebin(combine_by_factor, 2, start=2.7)
        self.assertEqual(rebinned.size, 4)
        self.assertListEqual(rebinned.hi_edges.tolist(), [1.0, 2.0, 4.5, 6.5])
        self.assertListEqual(rebinned.lo_edges.tolist(), [0.0, 1.0, 2.5, 4.5])
        self.assertListEqual(rebinned.counts.tolist(), [0, 20, 15, 32])
        exp = [0.9, 0.8, 1.5, 1.6]
        for i in range(4):
            self.assertAlmostEqual(rebinned.exposure[i], exp[i], places=2)

        # rebin from beginning of range through stop       
        rebinned = self.bins.rebin(combine_by_factor, 2, stop=1.7)
        self.assertEqual(rebinned.size, 5)
        self.assertListEqual(rebinned.hi_edges.tolist(), [2.0, 3.5, 4.5, 5.5, 6.5])
        self.assertListEqual(rebinned.lo_edges.tolist(), [0.0, 2.5, 3.5, 4.5, 5.5])
        self.assertListEqual(rebinned.counts.tolist(), [20, 12, 3, 20, 12])
        exp = [1.7, 0.75, 0.75, 0.8, 0.8]
        for i in range(5):
            self.assertAlmostEqual(rebinned.exposure[i], exp[i], places=2)

        # rebin middle      
        rebinned = self.bins.rebin(combine_by_factor, 2, start=0.5, stop=3.7)
        self.assertEqual(rebinned.size, 4)
        self.assertListEqual(rebinned.hi_edges.tolist(), [2.0, 4.5, 5.5, 6.5])
        self.assertListEqual(rebinned.lo_edges.tolist(), [0.0, 2.5, 4.5, 5.5])
        self.assertListEqual(rebinned.counts.tolist(), [20, 15, 20, 12])
        exp = [1.7, 1.5, 0.8, 0.8]
        for i in range(4):
            self.assertAlmostEqual(rebinned.exposure[i], exp[i], places=2)

        # rebin outside range
        rebinned = self.bins.rebin(combine_by_factor, 2, start=7.0, stop=10.)
        self.assertEqual(rebinned.size, 6)
        self.assertListEqual(rebinned.hi_edges.tolist(), [1.0, 2.0, 3.5, 4.5, 5.5, 6.5])
        self.assertListEqual(rebinned.lo_edges.tolist(), [0.0, 1.0, 2.5, 3.5, 4.5, 5.5])
        self.assertListEqual(rebinned.counts.tolist(), [0, 20, 12, 3, 20, 12])
        exp = [0.9, 0.8, 0.75, 0.75, 0.8, 0.8]
        for i in range(6):
            self.assertAlmostEqual(rebinned.exposure[i], exp[i], places=2)

    def test_slice(self):
        # middle slice       
        bins2 = self.bins.slice(1.3, 2.7)
        self.assertTupleEqual(bins2.range, (1.0, 3.5))
        
        # slice below lower boundary
        bins2 = self.bins.slice(-1.0, 2.7)
        self.assertTupleEqual(bins2.range, (0.0, 3.5))

        # slice above upper boundary
        bins2 = self.bins.slice(1.3, 7.0)
        self.assertTupleEqual(bins2.range, (1.0, 6.5))
        
        # slice covering full range
        bins2 = self.bins.slice(-1.0, 7.0)
        self.assertTupleEqual(bins2.range, (0.0, 6.5))

        # slice one bin
        bins2 = self.bins.slice(1.9, 1.9)
        self.assertTupleEqual(bins2.range, (1.0, 2.0))

        # slice fully outside range
        bins2 = self.bins.slice(-2.0, -1.0)
        self.assertIsNone(bins2.range)
    
    def test_merge(self):
        
        counts = [5, 7, 8]
        exposure = [0.9, 0.9, 0.9]
        
        # merge at high end
        low = [6.5, 7.5, 8.5]
        high = [7.5, 8.5, 9.5]
        bins2 = ExposureBins(counts, low, high, exposure)
        bins_merged = ExposureBins.merge([self.bins, bins2])
        self.assertListEqual(bins_merged.hi_edges.tolist(), [1.0, 2.0, 3.5, 4.5,
                                                             5.5, 6.5, 7.5, 8.5,
                                                             9.5])
        self.assertListEqual(bins_merged.lo_edges.tolist(), [0.0, 1.0, 2.5, 3.5,
                                                             4.5, 5.5, 6.5, 7.5,
                                                             8.5])

        
        # flip order
        bins_merged = ExposureBins.merge([bins2, self.bins])
        self.assertListEqual(bins_merged.hi_edges.tolist(), [1.0, 2.0, 3.5, 4.5,
                                                             5.5, 6.5, 7.5, 8.5,
                                                             9.5])
        self.assertListEqual(bins_merged.lo_edges.tolist(), [0.0, 1.0, 2.5, 3.5,
                                                             4.5, 5.5, 6.5, 7.5,
                                                             8.5])
        
        # merge at low end
        low = [-3.0, -2.0, -1.0]
        high = [-2.0, -1.0, 0.0]
        bins2 = ExposureBins(counts, low, high, exposure)
        bins_merged = ExposureBins.merge([self.bins, bins2])
        self.assertListEqual(bins_merged.hi_edges.tolist(), [-2.0, -1.0, 0.0, 
                                                             1.0, 2.0, 3.5, 4.5,
                                                             5.5, 6.5])
        self.assertListEqual(bins_merged.lo_edges.tolist(), [-3.0, -2.0, -1.0, 
                                                             0.0, 1.0, 2.5, 3.5,
                                                             4.5, 5.5])
        
        # overlapping merge (not allowed)
        low = [-1.5, -0.5, 0.5]
        high = [-0.5, 0.5, 1.5]
        bins2 = ExposureBins(counts, low, high, exposure)
        with self.assertRaises(ValueError):
            bins_merged = ExposureBins.merge([self.bins, bins2])
        with self.assertRaises(ValueError):
            bins_merged = ExposureBins.merge([bins2, self.bins])

    def test_sum(self):
        
        # same exposure
        bins2 = ExposureBins(self.bins.counts, self.bins.lo_edges, 
                             self.bins.hi_edges, self.bins.exposure)
        bins_summed = ExposureBins.sum([self.bins, bins2])
        self.assertListEqual(bins_summed.counts.tolist(), [0, 40, 24, 6, 40, 24])
        self.assertListEqual(bins_summed.exposure.tolist(), [0.9, 0.8, 0.75, 
                                                             0.75, 0.8, 0.8])

        # different exposure
        exposure = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
        bins2 = ExposureBins(self.bins.counts, self.bins.lo_edges, 
                             self.bins.hi_edges, exposure)
        bins_summed = ExposureBins.sum([self.bins, bins2])
        self.assertListEqual(bins_summed.counts.tolist(), [0, 40, 24, 6, 40, 24])
        self.assertListEqual(bins_summed.exposure.tolist(), 
                             [0.95, 0.9, 0.875, 0.875, 0.9, 0.9])
        
        # wrong number of bins
        bins2 = ExposureBins(self.bins.counts[1:], self.bins.lo_edges[1:],
                             self.bins.hi_edges[1:], self.bins.exposure[1:])
        with self.assertRaises(ValueError):
            bins_summed = ExposureBins.sum([self.bins, bins2])

        # non-matching bin edges
        bins2 = ExposureBins(self.bins.counts, self.bins.lo_edges+0.1,
                             self.bins.hi_edges+0.1, self.bins.exposure)
        with self.assertRaises(ValueError):
            bins_summed = ExposureBins.sum([self.bins, bins2])

    def test_init_errors(self):
        with self.assertRaises(TypeError):
            ExposureBins(self.bins.counts, self.bins.lo_edges, 
                         self.bins.hi_edges, 'a')

        with self.assertRaises(ValueError):
            ExposureBins(self.bins.counts, self.bins.lo_edges, 
                         self.bins.hi_edges, self.bins.exposure[1:])
        
        with self.assertRaises(ValueError):
            ExposureBins(self.bins.counts, self.bins.lo_edges, 
                         self.bins.hi_edges)

        with self.assertRaises(ValueError):
            ExposureBins(self.bins.counts, exposure=self.bins.exposure)

    def test_repr(self):
        repr = '<ExposureBins: 6 bins;\n range (np.float64(0.0), np.float64(6.5));\n 1 contiguous segments>'
        assert self.bins.__repr__() == repr


class TestExposureBinsWithCountUncerts(unittest.TestCase):
    
    def setUp(self):
        counts = [0, 20, 12, 3, 20, 12]
        count_uncerts = [0, 2, 1, 0, 2, 1]
        exposure = [0.9, 0.8, 0.75, 0.75, 0.8, 0.8]
        low = [0.0, 1.0, 2.5, 3.5, 4.5, 5.5]
        high = [1.0, 2.0, 3.5, 4.5, 5.5, 6.5]
        self.bins = ExposureBins(counts, low, high, exposure,
                                 count_uncerts=count_uncerts)

    def test_exposure(self):
        self.assertListEqual(self.bins.exposure.tolist(), 
                             [0.9, 0.8, 0.75, 0.75, 0.8, 0.8])
    
    def test_rates(self):
        self.assertListEqual(self.bins.rates.tolist(), 
                             [0.0, 25.0, 16.0, 4.0, 25.0, 15.0])

    def test_rate_uncertainty(self):
        uncert = self.bins.rate_uncertainty.tolist()
        test = [0.0, 2.50, 1.33, 0.0, 2.50, 1.25]
        for i in range(4):
            self.assertAlmostEqual(uncert[i], test[i], places=2)
    
    def test_contiguous_bins(self):
        cont_bins = self.bins.contiguous_bins()
        self.assertEqual(len(cont_bins), 2)
        self.assertTupleEqual(cont_bins[0].range, (0.0, 2.0))
        assert cont_bins[0].count_uncertainty.tolist() == [0, 2]
        self.assertTupleEqual(cont_bins[1].range, (2.5, 6.5))
        assert cont_bins[1].count_uncertainty.tolist() == [1, 0, 2, 1]
        
        self.assertEqual(len(cont_bins[0].contiguous_bins()), 1)
    
    def test_rebin(self):

        # rebin full range
        rebinned = self.bins.rebin(combine_by_factor, 2)
        self.assertEqual(rebinned.size, 3)
        self.assertListEqual(rebinned.hi_edges.tolist(), [2.0, 4.5, 6.5])
        self.assertListEqual(rebinned.lo_edges.tolist(), [0.0, 2.5, 4.5])
        self.assertListEqual(rebinned.counts.tolist(), [20, 15, 32])
        self.assertListEqual(rebinned.count_uncertainty.tolist(), [2, 1, np.sqrt(5)])
        
        exp = [1.7, 1.5, 1.6]
        for i in range(3):
            self.assertAlmostEqual(rebinned.exposure[i], exp[i], places=2)
        
        # rebin from start through end of range        
        rebinned = self.bins.rebin(combine_by_factor, 2, start=2.7)
        self.assertEqual(rebinned.size, 4)
        self.assertListEqual(rebinned.hi_edges.tolist(), [1.0, 2.0, 4.5, 6.5])
        self.assertListEqual(rebinned.lo_edges.tolist(), [0.0, 1.0, 2.5, 4.5])
        self.assertListEqual(rebinned.counts.tolist(), [0, 20, 15, 32])
        self.assertListEqual(rebinned.count_uncertainty.tolist(), [0, 2, 1, np.sqrt(5)])
        exp = [0.9, 0.8, 1.5, 1.6]
        for i in range(4):
            self.assertAlmostEqual(rebinned.exposure[i], exp[i], places=2)

        # rebin from beginning of range through stop       
        rebinned = self.bins.rebin(combine_by_factor, 2, stop=1.7)
        self.assertEqual(rebinned.size, 5)
        self.assertListEqual(rebinned.hi_edges.tolist(), [2.0, 3.5, 4.5, 5.5, 6.5])
        self.assertListEqual(rebinned.lo_edges.tolist(), [0.0, 2.5, 3.5, 4.5, 5.5])
        self.assertListEqual(rebinned.counts.tolist(), [20, 12, 3, 20, 12])
        self.assertListEqual(rebinned.count_uncertainty.tolist(), [2, 1, 0, 2, 1])
        exp = [1.7, 0.75, 0.75, 0.8, 0.8]
        for i in range(5):
            self.assertAlmostEqual(rebinned.exposure[i], exp[i], places=2)

        # rebin middle      
        rebinned = self.bins.rebin(combine_by_factor, 2, start=0.5, stop=3.7)
        self.assertEqual(rebinned.size, 4)
        self.assertListEqual(rebinned.hi_edges.tolist(), [2.0, 4.5, 5.5, 6.5])
        self.assertListEqual(rebinned.lo_edges.tolist(), [0.0, 2.5, 4.5, 5.5])
        self.assertListEqual(rebinned.counts.tolist(), [20, 15, 20, 12])
        self.assertListEqual(rebinned.count_uncertainty.tolist(), [2, 1, 2, 1])
        exp = [1.7, 1.5, 0.8, 0.8]
        for i in range(4):
            self.assertAlmostEqual(rebinned.exposure[i], exp[i], places=2)

        # rebin outside range
        rebinned = self.bins.rebin(combine_by_factor, 2, start=7.0, stop=10.)
        self.assertEqual(rebinned.size, 6)
        self.assertListEqual(rebinned.hi_edges.tolist(), [1.0, 2.0, 3.5, 4.5, 5.5, 6.5])
        self.assertListEqual(rebinned.lo_edges.tolist(), [0.0, 1.0, 2.5, 3.5, 4.5, 5.5])
        self.assertListEqual(rebinned.counts.tolist(), [0, 20, 12, 3, 20, 12])
        self.assertListEqual(rebinned.count_uncertainty.tolist(), [0, 2, 1, 0, 2, 1])
        exp = [0.9, 0.8, 0.75, 0.75, 0.8, 0.8]
        for i in range(6):
            self.assertAlmostEqual(rebinned.exposure[i], exp[i], places=2)

    def test_slice(self):
        # middle slice       
        bins2 = self.bins.slice(1.3, 2.7)
        self.assertTupleEqual(bins2.range, (1.0, 3.5))
        assert bins2.count_uncertainty.tolist() == [2, 1]
        
        # slice below lower boundary
        bins2 = self.bins.slice(-1.0, 2.7)
        self.assertTupleEqual(bins2.range, (0.0, 3.5))
        assert bins2.count_uncertainty.tolist() == [0, 2, 1]

        # slice above upper boundary
        bins2 = self.bins.slice(1.3, 7.0)
        self.assertTupleEqual(bins2.range, (1.0, 6.5))
        assert bins2.count_uncertainty.tolist() == [2, 1, 0, 2, 1]
        
        # slice covering full range
        bins2 = self.bins.slice(-1.0, 7.0)
        self.assertTupleEqual(bins2.range, (0.0, 6.5))
        assert bins2.count_uncertainty.tolist() == [0, 2, 1, 0, 2, 1]

        # slice one bin
        bins2 = self.bins.slice(1.9, 1.9)
        self.assertTupleEqual(bins2.range, (1.0, 2.0))
        assert bins2.count_uncertainty.tolist() == [2]

        # slice fully outside range
        bins2 = self.bins.slice(-2.0, -1.0)
        self.assertIsNone(bins2.range)
    
    def test_merge(self):
        
        counts = [5, 7, 8]
        exposure = [0.9, 0.9, 0.9]
        
        # merge at high end
        low = [6.5, 7.5, 8.5]
        high = [7.5, 8.5, 9.5]
        bins2 = ExposureBins(counts, low, high, exposure)
        bins_merged = ExposureBins.merge([self.bins, bins2])
        self.assertListEqual(bins_merged.hi_edges.tolist(), [1.0, 2.0, 3.5, 4.5,
                                                             5.5, 6.5, 7.5, 8.5,
                                                             9.5])
        self.assertListEqual(bins_merged.lo_edges.tolist(), [0.0, 1.0, 2.5, 3.5,
                                                             4.5, 5.5, 6.5, 7.5,
                                                             8.5])
        assert bins_merged.count_uncertainty.tolist() == [0, 2, 1, 0, 2, 1] \
                                                      + np.sqrt(counts).tolist()

        
        # flip order
        bins_merged = ExposureBins.merge([bins2, self.bins])
        self.assertListEqual(bins_merged.hi_edges.tolist(), [1.0, 2.0, 3.5, 4.5,
                                                             5.5, 6.5, 7.5, 8.5,
                                                             9.5])
        self.assertListEqual(bins_merged.lo_edges.tolist(), [0.0, 1.0, 2.5, 3.5,
                                                             4.5, 5.5, 6.5, 7.5,
                                                             8.5])
        assert bins_merged.count_uncertainty.tolist() == [0, 2, 1, 0, 2, 1] \
                                                      + np.sqrt(counts).tolist()
        
        # merge at low end
        low = [-3.0, -2.0, -1.0]
        high = [-2.0, -1.0, 0.0]
        bins2 = ExposureBins(counts, low, high, exposure)
        bins_merged = ExposureBins.merge([self.bins, bins2])
        self.assertListEqual(bins_merged.hi_edges.tolist(), [-2.0, -1.0, 0.0, 
                                                             1.0, 2.0, 3.5, 4.5,
                                                             5.5, 6.5])
        self.assertListEqual(bins_merged.lo_edges.tolist(), [-3.0, -2.0, -1.0, 
                                                             0.0, 1.0, 2.5, 3.5,
                                                             4.5, 5.5])
        assert bins_merged.count_uncertainty.tolist() == np.sqrt(counts).tolist() \
                                                         + [0, 2, 1, 0, 2, 1]
        
        # overlapping merge (not allowed)
        low = [-1.5, -0.5, 0.5]
        high = [-0.5, 0.5, 1.5]
        bins2 = ExposureBins(counts, low, high, exposure)
        with self.assertRaises(ValueError):
            bins_merged = ExposureBins.merge([self.bins, bins2])
        with self.assertRaises(ValueError):
            bins_merged = ExposureBins.merge([bins2, self.bins])

    def test_sum(self):
        
        # same exposure
        bins2 = ExposureBins(self.bins.counts, self.bins.lo_edges, 
                             self.bins.hi_edges, self.bins.exposure, 
                             count_uncerts=self.bins.count_uncertainty)
        bins_summed = ExposureBins.sum([self.bins, bins2])
        self.assertListEqual(bins_summed.counts.tolist(), [0, 40, 24, 6, 40, 24])
        self.assertListEqual(bins_summed.exposure.tolist(), [0.9, 0.8, 0.75, 
                                                             0.75, 0.8, 0.8])
        assert np.round(bins_summed.count_uncertainty, 2).tolist() == \
               [0.0, 2.83, 1.41, 0.0, 2.83, 1.41]

        # different exposure
        exposure = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
        bins2 = ExposureBins(self.bins.counts, self.bins.lo_edges, 
                             self.bins.hi_edges, exposure,
                             count_uncerts=self.bins.count_uncertainty)
        bins_summed = ExposureBins.sum([self.bins, bins2])
        self.assertListEqual(bins_summed.counts.tolist(), [0, 40, 24, 6, 40, 24])
        self.assertListEqual(bins_summed.exposure.tolist(), 
                             [0.95, 0.9, 0.875, 0.875, 0.9, 0.9])
        assert np.round(bins_summed.count_uncertainty, 2).tolist() == \
               [0.0, 2.83, 1.41, 0.0, 2.83, 1.41]
        
        # wrong number of bins
        bins2 = ExposureBins(self.bins.counts[1:], self.bins.lo_edges[1:],
                             self.bins.hi_edges[1:], self.bins.exposure[1:])
        with self.assertRaises(ValueError):
            bins_summed = ExposureBins.sum([self.bins, bins2])

        # non-matching bin edges
        bins2 = ExposureBins(self.bins.counts, self.bins.lo_edges+0.1,
                             self.bins.hi_edges+0.1, self.bins.exposure)
        with self.assertRaises(ValueError):
            bins_summed = ExposureBins.sum([self.bins, bins2])

    def test_init_errors(self):
        with self.assertRaises(TypeError):
            ExposureBins(self.bins.counts, self.bins.lo_edges, 
                         self.bins.hi_edges, 'a')

        with self.assertRaises(ValueError):
            ExposureBins(self.bins.counts, self.bins.lo_edges, 
                         self.bins.hi_edges, self.bins.exposure[1:])


class TestChannelBins(unittest.TestCase):
    
    def setUp(self):
        counts = [20, 50, 17, 3, 0, 3]
        chan_lo = [0, 1, 3, 4, 5, 6]
        chan_hi = [0, 1, 3, 4, 5, 6]
        exposure = 10.0
        self.bins = ChannelBins(counts, chan_lo, chan_hi, exposure)
    
    def test_chan_nums(self):
        self.assertListEqual(self.bins.chan_nums.tolist(), [0, 1, 3, 4, 5, 6])
    
    def test_contiguous_bins(self):
        cont_bins = self.bins.contiguous_bins()
        self.assertEqual(len(cont_bins), 2)
        self.assertTupleEqual(cont_bins[0].range, (0, 1))
        self.assertTupleEqual(cont_bins[1].range, (3, 6))

        self.assertEqual(len(cont_bins[0].contiguous_bins()), 1)

    def test_rebin(self):
        
        # rebin full range
        rebinned = self.bins.rebin(combine_by_factor, 2)
        self.assertEqual(rebinned.size, 3)
        self.assertListEqual(rebinned.chan_nums.tolist(), [0, 3, 5])
        self.assertListEqual(rebinned.counts.tolist(), [70, 20, 3])
        assert rebinned.exposure == 10.0

        # rebin from channel 3 through end of range        
        rebinned = self.bins.rebin(combine_by_factor, 2, start=3)
        self.assertEqual(rebinned.size, 4)
        self.assertListEqual(rebinned.chan_nums.tolist(), [0, 1, 3, 5])
        self.assertListEqual(rebinned.counts.tolist(), [20, 50, 20, 3])
        assert rebinned.exposure ==  10.0
        
        # rebin from beginning of range through channel 4
        rebinned = self.bins.rebin(combine_by_factor, 2, stop=4)
        self.assertEqual(rebinned.size, 4)
        self.assertListEqual(rebinned.chan_nums.tolist(), [0, 3, 5, 6])
        self.assertListEqual(rebinned.counts.tolist(), [70, 20, 0, 3])
        assert rebinned.exposure == 10.0

        # rebin middle      
        rebinned = self.bins.rebin(combine_by_factor, 3, start=3, stop=5)
        self.assertEqual(rebinned.size, 4)
        self.assertListEqual(rebinned.chan_nums.tolist(), [0, 1, 3, 6])
        self.assertListEqual(rebinned.counts.tolist(), [20, 50, 20, 3])
        assert rebinned.exposure == 10.0

        # rebin outside range
        rebinned = self.bins.rebin(combine_by_factor, 2, start=7, stop=10)
        self.assertEqual(rebinned.size, 6)
        self.assertListEqual(rebinned.chan_nums.tolist(), [0, 1, 3, 4, 5, 6])
        self.assertListEqual(rebinned.counts.tolist(), [20, 50, 17, 3, 0, 3])
        assert rebinned.exposure == 10.0

    def test_range(self):
        self.assertTupleEqual(self.bins.range, (0, 6))

    def test_from_rates(self):
        bins = ChannelBins.from_rates(self.bins.rates, self.bins.rate_uncertainty,
                                       self.bins.chan_nums, self.bins.chan_nums, 
                                       self.bins.exposure)
        assert np.all(bins.counts == self.bins.counts)
        assert np.all(bins.count_uncertainty == self.bins.count_uncertainty)
        assert np.all(bins.chan_nums == self.bins.chan_nums)
        assert np.all(bins.exposure == self.bins.exposure)

    def test_slice(self):
        # middle slice       
        bins2 = self.bins.slice(3, 4)
        self.assertTupleEqual(bins2.range, (3, 4))
        
        # slice below lower boundary
        bins2 = self.bins.slice(-1, 3)
        self.assertTupleEqual(bins2.range, (0, 3))

        # slice above upper boundary
        bins2 = self.bins.slice(4, 7)
        self.assertTupleEqual(bins2.range, (4, 6))
        
        # slice covering full range
        bins2 = self.bins.slice(-1, 7)
        self.assertTupleEqual(bins2.range, (0, 6))

        # slice one bin
        bins2 = self.bins.slice(3, 3)
        self.assertTupleEqual(bins2.range, (3, 3))

        # slice fully outside range
        bins2 = self.bins.slice(-2, -1)
        assert bins2.range == (0, 0)

    def test_merge(self):
        
        counts = [5, 7, 8]
        exposure = [0.9, 0.9, 0.9]
        
        # merge at high end
        chan_nums = [7, 8, 9]
        bins2 = ChannelBins(counts, chan_nums, chan_nums, exposure)
        
        bins_merged = ChannelBins.merge([self.bins, bins2])
        self.assertListEqual(bins_merged.chan_nums.tolist(), [0, 1, 3, 4, 5, 6,
                                                              7, 8, 9])
        
        # flip order
        bins_merged = ChannelBins.merge([bins2, self.bins])
        self.assertListEqual(bins_merged.chan_nums.tolist(), [0, 1, 3, 4, 5, 6,
                                                              7, 8, 9])
        
        # merge at low end
        bins3 = ChannelBins([2,3,4], [4,5,6], [4,5,6], [0.8, 0.8, 0.8])

        bins_merged = ChannelBins.merge([bins2, bins3])
        self.assertListEqual(bins_merged.chan_nums.tolist(), [4, 5, 6, 7, 8, 9])
        
        # overlapping merge (not allowed)
        bins2 = ChannelBins(counts, [5,6,7], [5,6,7], exposure)
        with self.assertRaises(ValueError):
            bins_merged = ChannelBins.merge([self.bins, bins2])
        with self.assertRaises(ValueError):
            bins_merged = ChannelBins.merge([bins2, self.bins])

    def test_sum(self):
        
        # same exposure
        bins2 = ChannelBins(self.bins.counts, self.bins.chan_nums, 
                            self.bins.chan_nums, self.bins.exposure)
        bins_summed = ChannelBins.sum([self.bins, bins2])
        self.assertListEqual(bins_summed.counts.tolist(), [40, 100, 34, 6, 0, 6])
        assert bins_summed.exposure == 20.0
        
        # different exposure
        exposure = 1.0
        bins2 = ChannelBins(self.bins.counts, self.bins.chan_nums, 
                            self.bins.chan_nums, exposure)
        bins_summed = ChannelBins.sum([self.bins, bins2])
        self.assertListEqual(bins_summed.counts.tolist(), [40, 100, 34, 6, 0, 6])
        assert bins_summed.exposure == 11.0
        
        # wrong number of bins
        bins2 = ChannelBins(self.bins.counts[1:], self.bins.chan_nums[1:], 
                            self.bins.chan_nums[1:], self.bins.exposure)
        with self.assertRaises(ValueError):
            bins_summed = ChannelBins.sum([self.bins, bins2])

        # non-matching bin edges
        bins2 = ChannelBins(self.bins.counts, self.bins.chan_nums + 1, 
                            self.bins.chan_nums, self.bins.exposure)
        with self.assertRaises(ValueError):
            bins_summed = ChannelBins.sum([self.bins, bins2])
        
    def test_init_errors(self):
        with self.assertRaises(ValueError):
            ChannelBins(self.bins.counts, self.bins.chan_nums[1:], 
                        self.bins.chan_nums[1:], self.bins.exposure)

        with self.assertRaises(ValueError):
            ChannelBins(self.bins.counts, self.bins.chan_nums[0],
                        self.bins.chan_nums[0], self.bins.exposure)
    
    def test_with_uncerts(self):
        uncerts = [5, 4, 3, 2, 0, 1]
        bins = ChannelBins(self.bins.counts, self.bins.chan_nums, 
                           self.bins.chan_nums, self.bins.exposure, 
                           count_uncerts=uncerts)
        
        assert bins.count_uncertainty.tolist() == uncerts
        
        sliced = bins.slice(3, 4)
        assert sliced.count_uncertainty.tolist() == [3, 2]
        

class TestTimeBins(unittest.TestCase):
    
    def setUp(self):
        counts = [0, 20, 12, 3]
        exposure = [0.9, 0.8, 0.75, 0.75]
        low = [0.0, 1.0, 2.5, 3.5]
        high = [1.0, 2.0, 3.5, 4.5]
        self.bins = TimeBins(counts, low, high, exposure)
        
    def test_init(self):
        self.assertIsInstance(self.bins, TimeBins)

    def test_integrate(self):
        int_bin = self.bins.integrate()
        assert len(int_bin) == 1
        assert int_bin.counts == 35
        assert int_bin.lo_edges == 0.0
        assert int_bin.hi_edges == 4.5

    def test_from_rates(self):
        bins = TimeBins.from_rates(self.bins.rates, self.bins.rate_uncertainty,
                                   self.bins.lo_edges, self.bins.hi_edges,
                                   self.bins.exposure)
        assert np.all(bins.counts == self.bins.counts)
        assert np.all(bins.count_uncertainty == self.bins.count_uncertainty)
        assert np.all(bins.lo_edges == self.bins.lo_edges)
        assert np.all(bins.hi_edges == self.bins.hi_edges)
        assert np.all(bins.exposure == self.bins.exposure)
     
    def test_with_uncerts(self):
        uncerts = [0, 1, 2, 3]
        bins = TimeBins(self.bins.counts, self.bins.lo_edges, self.bins.hi_edges, 
                        self.bins.exposure, count_uncerts=uncerts)
        assert bins.count_uncertainty.tolist() == uncerts


class TestEnergyBins(unittest.TestCase):
    
    def setUp(self):
        counts = [20, 50, 17, 3, 0]
        low = [10., 50., 180., 320., 500.]    
        high = [50., 180., 320., 500., 1000.]
        exposure = 10.0
        self.bins = EnergyBins(counts, low, high, exposure)
    
    def test_centroids(self):
        vals = [22.36, 94.87, 240., 400., 707.11]
        centroids = self.bins.centroids
        for i in range(4):
            self.assertAlmostEqual(centroids[i], vals[i], places=2)

    def test_rates_per_kev(self):
        vals = [0.050, 0.038, 0.012, 0.002, 0.0]
        r = self.bins.rates_per_kev
        for i in range(4):
            self.assertAlmostEqual(r[i], vals[i], places=3)
    
    def test_rate_uncertainty_per_kev(self):
        vals = [0.0112, 0.0054, 0.0029, 0.0010, 0.0]
        u = self.bins.rate_uncertainty_per_kev
        for i in range(4):
            self.assertAlmostEqual(u[i], vals[i], places=3)

    def test_from_rates(self):
        bins = EnergyBins.from_rates(self.bins.rates, self.bins.rate_uncertainty,
                                     self.bins.lo_edges, self.bins.hi_edges,
                                     self.bins.exposure)
        assert np.all(bins.counts == self.bins.counts)
        assert np.all(bins.count_uncertainty == self.bins.count_uncertainty)
        assert np.all(bins.lo_edges == self.bins.lo_edges)
        assert np.all(bins.hi_edges == self.bins.hi_edges)
        assert np.all(bins.exposure == self.bins.exposure)
     
    def test_rebin(self):
        rebinned = self.bins.rebin(combine_by_factor, 2, stop=500.0)
        self.assertEqual(rebinned.size, 3)
        self.assertListEqual(rebinned.hi_edges.tolist(), [180., 500., 1000.])
        self.assertListEqual(rebinned.lo_edges.tolist(), [10., 180., 500.])
        self.assertListEqual(rebinned.counts.tolist(), [70, 20, 0])
        assert rebinned.exposure == 10.0

    def test_sum(self):
        # same exposure
        bins2 = EnergyBins(self.bins.counts, self.bins.lo_edges, 
                             self.bins.hi_edges, self.bins.exposure)
        bins_summed = EnergyBins.sum([self.bins, bins2])
        self.assertListEqual(bins_summed.counts.tolist(), [40, 100, 34, 6, 0])
        assert bins_summed.exposure ==  20.0
        
        # wrong number of bins
        bins2 = EnergyBins(self.bins.counts[1:], self.bins.lo_edges[1:],
                             self.bins.hi_edges[1:], self.bins.exposure)
        with self.assertRaises(ValueError):
            bins_summed = EnergyBins.sum([self.bins, bins2])

        # non-matching bin edges
        bins2 = EnergyBins(self.bins.counts, self.bins.lo_edges+0.1,
                             self.bins.hi_edges+0.1, self.bins.exposure)
        with self.assertRaises(ValueError):
            bins_summed = EnergyBins.sum([self.bins, bins2])

    def test_with_uncerts(self):
        uncerts = [4, 3, 2, 1, 0]
        bins = EnergyBins(self.bins.counts, self.bins.lo_edges, self.bins.hi_edges, 
                         self.bins.exposure, count_uncerts=uncerts)
        
        assert bins.count_uncertainty.tolist() == uncerts

        bins_summed = EnergyBins.sum([bins, bins])
        self.assertListEqual(bins_summed.counts.tolist(), [40, 100, 34, 6, 0])
        assert bins_summed.exposure.tolist() == 20.0
        
        test_uncerts = np.sqrt( 2.0 * (np.array(uncerts) ** 2) )
        assert np.all(bins_summed.count_uncertainty == test_uncerts)
        
        
class TestTimeEnergyBins(unittest.TestCase):
    
    def setUp(self):
        counts = [[50, 5, 10], [100, 10, 20], [10, 1, 2], [20, 2, 4]]
        tstart = [0.0, 1.0, 3.0, 4.0]
        tstop = [1.0, 2.0, 4.0, 5.0]
        exposure = [1] * 4
        emin = [10.0, 50.0, 300.0]
        emax = [50.0, 150., 500.0]
        self.bins = TimeEnergyBins(counts, tstart, tstop, exposure, emin, emax)
        
    def test_chan_widths(self):
        self.assertListEqual(self.bins.chan_widths.tolist(), [40., 100., 200.])
    
    def test_counts(self):
        self.assertListEqual(self.bins.counts[:,0].tolist(), [50, 100, 10, 20])
        self.assertListEqual(self.bins.counts[:,1].tolist(), [5, 10, 1, 2])
        self.assertListEqual(self.bins.counts[:,2].tolist(), [10, 20, 2, 4])
 
    def test_count_uncertainty(self):
        uncert = self.bins.count_uncertainty
        vals = [7.07, 10., 3.16, 4.47]
        for i in range(4):
            self.assertAlmostEqual(uncert[i,0], vals[i], 2)

        vals = [2.24, 3.16, 1.0, 1.41]
        for i in range(4):
            self.assertAlmostEqual(uncert[i,1], vals[i], 2)

        vals = [3.16, 4.47, 1.41, 2.]
        for i in range(4):
            self.assertAlmostEqual(uncert[i,2], vals[i], 2)

    def test_emax(self):
        self.assertListEqual(self.bins.emax.tolist(), [50., 150., 500.])
    
    def test_emin(self):
        self.assertListEqual(self.bins.emin.tolist(), [10., 50., 300.])

    def test_energy_axis(self):
        assert isinstance(self.bins.energy_axis, EnergyBinAxis)
  
    def test_energy_centroids(self):
        vals = [22.36, 86.60, 387.30]
        centroids = self.bins.energy_centroids
        for i in range(3):
            self.assertAlmostEqual(centroids[i], vals[i], places=2)
    
    def test_energy_range(self):
        self.assertTupleEqual(self.bins.energy_range, (10.0, 500.0))

    def test_exposure(self):
        self.assertListEqual(self.bins.exposure.tolist(), [1.0]*4)

    def test_num_chans(self):
        self.assertEqual(self.bins.num_chans, 3)

    def test_num_times(self):
        self.assertEqual(self.bins.num_times, 4)

    def test_quality(self):
        assert self.bins.quality.tolist() == [0]*4

    def test_rates(self):
        self.assertListEqual(self.bins.rates[:,0].tolist(), [50., 100., 10., 20.])
        self.assertListEqual(self.bins.rates[:,1].tolist(), [5., 10., 1., 2.])
        self.assertListEqual(self.bins.rates[:,2].tolist(), [10., 20., 2., 4.])

    def test_rates_per_kev(self):
        r = self.bins.rates_per_kev
        vals = [1.25, 2.5, 0.25, 0.5]
        for i in range(4):
            self.assertAlmostEqual(r[i,0], vals[i], places=2)
        vals = [0.05, 0.1, 0.01, 0.02]
        for i in range(4):
            self.assertAlmostEqual(r[i,1], vals[i], places=2)
        vals = [0.05, 0.1, 0.01, 0.02]
        for i in range(4):
            self.assertAlmostEqual(r[i,2], vals[i], places=2)
        
    def test_rate_uncertainty(self):
        uncert = self.bins.rate_uncertainty
        vals = [7.07, 10., 3.16, 4.47]
        for i in range(4):
            self.assertAlmostEqual(uncert[i,0], vals[i], 2)

        vals = [2.24, 3.16, 1.0, 1.41]
        for i in range(4):
            self.assertAlmostEqual(uncert[i,1], vals[i], 2)

        vals = [3.16, 4.47, 1.41, 2.]
        for i in range(4):
            self.assertAlmostEqual(uncert[i,2], vals[i], 2)

    def test_rate_uncertainty_per_kev(self):
        uncert = self.bins.rate_uncertainty_per_kev
        vals = [0.177, 0.25, 0.079, 0.112] 
        for i in range(4):
            self.assertAlmostEqual(uncert[i,0], vals[i], 3)

        vals = [0.022, 0.032, 0.01, 0.014] 
        for i in range(4):
            self.assertAlmostEqual(uncert[i,1], vals[i], 3)

        vals = [0.016, 0.022, 0.007, 0.01] 
        for i in range(4):
            self.assertAlmostEqual(uncert[i,2], vals[i], 3)

    def test_size(self):
        self.assertTupleEqual(self.bins.size, (4, 3))
    
    def test_time_axis(self):
        assert isinstance(self.bins.time_axis, TimeBinAxis)
    
    def test_time_centroids(self):
        self.assertListEqual(self.bins.time_centroids.tolist(), 
                             [0.5, 1.5, 3.5, 4.5])

    def test_time_range(self):
        self.assertTupleEqual(self.bins.time_range, (0.0, 5.0))
    
    def test_time_widths(self):
        self.assertListEqual(self.bins.time_widths.tolist(), [1.0]*4)
    
    def test_tstart(self):
        self.assertListEqual(self.bins.tstart.tolist(), [0.0, 1.0, 3.0, 4.0])

    def test_tstop(self):
        self.assertListEqual(self.bins.tstop.tolist(), [1.0, 2.0, 4.0, 5.0])

    def test_contiguous_energy_bins(self):
        #cont_bins = self.bins.contiguous_bins()
        cont_bins = self.bins.contiguous_energy_bins()
        self.assertEqual(len(cont_bins), 2)
        self.assertTupleEqual(cont_bins[0].energy_range, (10., 150.))
        self.assertTupleEqual(cont_bins[1].energy_range, (300., 500.))
        
        self.assertEqual(len(cont_bins[0].contiguous_energy_bins()), 1)

    def test_contiguous_time_bins(self):
        cont_bins = self.bins.contiguous_time_bins()
        self.assertEqual(len(cont_bins), 2)
        self.assertTupleEqual(cont_bins[0].time_range, (0., 2.))
        self.assertTupleEqual(cont_bins[1].time_range, (3., 5.))
        
        self.assertEqual(len(cont_bins[0].contiguous_time_bins()), 1)
    
    def test_get_exposure(self):
        # full range
        self.assertEqual(self.bins.get_exposure(), 4.0)
        
        # one time range
        self.assertEqual(self.bins.get_exposure(time_ranges=(2.0, 4.0)), 2.0)
        
        # two time ranges
        self.assertEqual(self.bins.get_exposure(time_ranges=[(0.0, 1.0), 
                                                             (3.0, 4.0)]), 2.0)

        # offset edges, no scaling
        self.assertEqual(self.bins.get_exposure(time_ranges=(2.5, 4.0)), 2.0)

        # offset edges, with scaling
        self.assertEqual(self.bins.get_exposure(time_ranges=(2.5, 4.0), 
                                                scale=True), 1.5)

    def test_integrate_energy(self):
        # full range
        bins = self.bins.integrate_energy()
        self.assertIsInstance(bins, TimeBins)
        self.assertListEqual(bins.counts.tolist(), [65, 130, 13, 26])
        self.assertListEqual(bins.exposure.tolist(), [1.0]*4)
        self.assertListEqual(bins.lo_edges.tolist(), [0.0, 1.0, 3.0, 4.0])
        self.assertListEqual(bins.hi_edges.tolist(), [1.0, 2.0, 4.0, 5.0])

        # set emin
        bins = self.bins.integrate_energy(emin=100.0)
        self.assertListEqual(bins.counts.tolist(), [15, 30, 3, 6])
        self.assertListEqual(bins.exposure.tolist(), [1.0]*4)
        self.assertListEqual(bins.lo_edges.tolist(), [0.0, 1.0, 3.0, 4.0])
        self.assertListEqual(bins.hi_edges.tolist(), [1.0, 2.0, 4.0, 5.0])

        # set emax
        bins = self.bins.integrate_energy(emax=100.0)
        self.assertListEqual(bins.counts.tolist(), [55, 110, 11, 22])
        self.assertListEqual(bins.exposure.tolist(), [1.0]*4)
        self.assertListEqual(bins.lo_edges.tolist(), [0.0, 1.0, 3.0, 4.0])
        self.assertListEqual(bins.hi_edges.tolist(), [1.0, 2.0, 4.0, 5.0])

        # set both emin and emax
        bins = self.bins.integrate_energy(emin=75., emax=125.)
        self.assertListEqual(bins.counts.tolist(), [5, 10, 1, 2])
        self.assertListEqual(bins.exposure.tolist(), [1.0]*4)
        self.assertListEqual(bins.lo_edges.tolist(), [0.0, 1.0, 3.0, 4.0])
        self.assertListEqual(bins.hi_edges.tolist(), [1.0, 2.0, 4.0, 5.0])

    def test_integrate_time(self):
        # full range
        bins = self.bins.integrate_time()
        self.assertIsInstance(bins, EnergyBins)
        self.assertListEqual(bins.counts.tolist(), [180, 18, 36])
        self.assertListEqual(bins.exposure.tolist(), [4.0]*3)
        self.assertListEqual(bins.lo_edges.tolist(), [10., 50., 300.])
        self.assertListEqual(bins.hi_edges.tolist(), [50., 150., 500.])

        # set tstart
        bins = self.bins.integrate_time(tstart=1.5)
        self.assertListEqual(bins.counts.tolist(), [130, 13, 26])
        self.assertListEqual(bins.exposure.tolist(), [3.0]*3)
        self.assertListEqual(bins.lo_edges.tolist(), [10., 50., 300.])
        self.assertListEqual(bins.hi_edges.tolist(), [50., 150., 500.])

        # set tstop
        bins = self.bins.integrate_time(tstop=3.5)
        self.assertListEqual(bins.counts.tolist(), [160, 16, 32])
        self.assertListEqual(bins.exposure.tolist(), [3.0]*3)
        self.assertListEqual(bins.lo_edges.tolist(), [10., 50., 300.])
        self.assertListEqual(bins.hi_edges.tolist(), [50., 150., 500.])

        # set both tstart amd tstop
        bins = self.bins.integrate_time(tstart=1.5, tstop=3.5)
        self.assertListEqual(bins.counts.tolist(), [110, 11, 22])
        self.assertListEqual(bins.exposure.tolist(), [2.0]*3)
        self.assertListEqual(bins.lo_edges.tolist(), [10., 50., 300.])
        self.assertListEqual(bins.hi_edges.tolist(), [50., 150., 500.])

    def test_rebin_energy(self):
        
        # rebin full range
        rebinned = self.bins.rebin_energy(combine_by_factor, 2)
        self.assertEqual(rebinned.num_chans, 1)
        self.assertListEqual(rebinned.emax.tolist(), [150.])
        self.assertListEqual(rebinned.emin.tolist(), [10.])
        counts = rebinned.counts.tolist()
        vals = [55, 110, 11, 22]
        for i in range(4):
            self.assertEqual(counts[i][0], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [1.0]*4)
        
        # rebin from emin through end of range        
        rebinned = self.bins.rebin_energy(combine_by_factor, 2, emin=20.)
        self.assertEqual(rebinned.num_chans, 1)
        self.assertListEqual(rebinned.emax.tolist(), [150.])
        self.assertListEqual(rebinned.emin.tolist(), [10.])
        counts = rebinned.counts.tolist()
        vals = [55, 110, 11, 22]
        for i in range(4):
            self.assertEqual(counts[i][0], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [1.0]*4)
        
        # rebin from beginning of range through emax       
        rebinned = self.bins.rebin_energy(combine_by_factor, 2, emax=350.0)
        self.assertEqual(rebinned.num_chans, 1)
        self.assertListEqual(rebinned.emax.tolist(), [150.])
        self.assertListEqual(rebinned.emin.tolist(), [10.])
        counts = rebinned.counts.tolist()
        vals = [55, 110, 11, 22]
        for i in range(4):
            self.assertEqual(counts[i][0], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [1.0]*4)
        
        # rebin middle      
        rebinned = self.bins.rebin_energy(combine_by_factor, 2, emin=20.0, 
                                          emax=125.0)
        self.assertEqual(rebinned.num_chans, 2)
        self.assertListEqual(rebinned.emax.tolist(), [150., 500.])
        self.assertListEqual(rebinned.emin.tolist(), [10., 300.])
        counts = rebinned.counts.tolist()
        vals = [[55, 10], [110, 20], [11, 2], [22, 4]]
        for i in range(4):
            self.assertListEqual(counts[i], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [1.0]*4)
 
        # rebin outside range
        rebinned = self.bins.rebin_energy(combine_by_factor, 2, emin=1000.0, 
                                   emax=2000.)
        self.assertEqual(rebinned.num_chans, 3)
        self.assertListEqual(rebinned.emax.tolist(), [50.0, 150., 500.0])
        self.assertListEqual(rebinned.emin.tolist(), [10.0, 50.0, 300.0])
        counts = rebinned.counts.tolist()
        vals = [[50, 5, 10], [100, 10, 20], [10, 1, 2], [20, 2, 4]]
        for i in range(4):
            self.assertListEqual(counts[i], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [1.0]*4)
   
    def test_rebin_time(self):
        # rebin full range
        rebinned = self.bins.rebin_time(combine_by_factor, 2)
        self.assertEqual(rebinned.num_times, 2)
        self.assertListEqual(rebinned.tstart.tolist(), [0.0, 3.0])
        self.assertListEqual(rebinned.tstop.tolist(), [2.0, 5.0])
        counts = rebinned.counts.tolist()
        vals = [[150, 15, 30], [30, 3, 6]]
        for i in range(2):
            self.assertListEqual(counts[i], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [2.0, 2.0])
        
        # rebin from emin through end of range        
        rebinned = self.bins.rebin_time(combine_by_factor, 2, tstart=0.5)
        self.assertEqual(rebinned.num_times, 2)
        self.assertListEqual(rebinned.tstart.tolist(), [0.0, 3.0])
        self.assertListEqual(rebinned.tstop.tolist(), [2.0, 5.0])
        counts = rebinned.counts.tolist()
        vals = [[150, 15, 30], [30, 3, 6]]
        for i in range(2):
             self.assertListEqual(counts[i], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [2.0, 2.0])
        
        # rebin from beginning of range through emax       
        rebinned = self.bins.rebin_time(combine_by_factor, 2, tstop=4.5)
        self.assertEqual(rebinned.num_times, 2)
        self.assertListEqual(rebinned.tstart.tolist(), [0.0, 3.0])
        self.assertListEqual(rebinned.tstop.tolist(), [2.0, 5.0])
        counts = rebinned.counts.tolist()
        vals = [[150, 15, 30], [30, 3, 6]]
        for i in range(2):
             self.assertListEqual(counts[i], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [2.0, 2.0])
        
        # rebin middle      
        rebinned = self.bins.rebin_time(combine_by_factor, 2, tstart=0.5, 
                                          tstop=1.5)
        self.assertEqual(rebinned.num_times, 3)
        self.assertListEqual(rebinned.tstart.tolist(), [0.0, 3.0, 4.0])
        self.assertListEqual(rebinned.tstop.tolist(), [2.0, 4.0, 5.0])
        counts = rebinned.counts.tolist()
        vals = [[150, 15, 30], [10, 1, 2], [20, 2, 4]]
        for i in range(3):
            self.assertListEqual(counts[i], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [2.0, 1.0, 1.0])

 
        # rebin outside range
        rebinned = self.bins.rebin_time(combine_by_factor, 2, tstart=10.0, 
                                        tstop=20.0)
        self.assertEqual(rebinned.num_times, 4)
        self.assertListEqual(rebinned.tstart.tolist(), [0.0, 1.0, 3.0, 4.0])
        self.assertListEqual(rebinned.tstop.tolist(), [1.0, 2.0, 4.0, 5.0])
        counts = rebinned.counts.tolist()
        vals = [[50, 5, 10], [100, 10, 20], [10, 1, 2], [20, 2, 4]]
        for i in range(4):
            self.assertListEqual(counts[i], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [1.0]*4)
    
    def test_slice_energy(self):
        # middle slice       
        bins2 = self.bins.slice_energy(20.0, 125.0)
        self.assertTupleEqual(bins2.energy_range, (10.0, 150.0))
        
        # slice below lower boundary
        bins2 = self.bins.slice_energy(1.0, 125.0)
        self.assertTupleEqual(bins2.energy_range, (10.0, 150.0))

        # slice above upper boundary
        bins2 = self.bins.slice_energy(125.0, 1000.0)
        self.assertTupleEqual(bins2.energy_range, (50.0, 500.0))
        
        # slice covering full range
        bins2 = self.bins.slice_energy(1.0, 1000.0)
        self.assertTupleEqual(bins2.energy_range, (10.0, 500.0))

        # slice one bin
        bins2 = self.bins.slice_energy(70.0, 70.0)
        self.assertTupleEqual(bins2.energy_range, (50.0, 150.0))

        # slice fully outside range
        bins2 = self.bins.slice_energy(1000.0, 2000.0)
        self.assertIsNone(bins2.energy_range)

    def test_slice_time(self):
        # middle slice       
        bins2 = self.bins.slice_time(1.5, 3.5)
        self.assertTupleEqual(bins2.time_range, (1.0, 4.0))
        
        # slice below lower boundary
        bins2 = self.bins.slice_time(-1.0, 3.5)
        self.assertTupleEqual(bins2.time_range, (0.0, 4.0))

        # slice above upper boundary
        bins2 = self.bins.slice_time(1.5, 10.0)
        self.assertTupleEqual(bins2.time_range, (1.0, 5.0))
        
        # slice covering full range
        bins2 = self.bins.slice_time(-1.0, 10.0)
        self.assertTupleEqual(bins2.time_range, (0.0, 5.0))

        # slice one bin
        bins2 = self.bins.slice_time(1.5, 1.5)
        self.assertTupleEqual(bins2.time_range, (1.0, 2.0))

        # slice fully outside range
        bins2 = self.bins.slice_time(10.0, 20.0)
        self.assertIsNone(bins2.time_range)

    def test_from_rates(self):
        bins = TimeEnergyBins.from_rates(self.bins.rates, 
                                         self.bins.rate_uncertainty,
                                         self.bins.tstart, self.bins.tstop, 
                                         self.bins.exposure, 
                                         self.bins.emin, self.bins.emax)

        assert np.all(bins.counts == self.bins.counts)
        assert np.all(bins.count_uncertainty == self.bins.count_uncertainty)
        assert np.all(bins.tstart == self.bins.tstart)
        assert np.all(bins.tstop == self.bins.tstop)
        assert np.all(bins.exposure == self.bins.exposure)
        assert np.all(bins.emin == self.bins.emin)
        assert np.all(bins.emin == self.bins.emin)
        
        with self.assertRaises(ValueError):
            TimeEnergyBins.from_rates(self.bins.rates, 
                                      self.bins.rate_uncertainty,
                                      exposure=self.bins.exposure)

    def test_merge_energy(self):
        
        counts = [[10, 20], [10, 20], [10, 20], [10, 20]]        
        # merge at high end
        emin = [500.0, 1000.0]
        emax = [1000.0, 2000.0]
        bins2 = TimeEnergyBins(counts, self.bins.tstart, self.bins.tstop, 
                               self.bins.exposure, emin, emax)
        bins_merged = TimeEnergyBins.merge_energy([self.bins, bins2])
        self.assertListEqual(bins_merged.emax.tolist(), [50., 150., 500., 1000.,
                                                         2000.])
        self.assertListEqual(bins_merged.emin.tolist(), [10., 50., 300., 500.,
                                                         1000.])
        
        # flip order
        bins_merged = TimeEnergyBins.merge_energy([bins2, self.bins])
        self.assertListEqual(bins_merged.emax.tolist(), [50., 150., 500., 1000.,
                                                         2000.])
        self.assertListEqual(bins_merged.emin.tolist(), [10., 50., 300., 500.,
                                                         1000.])
        # merge at low end
        emin = [1.0, 3.0]
        emax = [3.0, 10.0]
        bins2 = TimeEnergyBins(counts, self.bins.tstart, self.bins.tstop, 
                               self.bins.exposure, emin, emax)
        bins_merged = TimeEnergyBins.merge_energy([self.bins, bins2])
        self.assertListEqual(bins_merged.emax.tolist(),[3., 10., 50., 150., 500.,])
        self.assertListEqual(bins_merged.emin.tolist(), [1., 3., 10., 50., 300.])
                
        # overlapping merge (not allowed)
        emin = [200.0, 700.0]
        emax = [700.0, 1500.0]
        bins2 = TimeEnergyBins(counts, self.bins.tstart, self.bins.tstop, 
                               self.bins.exposure, emin, emax)
        with self.assertRaises(ValueError):
            bins_merged = TimeEnergyBins.merge_energy([self.bins, bins2])
        with self.assertRaises(ValueError):
            bins_merged = TimeEnergyBins.merge_energy([bins2, self.bins])

        # non_matching edges on merge
        bins2 = TimeEnergyBins(counts, self.bins.tstart-0.5, 
                               self.bins.tstop-0.5, self.bins.exposure, emin, 
                               emax)
        with self.assertRaises(ValueError):
            TimeEnergyBins.merge_energy([self.bins, bins2])

    def test_merge_time(self):
        
        counts = [[10, 20, 30], [10, 20, 30]] 
        exposure = [1.0, 1.0]       
        # merge at high end
        tstart = [5.0, 6.0]
        tstop = [6.0, 7.0]
        bins2 = TimeEnergyBins(counts, tstart, tstop, exposure, 
                               self.bins.emin, self.bins.emax)
        bins_merged = TimeEnergyBins.merge_time([self.bins, bins2])
        self.assertListEqual(bins_merged.tstop.tolist(), [1.0, 2.0, 4.0, 5.0, 
                                                          6.0, 7.0])
        self.assertListEqual(bins_merged.tstart.tolist(), [0.0, 1.0, 3.0, 4.0,
                                                           5.0, 6.0])
        # flip order
        bins_merged = TimeEnergyBins.merge_time([bins2, self.bins])
        self.assertListEqual(bins_merged.tstop.tolist(), [1.0, 2.0, 4.0, 5.0, 
                                                          6.0, 7.0])
        self.assertListEqual(bins_merged.tstart.tolist(), [0.0, 1.0, 3.0, 4.0,
                                                           5.0, 6.0])
        # merge at low end
        tstart = [-2.0, -1.0]
        tstop = [-1.0, 0.0]
        bins2 = TimeEnergyBins(counts, tstart, tstop, exposure, 
                               self.bins.emin, self.bins.emax)
        bins_merged = TimeEnergyBins.merge_time([self.bins, bins2])
        self.assertListEqual(bins_merged.tstop.tolist(), [-1.0, 0.0, 1.0, 2.0, 
                                                          4.0, 5.0])
        self.assertListEqual(bins_merged.tstart.tolist(), [-2.0, -1.0, 0.0, 1.0,
                                                           3.0, 4.0])
                
        # overlapping merge (not allowed)
        tstart = [4.0, 5.0]
        tstop = [5.0, 6.0]
        bins2 = TimeEnergyBins(counts, tstart, tstop, exposure, 
                               self.bins.emin, self.bins.emax)
        with self.assertRaises(ValueError):
            bins_merged = TimeEnergyBins.merge_time([self.bins, bins2])
        with self.assertRaises(ValueError):
            bins_merged = TimeEnergyBins.merge_time([bins2, self.bins])

    def test_init_errors(self):
    
        with self.assertRaises(ValueError):
            TimeEnergyBins(0, self.bins.tstart, self.bins.tstop, 
                           self.bins.exposure, self.bins.emin, self.bins.emax)
        
        with self.assertRaises(ValueError):
            TimeEnergyBins(self.bins.counts.reshape(2, 2, 3), self.bins.tstart, 
                           self.bins.tstop, self.bins.exposure, self.bins.emin,
                           self.bins.emax)
        
        with self.assertRaises(ValueError):
            TimeEnergyBins(self.bins.counts, self.bins.tstart[0], 
                           self.bins.tstop, self.bins.exposure, self.bins.emin,
                           self.bins.emax)

        with self.assertRaises(ValueError):
            TimeEnergyBins(self.bins.counts, self.bins.tstart, 
                           self.bins.tstop[0], self.bins.exposure, 
                           self.bins.emin, self.bins.emax)

        with self.assertRaises(ValueError):
            TimeEnergyBins(self.bins.counts, self.bins.tstart, 
                           self.bins.tstop, self.bins.exposure, 
                           self.bins.emin[0], self.bins.emax)

        with self.assertRaises(ValueError):
            TimeEnergyBins(self.bins.counts, self.bins.tstart, 
                           self.bins.tstop, self.bins.exposure, 
                           self.bins.emin, self.bins.emax[0])
        
        with self.assertRaises(ValueError):
            TimeEnergyBins(self.bins.counts, self.bins.tstart[1:], 
                           self.bins.tstop, self.bins.exposure, self.bins.emin,
                           self.bins.emax)

        with self.assertRaises(ValueError):
            TimeEnergyBins(self.bins.counts, self.bins.tstart, 
                           self.bins.tstop, self.bins.exposure[1:], 
                           self.bins.emin, self.bins.emax)

        with self.assertRaises(ValueError):
            TimeEnergyBins(self.bins.counts, self.bins.tstart, 
                           self.bins.tstop, self.bins.exposure[1:], 
                           self.bins.emin[1:], self.bins.emax)

        with self.assertRaises(ValueError):
            TimeEnergyBins(self.bins.counts.T, self.bins.tstart, 
                           self.bins.tstop, self.bins.exposure[1:], 
                           self.bins.emin, self.bins.emax)

        with self.assertRaises(TypeError):
            TimeEnergyBins(self.bins.counts, self.bins.tstart, 
                           self.bins.tstop, self.bins.exposure, 
                           self.bins.emin, self.bins.emax, quality=0)

        with self.assertRaises(ValueError):
            TimeEnergyBins(self.bins.counts, self.bins.tstart, 
                           self.bins.tstop, self.bins.exposure, 
                           self.bins.emin, self.bins.emax, quality=[0, 0])

    def test_repr(self):
        repr = '<TimeEnergyBins: 4 time bins;\n time range (np.float64(0.0), ' \
               'np.float64(5.0));\n 2 time segments;\n 3 energy bins;\n energy' \
               ' range (np.float64(10.0), np.float64(500.0));\n 2 energy segments>'
        
        assert self.bins.__repr__() == repr


class TestTimeEnergyBinsSingleChannel(unittest.TestCase):
    
    def setUp(self):
        counts = np.array([0,  0,  2,  1,  2,  0]).reshape(-1, 1)
        tstart = [0.0000, 0.0039, 0.0640, 0.1280, 0.1920, 0.2560]
        tstop = [0.0039, 0.0640, 0.1280, 0.1920, 0.2560, 0.320]
        exposure = [0.0038, 0.0598, 0.0638, 0.0638, 0.0638, 0.0638]
        emin = [50.0]
        emax = [300.0]

        self.bins = TimeEnergyBins(counts, tstart, tstop, exposure, emin, emax)
    
    def test_num_chans(self):
        assert self.bins.num_chans == 1
    
    def test_num_times(self):
        assert self.bins.num_times == 6


class TestTimeEnergyBinsWithCountUncerts(unittest.TestCase):
    
    def setUp(self):
        counts = [[50, 5, 10], [100, 10, 20], [10, 1, 2], [20, 2, 4]]
        self.count_uncert = [[1, 1, 1], [2, 2, 2], [3, 3, 3], [4, 4, 4]]
        tstart = [0.0, 1.0, 3.0, 4.0]
        tstop = [1.0, 2.0, 4.0, 5.0]
        exposure = [1] * 4
        emin = [10.0, 50.0, 300.0]
        emax = [50.0, 150., 500.0]
        self.bins = TimeEnergyBins(counts, tstart, tstop, exposure, emin, emax,
                                   count_uncerts=self.count_uncert)
    
    def test_count_uncertainty(self):
        assert self.bins.count_uncertainty.tolist() == self.count_uncert


class TestTimeChannelBins(unittest.TestCase):
    
    def setUp(self):
        counts = [[50, 5, 10], [100, 10, 20], [10, 1, 2], [20, 2, 4]]
        tstart = [0.0, 1.0, 3.0, 4.0]
        tstop = [1.0, 2.0, 4.0, 5.0]
        exposure = [1] * 4
        chan_nums = [0, 1, 3]
        self.bins = TimeChannelBins(counts, tstart, tstop, exposure, chan_nums)
    
    def test_chan_nums(self):
        self.assertListEqual(self.bins.chan_nums.tolist(), [0, 1, 3])

    def test_channel_axis(self):
        assert isinstance(self.bins.channel_axis, ChannelBinAxis)
    
    def test_channel_range(self):
        self.assertTupleEqual(self.bins.channel_range, (0, 3))
    
    def test_counts(self):
        self.assertListEqual(self.bins.counts[:,0].tolist(), [50, 100, 10, 20])
        self.assertListEqual(self.bins.counts[:,1].tolist(), [5, 10, 1, 2])
        self.assertListEqual(self.bins.counts[:,2].tolist(), [10, 20, 2, 4])
 
    def test_count_uncertainty(self):
        uncert = self.bins.count_uncertainty
        vals = [7.07, 10., 3.16, 4.47]
        for i in range(4):
            self.assertAlmostEqual(uncert[i,0], vals[i], 2)

        vals = [2.24, 3.16, 1.0, 1.41]
        for i in range(4):
            self.assertAlmostEqual(uncert[i,1], vals[i], 2)

        vals = [3.16, 4.47, 1.41, 2.]
        for i in range(4):
            self.assertAlmostEqual(uncert[i,2], vals[i], 2)
    
    def test_exposure(self):
        self.assertListEqual(self.bins.exposure.tolist(), [1.0]*4)

    def test_num_chans(self):
        self.assertEqual(self.bins.num_chans, 3)

    def test_num_times(self):
        self.assertEqual(self.bins.num_times, 4)

    def test_quality(self):
        self.assertListEqual(self.bins.quality.tolist(), [0]*4)

    def test_rates(self):
        self.assertListEqual(self.bins.rates[:,0].tolist(), [50., 100., 10., 20.])
        self.assertListEqual(self.bins.rates[:,1].tolist(), [5., 10., 1., 2.])
        self.assertListEqual(self.bins.rates[:,2].tolist(), [10., 20., 2., 4.])
        
    def test_rate_uncertainty(self):
        uncert = self.bins.rate_uncertainty
        vals = [7.07, 10., 3.16, 4.47]
        for i in range(4):
            self.assertAlmostEqual(uncert[i,0], vals[i], 2)

        vals = [2.24, 3.16, 1.0, 1.41]
        for i in range(4):
            self.assertAlmostEqual(uncert[i,1], vals[i], 2)

        vals = [3.16, 4.47, 1.41, 2.]
        for i in range(4):
            self.assertAlmostEqual(uncert[i,2], vals[i], 2)

    def test_size(self):
        self.assertTupleEqual(self.bins.size, (4, 3))
    
    def test_time_centroids(self):
        self.assertListEqual(self.bins.time_centroids.tolist(), 
                             [0.5, 1.5, 3.5, 4.5])

    def test_time_range(self):
        self.assertTupleEqual(self.bins.time_range, (0.0, 5.0))
    
    def test_time_widths(self):
        self.assertListEqual(self.bins.time_widths.tolist(), [1.0]*4)
    
    def test_tstart(self):
        self.assertListEqual(self.bins.tstart.tolist(), [0.0, 1.0, 3.0, 4.0])

    def test_tstop(self):
        self.assertListEqual(self.bins.tstop.tolist(), [1.0, 2.0, 4.0, 5.0])

    def test_apply_ebounds(self):
        emin = [10.0, 50.0, 300.0]
        emax = [50.0, 150., 500.0]
        ebounds = Ebounds.from_bounds(emin, emax)
        teb = self.bins.apply_ebounds(ebounds)
        
        assert isinstance(teb, TimeEnergyBins)
        self.assertListEqual(teb.counts.flatten().tolist(), 
                             self.bins.counts.flatten().tolist())
        self.assertListEqual(teb.tstart.tolist(), self.bins.tstart.tolist())
        self.assertListEqual(teb.tstop.tolist(), self.bins.tstop.tolist())
        self.assertListEqual(teb.exposure.tolist(), self.bins.exposure.tolist())
        self.assertListEqual(teb.emin.tolist(), emin)
        self.assertListEqual(teb.emax.tolist(), emax)
        
        with self.assertRaises(TypeError):
            self.bins.apply_ebounds(0)

        with self.assertRaises(ValueError):
            ebounds = Ebounds.from_bounds(emin[1:], emax[1:])
            self.bins.apply_ebounds(ebounds)

    def test_contiguous_channel_bins(self):
        cont_bins = self.bins.contiguous_channel_bins()
        self.assertEqual(len(cont_bins), 2)
        self.assertTupleEqual(cont_bins[0].channel_range, (0, 1))
        self.assertTupleEqual(cont_bins[1].channel_range, (3, 3))
        
        self.assertEqual(len(cont_bins[0].contiguous_channel_bins()), 1)

    def test_contiguous_time_bins(self):
        cont_bins = self.bins.contiguous_time_bins()
        self.assertEqual(len(cont_bins), 2)
        self.assertTupleEqual(cont_bins[0].time_range, (0., 2.))
        self.assertTupleEqual(cont_bins[1].time_range, (3., 5.))
        
        self.assertEqual(len(cont_bins[0].contiguous_time_bins()), 1)
    
    def test_get_exposure(self):
        # full range
        self.assertEqual(self.bins.get_exposure(), 4.0)
        
        # one time range
        self.assertEqual(self.bins.get_exposure(time_ranges=(2.0, 4.0)), 2.0)
        
        # two time ranges
        self.assertEqual(self.bins.get_exposure(time_ranges=[(0.0, 1.0), 
                                                             (3.0, 4.0)]), 2.0)

        # offset edges, no scaling
        self.assertEqual(self.bins.get_exposure(time_ranges=(2.5, 4.0)), 2.0)

        # offset edges, with scaling
        self.assertEqual(self.bins.get_exposure(time_ranges=(2.5, 4.0), 
                                                scale=True), 1.5)

    def test_integrate_channels(self):
        # full range
        bins = self.bins.integrate_channels()
        self.assertIsInstance(bins, TimeBins)
        self.assertListEqual(bins.counts.tolist(), [65, 130, 13, 26])
        self.assertListEqual(bins.exposure.tolist(), [1.0]*4)
        self.assertListEqual(bins.lo_edges.tolist(), [0.0, 1.0, 3.0, 4.0])
        self.assertListEqual(bins.hi_edges.tolist(), [1.0, 2.0, 4.0, 5.0])

        # set emin
        bins = self.bins.integrate_channels(chan_min=1)
        self.assertListEqual(bins.counts.tolist(), [15, 30, 3, 6])
        self.assertListEqual(bins.exposure.tolist(), [1.0]*4)
        self.assertListEqual(bins.lo_edges.tolist(), [0.0, 1.0, 3.0, 4.0])
        self.assertListEqual(bins.hi_edges.tolist(), [1.0, 2.0, 4.0, 5.0])

        # set emax
        bins = self.bins.integrate_channels(chan_max=1)
        self.assertListEqual(bins.counts.tolist(), [55, 110, 11, 22])
        self.assertListEqual(bins.exposure.tolist(), [1.0]*4)
        self.assertListEqual(bins.lo_edges.tolist(), [0.0, 1.0, 3.0, 4.0])
        self.assertListEqual(bins.hi_edges.tolist(), [1.0, 2.0, 4.0, 5.0])

        # set both emin and emax
        bins = self.bins.integrate_channels(chan_min=1, chan_max=1)
        self.assertListEqual(bins.counts.tolist(), [5, 10, 1, 2])
        self.assertListEqual(bins.exposure.tolist(), [1.0]*4)
        self.assertListEqual(bins.lo_edges.tolist(), [0.0, 1.0, 3.0, 4.0])
        self.assertListEqual(bins.hi_edges.tolist(), [1.0, 2.0, 4.0, 5.0])
    
    def test_integrate_time(self):
        # full range
        bins = self.bins.integrate_time()
        self.assertIsInstance(bins, ChannelBins)
        self.assertListEqual(bins.counts.tolist(), [180, 18, 36])
        self.assertListEqual(bins.exposure.tolist(), [4.0]*3)
        self.assertListEqual(bins.chan_nums.tolist(), [0, 1, 3])
        
        # set tstart
        bins = self.bins.integrate_time(tstart=1.5)
        self.assertListEqual(bins.counts.tolist(), [130, 13, 26])
        self.assertListEqual(bins.exposure.tolist(), [3.0]*3)
        self.assertListEqual(bins.chan_nums.tolist(), [0, 1, 3])

        # set tstop
        bins = self.bins.integrate_time(tstop=3.5)
        self.assertListEqual(bins.counts.tolist(), [160, 16, 32])
        self.assertListEqual(bins.exposure.tolist(), [3.0]*3)
        self.assertListEqual(bins.chan_nums.tolist(), [0, 1, 3])

        # set both tstart amd tstop
        bins = self.bins.integrate_time(tstart=1.5, tstop=3.5)
        self.assertListEqual(bins.counts.tolist(), [110, 11, 22])
        self.assertListEqual(bins.exposure.tolist(), [2.0]*3)
        self.assertListEqual(bins.chan_nums.tolist(), [0, 1, 3])

    def test_rebin_channels(self):
        
        # rebin full range
        rebinned = self.bins.rebin_channels(combine_by_factor, 2)
        self.assertEqual(rebinned.num_chans, 1)
        self.assertListEqual(rebinned.chan_nums.tolist(), [0])
        counts = rebinned.counts.tolist()
        vals = [55, 110, 11, 22]
        for i in range(4):
            self.assertEqual(counts[i][0], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [1.0]*4)
        
        # rebin from emin through end of range        
        rebinned = self.bins.rebin_channels(combine_by_factor, 2, chan_min=0)
        self.assertEqual(rebinned.num_chans, 1)
        self.assertListEqual(rebinned.chan_nums.tolist(), [0])
        counts = rebinned.counts.tolist()
        vals = [55, 110, 11, 22]
        for i in range(4):
            self.assertEqual(counts[i][0], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [1.0]*4)
        
        # rebin from beginning of range through emax       
        rebinned = self.bins.rebin_channels(combine_by_factor, 2, chan_max=3)
        self.assertEqual(rebinned.num_chans, 1)
        self.assertListEqual(rebinned.chan_nums.tolist(), [0])
        counts = rebinned.counts.tolist()
        vals = [55, 110, 11, 22]
        for i in range(4):
            self.assertEqual(counts[i][0], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [1.0]*4)
        
        # rebin middle      
        rebinned = self.bins.rebin_channels(combine_by_factor, 2, chan_min=0, 
                                            chan_max=1)
        self.assertEqual(rebinned.num_chans, 2)
        self.assertListEqual(rebinned.chan_nums.tolist(), [0, 3])
        counts = rebinned.counts.tolist()
        vals = [[55, 10], [110, 20], [11, 2], [22, 4]]
        for i in range(4):
            self.assertListEqual(counts[i], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [1.0]*4)
 
        # rebin outside range
        rebinned = self.bins.rebin_channels(combine_by_factor, 2, chan_min=4, 
                                            chan_max=6)
        self.assertEqual(rebinned.num_chans, 3)
        self.assertListEqual(rebinned.chan_nums.tolist(), [0, 1, 3])
        counts = rebinned.counts.tolist()
        vals = [[50, 5, 10], [100, 10, 20], [10, 1, 2], [20, 2, 4]]
        for i in range(4):
            self.assertListEqual(counts[i], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [1.0]*4)
   
    def test_rebin_time(self):
        # rebin full range
        rebinned = self.bins.rebin_time(combine_by_factor, 2)
        self.assertEqual(rebinned.num_times, 2)
        self.assertListEqual(rebinned.tstart.tolist(), [0.0, 3.0])
        self.assertListEqual(rebinned.tstop.tolist(), [2.0, 5.0])
        counts = rebinned.counts.tolist()
        vals = [[150, 15, 30], [30, 3, 6]]
        for i in range(2):
            self.assertListEqual(counts[i], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [2.0, 2.0])
        
        # rebin from tstart through end of range        
        rebinned = self.bins.rebin_time(combine_by_factor, 2, tstart=0.5)
        self.assertEqual(rebinned.num_times, 2)
        self.assertListEqual(rebinned.tstart.tolist(), [0.0, 3.0])
        self.assertListEqual(rebinned.tstop.tolist(), [2.0, 5.0])
        counts = rebinned.counts.tolist()
        vals = [[150, 15, 30], [30, 3, 6]]
        for i in range(2):
             self.assertListEqual(counts[i], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [2.0, 2.0])
        
        # rebin from beginning of range through tstop       
        rebinned = self.bins.rebin_time(combine_by_factor, 2, tstop=4.5)
        self.assertEqual(rebinned.num_times, 2)
        self.assertListEqual(rebinned.tstart.tolist(), [0.0, 3.0])
        self.assertListEqual(rebinned.tstop.tolist(), [2.0, 5.0])
        counts = rebinned.counts.tolist()
        vals = [[150, 15, 30], [30, 3, 6]]
        for i in range(2):
             self.assertListEqual(counts[i], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [2.0, 2.0])
        
        # rebin middle      
        rebinned = self.bins.rebin_time(combine_by_factor, 2, tstart=0.5, 
                                          tstop=1.5)
        self.assertEqual(rebinned.num_times, 3)
        self.assertListEqual(rebinned.tstart.tolist(), [0.0, 3.0, 4.0])
        self.assertListEqual(rebinned.tstop.tolist(), [2.0, 4.0, 5.0])
        counts = rebinned.counts.tolist()
        vals = [[150, 15, 30], [10, 1, 2], [20, 2, 4]]
        for i in range(3):
            self.assertListEqual(counts[i], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [2.0, 1.0, 1.0])

 
        # rebin outside range
        rebinned = self.bins.rebin_time(combine_by_factor, 2, tstart=10.0, 
                                        tstop=20.0)
        self.assertEqual(rebinned.num_times, 4)
        self.assertListEqual(rebinned.tstart.tolist(), [0.0, 1.0, 3.0, 4.0])
        self.assertListEqual(rebinned.tstop.tolist(), [1.0, 2.0, 4.0, 5.0])
        counts = rebinned.counts.tolist()
        vals = [[50, 5, 10], [100, 10, 20], [10, 1, 2], [20, 2, 4]]
        for i in range(4):
            self.assertListEqual(counts[i], vals[i])
        self.assertListEqual(rebinned.exposure.tolist(), [1.0]*4)
    
    def test_slice_channels(self):
        # middle slice       
        bins2 = self.bins.slice_channels(0, 1)
        self.assertTupleEqual(bins2.channel_range, (0, 1))
        
        # slice below lower boundary
        bins2 = self.bins.slice_channels(-1, 1)
        self.assertTupleEqual(bins2.channel_range, (0, 1))

        # slice above upper boundary
        bins2 = self.bins.slice_channels(1, 5)
        self.assertTupleEqual(bins2.channel_range, (1, 3))
        
        # slice covering full range
        bins2 = self.bins.slice_channels(-1, 5)
        self.assertTupleEqual(bins2.channel_range, (0, 3))

        # slice one bin
        bins2 = self.bins.slice_channels(1, 1)
        self.assertTupleEqual(bins2.channel_range, (1, 1))

        # slice fully outside range
        bins2 = self.bins.slice_channels(5, 10)
        self.assertIsNone(bins2.channel_range)

    def test_slice_time(self):
        # middle slice       
        bins2 = self.bins.slice_time(1.5, 3.5)
        self.assertTupleEqual(bins2.time_range, (1.0, 4.0))
        
        # slice below lower boundary
        bins2 = self.bins.slice_time(-1.0, 3.5)
        self.assertTupleEqual(bins2.time_range, (0.0, 4.0))

        # slice above upper boundary
        bins2 = self.bins.slice_time(1.5, 10.0)
        self.assertTupleEqual(bins2.time_range, (1.0, 5.0))
        
        # slice covering full range
        bins2 = self.bins.slice_time(-1.0, 10.0)
        self.assertTupleEqual(bins2.time_range, (0.0, 5.0))

        # slice one bin
        bins2 = self.bins.slice_time(1.5, 1.5)
        self.assertTupleEqual(bins2.time_range, (1.0, 2.0))

        # slice fully outside range
        bins2 = self.bins.slice_time(10.0, 20.0)
        self.assertIsNone(bins2.time_range)

    def test_from_rates(self):
        bins = TimeChannelBins.from_rates(self.bins.rates, 
                                          self.bins.rate_uncertainty,
                                          self.bins.tstart, self.bins.tstop, 
                                          self.bins.exposure, 
                                          self.bins.chan_nums)

        assert np.all(bins.counts == self.bins.counts)
        assert np.all(bins.count_uncertainty == self.bins.count_uncertainty)
        assert np.all(bins.tstart == self.bins.tstart)
        assert np.all(bins.tstop == self.bins.tstop)
        assert np.all(bins.exposure == self.bins.exposure)
        assert np.all(bins.chan_nums == self.bins.chan_nums)
        
        with self.assertRaises(ValueError):
            TimeChannelBins.from_rates(self.bins.rates, 
                                       self.bins.rate_uncertainty,
                                       exposure=self.bins.exposure)
        
    def test_merge_channels(self):
        
        counts = [[10, 20], [10, 20], [10, 20], [10, 20]]        
        # merge at high end
        chan_nums = [4, 5]
        bins2 = TimeChannelBins(counts, self.bins.tstart, self.bins.tstop, 
                                self.bins.exposure, chan_nums)
        bins_merged = TimeChannelBins.merge_channels([self.bins, bins2])
        self.assertListEqual(bins_merged.chan_nums.tolist(), [0, 1, 3, 4, 5])
        
        # flip order
        bins_merged = TimeChannelBins.merge_channels([bins2, self.bins])
        self.assertListEqual(bins_merged.chan_nums.tolist(), [0, 1, 3, 4, 5])
        
        # merge at low end
        bins3 = TimeChannelBins(counts, self.bins.tstart, self.bins.tstop, 
                                self.bins.exposure, [2, 3])
        bins_merged = TimeChannelBins.merge_channels([bins2, bins3])
        self.assertListEqual(bins_merged.chan_nums.tolist(), [2, 3, 4, 5])
                
        # overlapping merge (not allowed)
        chan_nums = [2, 3]
        bins2 = TimeChannelBins(counts, self.bins.tstart, self.bins.tstop, 
                                self.bins.exposure, chan_nums)
        with self.assertRaises(ValueError):
            bins_merged = TimeChannelBins.merge_channels([self.bins, bins2])
        with self.assertRaises(ValueError):
            bins_merged = TimeChannelBins.merge_channels([bins2, self.bins])

    def test_merge_time(self):
        
        counts = [[10, 20, 30], [10, 20, 30]] 
        exposure = [1.0, 1.0]       
        # merge at high end
        tstart = [5.0, 6.0]
        tstop = [6.0, 7.0]
        bins2 = TimeChannelBins(counts, tstart, tstop, exposure, 
                                self.bins.chan_nums)
        bins_merged = TimeChannelBins.merge_time([self.bins, bins2])
        self.assertListEqual(bins_merged.tstop.tolist(), [1.0, 2.0, 4.0, 5.0, 
                                                          6.0, 7.0])
        self.assertListEqual(bins_merged.tstart.tolist(), [0.0, 1.0, 3.0, 4.0,
                                                           5.0, 6.0])
        # flip order
        bins_merged = TimeChannelBins.merge_time([bins2, self.bins])
        self.assertListEqual(bins_merged.tstop.tolist(), [1.0, 2.0, 4.0, 5.0, 
                                                          6.0, 7.0])
        self.assertListEqual(bins_merged.tstart.tolist(), [0.0, 1.0, 3.0, 4.0,
                                                           5.0, 6.0])
        # merge at low end
        tstart = [-2.0, -1.0]
        tstop = [-1.0, 0.0]
        bins2 = TimeChannelBins(counts, tstart, tstop, exposure, 
                                self.bins.chan_nums)
        bins_merged = TimeChannelBins.merge_time([self.bins, bins2])
        self.assertListEqual(bins_merged.tstop.tolist(), [-1.0, 0.0, 1.0, 2.0, 
                                                          4.0, 5.0])
        self.assertListEqual(bins_merged.tstart.tolist(), [-2.0, -1.0, 0.0, 1.0,
                                                           3.0, 4.0])
                
        # overlapping merge (not allowed)
        tstart = [4.0, 5.0]
        tstop = [5.0, 6.0]
        bins2 = TimeChannelBins(counts, tstart, tstop, exposure, 
                                self.bins.chan_nums)
        with self.assertRaises(ValueError):
            bins_merged = TimeChannelBins.merge_time([self.bins, bins2])
        with self.assertRaises(ValueError):
            bins_merged = TimeChannelBins.merge_time([bins2, self.bins])

    def test_init_errors(self):
        with self.assertRaises(ValueError):
            TimeChannelBins(0, self.bins.tstart, self.bins.tstop, 
                            self.bins.exposure, self.bins.chan_nums)

        with self.assertRaises(ValueError):
            TimeEnergyBins(self.bins.counts[:,0], self.bins.tstart, 
                           self.bins.tstop, self.bins.exposure, 
                           self.bins.chan_nums)
        
        with self.assertRaises(ValueError):
            TimeChannelBins(self.bins.counts, self.bins.tstart[0], 
                            self.bins.tstop, self.bins.exposure, 
                            self.bins.chan_nums)

        with self.assertRaises(ValueError):
            TimeChannelBins(self.bins.counts, self.bins.tstart, 
                            self.bins.tstop[0], self.bins.exposure, 
                            self.bins.chan_nums)

        with self.assertRaises(ValueError):
            TimeChannelBins(self.bins.counts, self.bins.tstart, 
                            self.bins.tstop, self.bins.exposure, 
                            self.bins.chan_nums[0])

        with self.assertRaises(ValueError):
            TimeChannelBins(self.bins.counts, self.bins.tstart[1:], 
                            self.bins.tstop, self.bins.exposure, 
                            self.bins.chan_nums)

        with self.assertRaises(ValueError):
            TimeChannelBins(self.bins.counts, self.bins.tstart, 
                           self.bins.tstop, self.bins.exposure[1:], 
                           self.bins.chan_nums)

        with self.assertRaises(ValueError):
            TimeChannelBins(self.bins.counts, self.bins.tstart, 
                           self.bins.tstop, self.bins.exposure[1:], 
                           self.bins.chan_nums[1:])

        with self.assertRaises(ValueError):
            TimeChannelBins(self.bins.counts.T, self.bins.tstart, 
                           self.bins.tstop, self.bins.exposure[1:], 
                           self.bins.chan_nums)

        with self.assertRaises(TypeError):
            TimeChannelBins(self.bins.counts, self.bins.tstart, 
                           self.bins.tstop, self.bins.exposure, 
                           self.bins.chan_nums, quality=0)

        with self.assertRaises(ValueError):
            TimeChannelBins(self.bins.counts, self.bins.tstart, 
                           self.bins.tstop, self.bins.exposure, 
                           self.bins.chan_nums, quality=[0, 0])
        
        with self.assertRaises(ValueError):
            TimeChannelBins(self.bins.counts, exposure=self.bins.exposure)

    def test_repr(self):
        repr = '<TimeChannelBins: 4 time bins;\n time range (np.float64(0.0),' \
               ' np.float64(5.0));\n 2 time segments;\n 3 channels;\n channel' \
               ' range (np.int64(0), np.int64(3));\n 2 channel segments>'
        assert self.bins.__repr__() == repr


class TestTimeChannelBinsSingleChannel(unittest.TestCase):
    
    def setUp(self):
        counts = np.array([0,  0,  2,  1,  2,  0]).reshape(-1, 1)
        tstart = [0.0000, 0.0039, 0.0640, 0.1280, 0.1920, 0.2560]
        tstop = [0.0039, 0.0640, 0.1280, 0.1920, 0.2560, 0.320]
        exposure = [0.0038, 0.0598, 0.0638, 0.0638, 0.0638, 0.0638]
        chan_nums = [0]

        self.bins = TimeChannelBins(counts, tstart, tstop, exposure, chan_nums)
    
    def test_num_chans(self):
        assert self.bins.num_chans == 1
    
    def test_num_times(self):
        assert self.bins.num_times == 6


class TestTimeChannelBinsWithCountUncerts(unittest.TestCase):
    
    def setUp(self):
        counts = [[50, 5, 10], [100, 10, 20], [10, 1, 2], [20, 2, 4]]
        self.count_uncert = [[1, 1, 1], [2, 2, 2], [3, 3, 3], [4, 4, 4]]
        tstart = [0.0, 1.0, 3.0, 4.0]
        tstop = [1.0, 2.0, 4.0, 5.0]
        exposure = [1] * 4
        chan_nums = [0, 1, 3]
        self.bins = TimeChannelBins(counts, tstart, tstop, exposure, chan_nums,
                                    count_uncerts=self.count_uncert)
    
    def test_count_uncertainty(self):
        assert self.bins.count_uncertainty.tolist() == self.count_uncert
