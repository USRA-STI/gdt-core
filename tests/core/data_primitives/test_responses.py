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
from gdt.core.data_primitives.axes import EnergyBinAxis
from gdt.core.data_primitives.bins import EnergyBins
from gdt.core.data_primitives.intervals import Ebounds
from gdt.core.data_primitives.responses import ResponseMatrix


class TestResponseMatrix(unittest.TestCase):
    
    def setUp(self):
        matrix = np.diag([0.1, 0.2, 0.3, 0.2, 0.1, 0.1])
        emin = [10., 20., 40., 80., 160., 320.]
        emax = [20., 40., 80., 160., 320., 640.]
        chanlo = [10.1, 20.1, 40.1, 80.1, 160.1, 320.1]
        chanhi = [20.1, 40.1, 80.1, 160.1, 320.1, 640.1]
        self.rsp = ResponseMatrix(matrix, emin, emax, chanlo, chanhi)
        
    def test_chanhi(self):
        assert (self.rsp.chanhi == [20.1, 40.1, 80.1, 160.1, 320.1, 640.1]).all()

    def test_chanlo(self):
        assert (self.rsp.chanlo == [10.1, 20.1, 40.1, 80.1, 160.1, 320.1]).all()
    
    def test_channel_axis(self):
        assert isinstance(self.rsp.channel_axis, EnergyBinAxis)
        assert self.rsp.channel_axis.range == (10.1, 640.1)
    
    def test_channel_centroids(self):
        vals = [14.25, 28.39, 56.67, 113.24, 226.38, 452.65]
        for i in range(4):
            self.assertAlmostEqual(self.rsp.channel_centroids[i], vals[i],
                                   places=2)
    
    def test_channel_range(self):
        assert self.rsp.channel_range == (10.1, 640.1)
    
    def test_channel_widths(self):
        vals = [10.0, 20.0, 40.0, 80.0, 160., 320.]
        for i in range(4):
            self.assertAlmostEqual(self.rsp.channel_widths[i], vals[i],
                                   places=2)
    
    def test_ebounds(self):
        self.assertIsInstance(self.rsp.ebounds, Ebounds)
        self.assertTupleEqual(self.rsp.ebounds.range, (10.1, 640.1))
    
    def test_emax(self):
        assert (self.rsp.emax == [20., 40., 80., 160., 320., 640.]).all()

    def test_emin(self):
        assert (self.rsp.emin == [10., 20., 40., 80., 160., 320.]).all()
    
    def test_matrix(self):
        vals = [[0.1, 0.0, 0.0, 0.0, 0.0, 0.0],
                [0.0, 0.2, 0.0, 0.0, 0.0, 0.0],
                [0.0, 0.0, 0.3, 0.0, 0.0, 0.0],
                [0.0, 0.0, 0.0, 0.2, 0.0, 0.0],
                [0.0, 0.0, 0.0, 0.0, 0.1, 0.0],
                [0.0, 0.0, 0.0, 0.0, 0.0, 0.1]]
        for i in range(6):
            self.assertListEqual(self.rsp.matrix[i,:].tolist(), vals[i])

    def test_num_chans(self):
        self.assertEqual(self.rsp.num_chans, 6)
    
    def test_num_ebins(self):
        self.assertEqual(self.rsp.num_ebins, 6)

    def test_photon_axis(self):
        assert isinstance(self.rsp.photon_axis, EnergyBinAxis)
        assert self.rsp.photon_axis.range == (10.0, 640.0)
    
    def test_photon_bins(self):
        self.assertIsInstance(self.rsp.photon_bins, Ebounds)
        self.assertTupleEqual(self.rsp.photon_bins.range, (10., 640.0))

    def test_photon_bin_centroids(self):
        vals = [14.14, 28.28, 56.57, 113.14, 226.27, 452.55]
        for i in range(4):
            self.assertAlmostEqual(self.rsp.photon_bin_centroids[i], vals[i],
                                   places=2)
 
    def test_photon_bin_widths(self):
        vals = [10.0, 20.0, 40.0, 80.0, 160., 320.]
        for i in range(4):
            self.assertAlmostEqual(self.rsp.photon_bin_widths[i], vals[i],
                                   places=2)
    
    def test_photon_range(self):
        assert self.rsp.photon_range == (10.0, 640.0)
    
    def test_shape(self):
        assert self.rsp.shape == (6, 6)
    
    def test_channel_effective_area(self):
        effarea = self.rsp.channel_effective_area()
        self.assertListEqual(effarea.counts.tolist(), 
                             [0.1, 0.2, 0.3, 0.2, 0.1, 0.1])
    
    def test_combine(self):
        combined_rsp = ResponseMatrix.combine([self.rsp, self.rsp])
        assert (combined_rsp.matrix == 2.0 * self.rsp.matrix).all()
        
        # use weights
        w = [1.0, 2.0]
        combined_rsp = ResponseMatrix.combine([self.rsp, self.rsp], weights=w)
        assert (combined_rsp.matrix == 3.0 * self.rsp.matrix).all()
        
        # passing empty drm list
        with self.assertRaises(ValueError):
            ResponseMatrix.combine([])
            
        # one of responses is not of correct type
        with self.assertRaises(TypeError):
            ResponseMatrix.combine([1.0, self.rsp])
        with self.assertRaises(TypeError):
            ResponseMatrix.combine([self.rsp, 1.0])
        
        # non-matching axes
        with self.assertRaises(ValueError):
            ResponseMatrix.combine([self.rsp, self.rsp[:,:-1]])
        with self.assertRaises(ValueError):
            ResponseMatrix.combine([self.rsp, self.rsp[:-1,:]])
        
        # incorrect length of weights
        with self.assertRaises(ValueError):
            ResponseMatrix.combine([self.rsp, self.rsp], weights=[1.0])
    
    def test_effective_area(self):
        self.assertAlmostEqual(self.rsp.effective_area(10.0), 0.1)
        self.assertAlmostEqual(self.rsp.effective_area(40.0), 0.3)
        with self.assertRaises(ValueError):
            self.rsp.effective_area(1.0)
        with self.assertRaises(ValueError):
            self.rsp.effective_area(1000.0)
            
        # incorrect type for input energy
        with self.assertRaises(TypeError):
            self.rsp.effective_area('test')
    
    def test_fold_spectrum(self):
        def zeroth_poly(c, x):
            return np.full(x.shape, c[0])
        
        counts = self.rsp.fold_spectrum(zeroth_poly, (1.0,))
        self.assertListEqual(counts.tolist(), [1., 4., 12., 16., 16., 32.])

        rates = self.rsp.fold_spectrum(zeroth_poly, (2.0,))
        self.assertListEqual(rates.tolist(), [2., 8., 24., 32., 32., 64.])
        
        # channel mask
        mask = np.array([False, True, True, True, True, False])
        rates = self.rsp.fold_spectrum(zeroth_poly, (1.0,), channel_mask=mask)
        self.assertListEqual(rates.tolist(), [4., 12., 16., 16.])

        # with exposure
        ebins = self.rsp.fold_spectrum(zeroth_poly, (1.0,), exposure=0.5)
        assert isinstance(ebins, EnergyBins)
        assert len(ebins) == 6
        assert ebins.exposure == 0.5
        assert (ebins.counts == [0.5, 2.0, 6.0, 8.0, 8.0, 16.0]).all()
        assert (ebins.rates == [1.0, 4.0, 12.0, 16.0, 16.0, 32.0]).all()
        assert (ebins.lo_edges == self.rsp.chanlo).all()
        assert (ebins.hi_edges == self.rsp.chanhi).all()

        # with exposure array
        exp_arr = [1.0, 0.5, 2.0, 0.25, 0.25, 0.25]
        
        ebins = self.rsp.fold_spectrum(zeroth_poly, (1.0,), exposure=exp_arr)
        assert isinstance(ebins, EnergyBins)
        assert len(ebins) == 6
        assert (ebins.exposure == exp_arr).all()
        assert (ebins.counts == [1.0, 2.0, 24.0, 4.0, 4.0, 8.0]).all()
        assert (ebins.rates == [1.0, 4.0, 12.0, 16.0, 16.0, 32.0]).all()
        assert (ebins.lo_edges == self.rsp.chanlo).all()
        assert (ebins.hi_edges == self.rsp.chanhi).all()

    def test_photon_effective_area(self):
        effarea = self.rsp.photon_effective_area()
        self.assertListEqual(effarea.counts.tolist(), 
                             [0.1, 0.2, 0.3, 0.2, 0.1, 0.1])
    
    def test_rebin(self):
        # rebin by factor
        rsp2 = self.rsp.rebin(factor=2)
        self.assertListEqual(rsp2.ebounds.low_edges(), [10.1, 40.1, 160.1])
        self.assertListEqual(rsp2.ebounds.high_edges(), [40.1, 160.1, 640.1])
        vals = [[0.1, 0.0, 0.0],
                [0.2, 0.0, 0.0],
                [0.0, 0.3, 0.0],
                [0.0, 0.2, 0.0],
                [0.0, 0.0, 0.1],
                [0.0, 0.0, 0.1]]
        for i in range(6):
            self.assertListEqual(rsp2.matrix[i,:].tolist(), vals[i])
        
        # rebin by edge indices
        rsp2 = self.rsp.rebin(edge_indices=[0,2,4,6])
        self.assertListEqual(rsp2.ebounds.low_edges(), [10.1, 40.1, 160.1])
        self.assertListEqual(rsp2.ebounds.high_edges(), [40.1, 160.1, 640.1])
        for i in range(6):
            self.assertListEqual(rsp2.matrix[i,:].tolist(), vals[i])

        # invalid input
        with self.assertRaises(ValueError):
            self.rsp.rebin()
        
        # invalid factor
        with self.assertRaises(ValueError):
            self.rsp.rebin(factor=0)

        # invalid factor
        with self.assertRaises(TypeError):
            self.rsp.rebin(factor='')

        # invalid factor
        with self.assertRaises(ValueError):
            self.rsp.rebin(factor=5)
            
        # invalid edge indices
        with self.assertRaises(ValueError):
            self.rsp.rebin(edge_indices=[-1, 5])

        # invalid edge indices
        with self.assertRaises(ValueError):
            self.rsp.rebin(edge_indices=[0, 10])

        # invalid edge indices
        with self.assertRaises(TypeError):
            self.rsp.rebin(edge_indices='test')
        
    def test_resample(self):
        rsp2 = self.rsp.resample(num_photon_bins=6)
        vals = [10., 20., 40., 80., 160., 320.]
        for i in range(6):
            self.assertAlmostEqual(rsp2.photon_bins.low_edges()[i], vals[i])
        vals = [20., 40., 80., 160., 320., 640.]
        for i in range(6):
            self.assertAlmostEqual(rsp2.photon_bins.high_edges()[i], vals[i])

        rsp2 = self.rsp.resample(num_photon_bins=3)
        vals = [10., 40., 160.]
        for i in range(3):
            self.assertAlmostEqual(rsp2.photon_bins.low_edges()[i], vals[i])
        vals = [40., 160., 640.]
        for i in range(3):
            self.assertAlmostEqual(rsp2.photon_bins.high_edges()[i], vals[i])
        
        rsp2 = self.rsp.resample(photon_bin_edges=[10.0, 40.0, 160.0, 640.])
        vals = [10., 40., 160.]
        for i in range(3):
            self.assertAlmostEqual(rsp2.photon_bins.low_edges()[i], vals[i])
        vals = [40., 160., 640.]
        for i in range(3):
            self.assertAlmostEqual(rsp2.photon_bins.high_edges()[i], vals[i])

        with self.assertRaises(ValueError):
            rsp2 = self.rsp.resample()        

        with self.assertRaises(TypeError):
            rsp2 = self.rsp.resample(num_photon_bins=-1)
        
        with self.assertRaises(TypeError):
            rsp2 = self.rsp.resample(num_photon_bins='')

        with self.assertRaises(ValueError):
            rsp2 = self.rsp.resample(photon_bin_edges=[0.0, 50.0])

        with self.assertRaises(ValueError):
            rsp2 = self.rsp.resample(photon_bin_edges=[50.0, 1000.0])

        with self.assertRaises(TypeError):
            rsp2 = self.rsp.resample(photon_bin_edges='test')

    def test_slice_channels(self):
        rsp_sliced = self.rsp.slice_channels(25.0, 300.0)
        assert rsp_sliced.shape == (6, 4)
        assert (rsp_sliced.chanlo == [20.1, 40.1, 80.1, 160.1]).all()
        assert (rsp_sliced.chanhi == [40.1, 80.1, 160.1, 320.1]).all()
        
    def test_slice_photon_bins(self):
        rsp_sliced = self.rsp.slice_photon_bins(25.0, 300.0)
        assert rsp_sliced.shape == (4, 6)
        assert (rsp_sliced.emin == [20., 40., 80., 160.]).all()
        assert (rsp_sliced.emax == [40., 80., 160., 320.]).all()
    
    def test_init_errors(self):
        matrix = np.diag([0.1, 0.2, 0.3, 0.2, 0.1, 0.1])
        emin = [10., 20., 40., 80., 160., 320.]
        emax = [20., 40., 80., 160., 320., 640.]
        chanlo = [10.1, 20.1, 40.1, 80.1, 160.1, 320.1]
        chanhi = [20.1, 40.1, 80.1, 160.1, 320.1, 640.1]

        with self.assertRaises(TypeError):
            ResponseMatrix(0, emin, emax, chanlo, chanhi)

        with self.assertRaises(TypeError):
            ResponseMatrix(matrix[:,0], emin, emax, chanlo, chanhi)

        with self.assertRaises(ValueError):
            ResponseMatrix(matrix, emin[0], emax, chanlo, chanhi)

        with self.assertRaises(ValueError):
            ResponseMatrix(matrix, emin, emax[0], chanlo, chanhi)

        with self.assertRaises(ValueError):
            ResponseMatrix(matrix, emin, emax, chanlo[0], chanhi)

        with self.assertRaises(ValueError):
            ResponseMatrix(matrix, emin, emax, chanlo, chanhi[0])

        with self.assertRaises(ValueError):
            ResponseMatrix(matrix, emin[1:], emax, chanlo, chanhi)

        with self.assertRaises(ValueError):
            ResponseMatrix(matrix, emin, emax, chanlo[1:], chanhi)

        with self.assertRaises(ValueError):
            ResponseMatrix(matrix[1:,:], emin, emax, chanlo[1:], chanhi)

        with self.assertRaises(TypeError):
            ResponseMatrix('test', emin, emax, chanlo, chanhi)

    def test__add__(self):
        rsp_added = self.rsp + self.rsp
        assert (rsp_added.matrix == self.rsp.matrix * 2.0).all()        

    def test__getitem__(self):
        rsp_sliced = self.rsp[:,1:5]
        assert rsp_sliced.shape == (6, 4)
        assert (rsp_sliced.chanlo == [20.1, 40.1, 80.1, 160.1]).all()
        assert (rsp_sliced.chanhi == [40.1, 80.1, 160.1, 320.1]).all()

        rsp_sliced =self.rsp[1:5,:]
        assert rsp_sliced.shape == (4, 6)
        assert (rsp_sliced.emin == [20., 40., 80., 160.]).all()
        assert (rsp_sliced.emax == [40., 80., 160., 320.]).all()

        rsp_sliced = self.rsp[2:4,1:5]
        assert rsp_sliced.shape == (2, 4)
        assert (rsp_sliced.emin == [40., 80.]).all()
        assert (rsp_sliced.emax == [80., 160.]).all()
        assert (rsp_sliced.chanlo == [20.1, 40.1, 80.1, 160.1]).all()
        assert (rsp_sliced.chanhi == [40.1, 80.1, 160.1, 320.1]).all()

        rsp_sliced = self.rsp[1]
        assert rsp_sliced.shape == (1, 6)
        assert (rsp_sliced.emin == [20.]).all()
        assert (rsp_sliced.emax == [40.]).all()
        assert (rsp_sliced.chanlo == [10.1, 20.1, 40.1, 80.1, 160.1, 320.1]).all()
        assert (rsp_sliced.chanhi == [20.1, 40.1, 80.1, 160.1, 320.1, 640.1]).all()

    def test__len__(self):
        assert len(self.rsp) == 6

    def test__mul__(self):
        new_rsp = self.rsp * 2.0
        assert (new_rsp.matrix == self.rsp.matrix * 2.0).all()

    def test__rmul__(self):
        new_rsp = 2.0 * self.rsp
        assert (new_rsp.matrix == self.rsp.matrix * 2.0).all()

    def test__repr__(self):
        r = '<ResponseMatrix: 6 energy bins; 6 channels>'
        assert repr(self.rsp) == r


class TestResponseMatrixInitWithAxes(unittest.TestCase):
    
    def setUp(self):
        matrix = np.diag([0.1, 0.2, 0.3, 0.2, 0.1, 0.1])
        emin = [10., 20., 40., 80., 160., 320.]
        emax = [20., 40., 80., 160., 320., 640.]
        chanlo = [10.1, 20.1, 40.1, 80.1, 160.1, 320.1]
        chanhi = [20.1, 40.1, 80.1, 160.1, 320.1, 640.1]
        
        photon_axis = EnergyBinAxis(emin, emax)
        chan_axis = EnergyBinAxis(chanlo, chanhi)
        
        self.rsp = ResponseMatrix(matrix, axes=(photon_axis, chan_axis))
    
    def test_init_errors(self):
        
        with self.assertRaises(TypeError):
            ResponseMatrix(self.rsp.matrix, axes=(self.rsp.photon_axis,))

        with self.assertRaises(TypeError):
            ResponseMatrix(self.rsp.matrix, axes=(self.rsp.photon_axis, 1))


class TestResponseMatrixInitWithPhotonBinsEbounds(unittest.TestCase):
    
    def setUp(self):
        matrix = np.diag([0.1, 0.2, 0.3, 0.2, 0.1, 0.1])
        emin = [10., 20., 40., 80., 160., 320.]
        emax = [20., 40., 80., 160., 320., 640.]
        chanlo = [10.1, 20.1, 40.1, 80.1, 160.1, 320.1]
        chanhi = [20.1, 40.1, 80.1, 160.1, 320.1, 640.1]
        
        photon_bins = Ebounds.from_bounds(emin, emax)
        ebounds = Ebounds.from_bounds(chanlo, chanhi)
        
        self.rsp = ResponseMatrix(matrix, photon_bins=photon_bins, ebounds=ebounds)
    
    def test_init_errors(self):
        
        with self.assertRaises(TypeError):
            ResponseMatrix(self.rsp.matrix, photon_bins=1, 
                           ebounds=self.rsp.ebounds)

        with self.assertRaises(TypeError):
            ResponseMatrix(self.rsp.matrix, photon_bins=self.rsp.photon_bins,
                           ebounds=1)

        with self.assertRaises(ValueError):
            ResponseMatrix(self.rsp.matrix, ebounds=self.rsp.ebounds)

        with self.assertRaises(ValueError):
            ResponseMatrix(self.rsp.matrix, photon_bins=self.rsp.photon_bins)
                
        with self.assertRaises(ValueError):
            ResponseMatrix(self.rsp.matrix[:,:-1], 
                           photon_bins=self.rsp.photon_bins,
                           ebounds=self.rsp.ebounds)

        with self.assertRaises(ValueError):
            ResponseMatrix(self.rsp.matrix[:-1,:], 
                           photon_bins=self.rsp.photon_bins,
                           ebounds=self.rsp.ebounds)
