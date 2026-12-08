# CONTAINS TECHNICAL DATA/COMPUTER SOFTWARE DELIVERED TO THE U.S. GOVERNMENT WITH UNLIMITED RIGHTS
#
# Contract No.: CA 80MSFC17M0022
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
from gdt.core.data_primitives.parameters import Parameter


class TestParameterAsymmetric(unittest.TestCase):
    
    def setUp(self):
        self.param = Parameter(100.0, (5.0, 10.0), name='Epeak',
                               units='keV', support=(0.0, np.inf))
    
    def test_is_fixed(self):
        assert not self.param.is_fixed
    
    def test_is_symmetric(self):
        assert not self.param.is_symmetric
    
    def test_mean_uncertainty(self):
        assert self.param.mean_uncertainty == 7.5

    def test_name(self):
        self.assertEqual(self.param.name, 'Epeak')

    def test_relative_uncertainty(self):
        assert self.param.relative_uncertainty == (0.05, 0.10)

    def test_support(self):
        assert self.param.support.as_tuple() == (0.0, np.inf)

    def test_uncert_high(self):
        assert self.param.uncert_high == 10.0

    def test_uncert_low(self):
        assert self.param.uncert_low == 5.0

    def test_uncertainty(self):
        self.assertTupleEqual(self.param.uncertainty, (5.0, 10.0))
        
        param = Parameter(100.0, 5.0)
        self.assertTupleEqual(param.uncertainty, (5.0, 5.0))

    def test_units(self):
        self.assertEqual(self.param.units, 'keV')        

    def test_value(self):
        self.assertEqual(self.param.value, 100.0)        

    def test_n_sigma_range(self):
        assert self.param.n_sigma_range(2).as_tuple() == (90.0, 120.0)
        
        # invalid sigma
        with self.assertRaises(ValueError):
            self.param.n_sigma_range(-1.0)

    def test_one_sigma_range(self):
        assert self.param.one_sigma_range().as_tuple() == (95.0, 110.0)

    def test_sample(self):
    
        test_vals = [108.79397975, 107.77791935, 100.66030698, 111.27241207,
                     97.66245329, 108.59292463, 103.68750784, 109.58882601,
                     95.60774849, 100.49925911]
        
        rng = np.random.default_rng(seed=42)
        samples = self.param.sample(size=10, rng=rng)
        assert np.allclose(samples, test_vals, atol=1e-8)
    
    def test_sigma_from(self):
        assert self.param.sigma_from(95.0) == -1.0
        assert self.param.sigma_from(110.0) == 1.0
        assert self.param.sigma_from(100.0) == 0.0
    
    def test_to_dict(self):
        pdict = self.param.to_dict()
        assert pdict['value'] == 100.0
        assert pdict['uncertainty'] == (5.0, 10.0)
        assert pdict['name'] == 'Epeak'
        assert pdict['units'] == 'keV'
        assert pdict['support'] == (0.0, np.inf)
        assert pdict['fixed'] == False
    
    def test_to_fits_value(self):
        self.assertTupleEqual(self.param.to_fits_value(), (100.0, 10.0, 5.0))
        
        param = Parameter(100.0, 5.0)
        self.assertTupleEqual(param.to_fits_value(), (100.0, 5.0, 5.0))

    def test_valid_value(self):
        self.assertTrue(self.param.valid_value())
        
        param = Parameter(100.0, 5.0, support=(200.0, np.inf))
        self.assertFalse(param.valid_value())

    def test_init_errors(self):
        with self.assertRaises(ValueError):
            Parameter(100.0, (5.0, 10.0, 0.0))

        with self.assertRaises(TypeError):
            Parameter(100.0, '5.0')
        
        with self.assertRaises(ValueError):
            Parameter(100.0, (-5.0, 10.0))

        with self.assertRaises(ValueError):
            Parameter(100.0, (5.0, -10.0))
        
        param = Parameter(100.0, (5.0, 10.0), support=self.param.support)
        
        with self.assertRaises(TypeError):
            Parameter(100.0, (5.0, 10.0), support=1.0)
    
    def test__add__(self):
        param = self.param + self.param
        assert param.value == 200.0
        assert np.isclose(param.uncertainty[0], 7.07, atol=1e-2) 
        assert np.isclose(param.uncertainty[1], 14.14, atol=1e-2)
        assert param.units == self.param.units
        
        param = self.param + 50.0
        assert param.value == 150.0
        assert param.uncertainty == self.param.uncertainty
        assert param.name == self.param.name
        assert param.units == self.param.units
        assert param.support == self.param.support

    def test__eq__(self):
        assert self.param == self.param
        assert not self.param == (self.param + 10)
        assert not self.param == 10.0
    
    def test__float__(self):
        assert float(self.param) == 100.0

    def test__mul__(self):
        param = self.param * self.param
        assert param.value == 10000.0
        assert np.isclose(param.uncertainty[0], 707.1, rtol=0.01)
        assert np.isclose(param.uncertainty[1], 1414.2, rtol=0.01)
        
        param = self.param * 0.1
        assert param.value == 10.0
        assert param.uncertainty[0] == 0.1*self.param.uncertainty[0]
        assert param.uncertainty[1] == 0.1*self.param.uncertainty[1]

        param = self.param * -0.1
        assert param.value == -10.0
        assert param.uncertainty[0] == 0.1*self.param.uncertainty[1]
        assert param.uncertainty[1] == 0.1*self.param.uncertainty[0]
            
    def test__neg__(self):
        param = -self.param
        assert param.value == -100.0
        assert param.uncertainty == (10.0, 5.0)
        assert param.name == 'Epeak'
        assert param.units == 'keV'
        assert param.support.as_tuple() == (-np.inf, 0.0)

    def test__radd__(self):
        param = 50.0 + self.param
        assert param.value == 150.0
        assert param.uncertainty == self.param.uncertainty
        assert param.name == self.param.name
        assert param.units == self.param.units
        assert param.support == self.param.support
 
    def test__rmul__(self):
        param = 0.1 * self.param
        assert param.value == 10.0
        assert param.uncertainty[0] == 0.1*self.param.uncertainty[0]
        assert param.uncertainty[1] == 0.1*self.param.uncertainty[1]

        param = -0.1 * self.param
        assert param.value == -10.0
        assert param.uncertainty[0] == 0.1*self.param.uncertainty[1]
        assert param.uncertainty[1] == 0.1*self.param.uncertainty[0]

    def test__rsub__(self):
        param = 150.0 - self.param
        assert param.value == 50.0
        assert param.uncertainty == (10.0, 5.0)
        assert param.name == self.param.name
        assert param.units == self.param.units
    
    def test__str__(self):
        s = 'Epeak: 100.00 +10.00/-5.00 keV'
        assert str(self.param) == s
    
    def test__sub__(self):
        param = self.param - self.param
        assert param.value == 0.0
        assert np.isclose(param.uncertainty[0], 11.18, atol=1e-2) 
        assert np.isclose(param.uncertainty[1], 11.18, atol=1e-2)
        assert param.units == self.param.units
        
        param = self.param - 50.0
        assert param.value == 50.0
        assert param.uncertainty == self.param.uncertainty
        assert param.name == self.param.name
        assert param.units == self.param.units
        assert param.support == self.param.support

    def test__truediv__(self):
        param = self.param / self.param
        assert param.value == 1.0
        assert np.isclose(param.uncertainty[0], 0.1112, 0.01)
        assert np.isclose(param.uncertainty[1], 0.1112, 0.01)
        
        with self.assertRaises(ZeroDivisionError):
            param = self.param / Parameter(0.0, (10.0, 10.0))
        
        param = self.param / 10.0
        assert param.value == 10.0
        assert param.uncertainty[0] == 0.1*self.param.uncertainty[0]
        assert param.uncertainty[1] == 0.1*self.param.uncertainty[1]
        
        with self.assertRaises(ZeroDivisionError):
            param = self.param / 0.0

    def test__repr__(self):
        r = '<Parameter: Epeak>'
        assert repr(self.param) == r         


class TestParameterSymmetric(unittest.TestCase):

    def setUp(self):
        param_dict = {'value': 100.0,
                      'uncertainty': [10.0],
                      'name': 'Epeak',
                      'units': 'keV',
                      'support': (0.0, np.inf),
                      'fixed': True
        }
        self.param = Parameter.from_dict(param_dict)

    def test_is_fixed(self):
        assert self.param.is_fixed

    def test_is_symmetric(self):
        assert self.param.is_symmetric

    def test_mean_uncertainty(self):
        assert self.param.mean_uncertainty == 10.0

    def test_relative_uncertainty(self):
        assert self.param.relative_uncertainty == (0.10, 0.10)

    def test_uncertainty(self):
        assert self.param.uncertainty == (10.0, 10.0)

    def test_sample(self):
    
        test_vals = [103.0471708 ,  89.60015894, 107.50451196, 109.40564716,
                     80.48964811,  86.97820493, 101.27840403,  96.83757408,
                     99.83198842,  91.46956072]
        
        rng = np.random.default_rng(seed=42)
        samples = self.param.sample(size=10, rng=rng)
        assert np.allclose(samples, test_vals, atol=1e-8)
    
        # no seed
        samples = self.param.sample(size=10000)
        assert np.isclose(samples.mean(), 100.0, rtol=1e-2) 

    def test__str__(self):
        s = 'Epeak: 100.00 +/- 10.00 keV'
        assert str(self.param) == s


class TestParameterZero(unittest.TestCase):
    
    def setUp(self):
        self.param = Parameter(0.0, 1e-5, name='Alpha')
    
    def test_relative_uncertainty(self):
        assert self.param.relative_uncertainty == (np.inf, np.inf)

    def test__str__(self):
        s = 'Alpha: 0.00e+00 +/- 1.00e-05'
        assert str(self.param) == s

    
