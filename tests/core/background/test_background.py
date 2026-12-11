#
#     Authors: William Cleveland (USRA),
#              Adam Goldstein (USRA) and
#              Daniel Kocevski (NASA)
#
#     Portions of the code are Copyright 2020 William Cleveland and
#     Adam Goldstein, Universities Space Research Association
#     All rights reserved.
#
#     Written for the Fermi Gamma-ray Burst Monitor (Fermi-GBM)
#
#     This program is free software: you can redistribute it and/or modify
#     it under the terms of the GNU General Public License as published by
#     the Free Software Foundation, either version 3 of the License, or
#     (at your option) any later version.
#
#     This program is distributed in the hope that it will be useful,
#     but WITHOUT ANY WARRANTY; without even the implied warranty of
#     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#     GNU General Public License for more details.
#
#     You should have received a copy of the GNU General Public License
#     along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
import os
import numpy as np
from unittest import TestCase

from gdt.core.background.binned import Polynomial, PolynomialGaussian, RoboLowess
from gdt.core.background.unbinned import NaivePoisson
from gdt.core.background.primitives import BackgroundRates, BackgroundSpectrum
from gdt.core.phaii import Phaii

class TestPolynomialBackground(TestCase):
    counts = np.array([[78.0, 58.0, 40.0, 26.0, 14.0, 6.0, 2.0, 0.0, 2.0, 6.0],
                       [6.0, 2.0, 0.0, 2.0, 6.0, 14.0, 26.0, 40.0, 58.0, 78.0]]).T
    exposure = np.array([2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0])
    edges = np.array([-10.0, -8.0, -6.0, -4.0, -2.0, 0.0, 2.0, 4.0, 6.0, 8.0, 10.0])
    tstart = edges[:-1]
    tstop = edges[1:]
    
    vals = np.array([[39.0, 29.0, 20.0, 13.0, 7.0, 3.0, 1.0, 0.0, 1.0, 3.0], 
                     [3.0, 1.0, 0.0, 1.0, 3.0, 7.0, 13.0, 20.0, 29.0, 39.0]]).T
    
    def test_fit(self): 
        bkgd = Polynomial(self.counts, self.tstart, self.tstop, self.exposure)
        bkgd.fit(order=2)
        self.assertEqual(bkgd.statistic_name, 'chisq')
        self.assertCountEqual(bkgd.dof, np.array([6, 6]))
        self.assertAlmostEqual(bkgd.statistic[0], 0.23, delta=0.01)
        self.assertAlmostEqual(bkgd.statistic[1], 0.23, delta=0.01)
    
    def test_interpolate(self):
        bkgd = Polynomial(self.counts, self.tstart, self.tstop, self.exposure)
        bkgd.fit(order=2)
        rates, rate_uncert = bkgd.interpolate(self.tstart, self.tstop)
        for i in range(10):
            self.assertAlmostEqual(rates[i,0], self.vals[i,0], delta=0.5)
            self.assertAlmostEqual(rates[i,1], self.vals[i,1], delta=0.5)
    

class TestNaivePoissonBackground(TestCase):
    times = [np.array([0., 1.14, 1.22, 1.28, 1.76, 3.45, 4.29, 4.78, 4.75, 5.42,
                      5.97, 7.40, 7.61, 7.98, 8.10, 8.16, 10.18, 10.13, 
                      13.22, 14.03])]*2
    
    def test_fit(self):
        bkgd = NaivePoisson(self.times)
        bkgd.fit(window_width=5.0, fast=True)
        bkgd.fit(window_width=5.0, fast=False)
    
    def test_interpolate(self):
        bkgd = NaivePoisson(self.times)
        bkgd.fit(window_width=5.0, fast=True)
        x = np.linspace(0.0, 14.0, 15)
        rates, uncert = bkgd.interpolate(x[:-1], x[1:])
        for i in range(14):
            self.assertAlmostEqual(rates[i,0], 1.0, delta=2.)
            self.assertAlmostEqual(rates[i,1], 1.0, delta=2.)

        bkgd.fit(window_width=5.0, fast=False)
        x = np.linspace(0.0, 14.0, 15)
        rates, uncert = bkgd.interpolate(x[:-1], x[1:])
        for i in range(14):
            self.assertAlmostEqual(rates[i,0], 1.0, delta=2.)
            self.assertAlmostEqual(rates[i,1], 1.0, delta=2.)

class TestRoboLowessBackground(TestCase):
    edges = np.linspace(-6.0, 6.0, 13)
    tstart = edges[:-1]
    tstop = edges[1:]
    exposure = np.full(tstart.size, 1.0)

    counts = np.linspace(10.0, 20.0, tstart.size).reshape(-1, 1)

    def test_fit(self):
        bkgd = RoboLowess(self.counts, self.tstart, self.tstop, self.exposure)
        bkgd.fit()

        self.assertEqual(bkgd.statistic_name, 'chisq')
        self.assertEqual(bkgd.dof.shape, (1,))
        self.assertEqual(bkgd.statistic.shape, (1,))
        self.assertTrue(np.all(np.isfinite(bkgd.statistic)))

    def test_interpolate(self):
        bkgd = RoboLowess(self.counts, self.tstart, self.tstop, self.exposure)
        bkgd.fit()

        rates, rate_uncert = bkgd.interpolate(self.tstart, self.tstop)
        self.assertEqual(rates.shape, self.counts.shape)
        self.assertEqual(rate_uncert.shape, self.counts.shape)
        self.assertTrue(np.allclose(rates, bkgd._backgrounds, rtol=1e-6, atol=1e-6))
        self.assertTrue(np.all(rate_uncert == 0.0))


class TestPolynomialGaussianBackground(TestCase):

    def setUp(self):
        self.cls = PolynomialGaussian

        rng = np.random.default_rng(0)
        edges = np.arange(201) * 0.5
        self.tstart = edges[:-1]
        self.tstop = edges[1:]
        self.exposure = np.full(200, 0.5)
        self.coeff = np.array([-100., 2., -0.03])  # negative rates are allowed
        centroids = (self.tstart + self.tstop) / 2
        rate = self.coeff[0] + self.coeff[1] * centroids + self.coeff[2] * centroids**2
        self.sigma = 4.
        self.counts = (rate * self.exposure + rng.normal(0, self.sigma, 200))[:, np.newaxis]

    def test_fit(self):
        bkgd = self.cls(self.counts, self.tstart.copy(), self.tstop.copy(),
                        self.exposure, np.full(200, self.sigma))
        rate, uncert = bkgd.fit(order=2)

        self.assertEqual(rate.shape, (200, 1))
        self.assertEqual(uncert.shape, (200, 1))

        # Model compatible with the true rate (within 4 sigma) in each bin
        centroids = (self.tstart + self.tstop) / 2
        true_rate = (self.coeff[0] + self.coeff[1] * centroids
                     + self.coeff[2] * centroids**2)
        self.assertTrue(np.all(np.abs(rate[:, 0] - true_rate) < 4 * uncert[:, 0]))

        # Good fit
        self.assertEqual(bkgd.dof[0], 197)
        self.assertAlmostEqual(bkgd.statistic[0] / bkgd.dof[0], 1, delta=0.3)

    def test_uncertainty_scaling(self):
        # Scaling the uncertainties does not change the fit, only its covariance
        bkgd1 = self.cls(self.counts, self.tstart.copy(), self.tstop.copy(),
                         self.exposure, np.full(200, self.sigma))
        bkgd1.fit(order=1)
        bkgd2 = self.cls(self.counts, self.tstart.copy(), self.tstop.copy(),
                         self.exposure, np.full(200, 2 * self.sigma))
        bkgd2.fit(order=1)

        np.testing.assert_allclose(bkgd1._coeff, bkgd2._coeff)
        np.testing.assert_allclose(4 * bkgd1._covar, bkgd2._covar)
        self.assertAlmostEqual(bkgd1.statistic[0], 4 * bkgd2.statistic[0])

    def test_interpolate(self):
        bkgd = self.cls(self.counts, self.tstart.copy(), self.tstop.copy(),
                        self.exposure, np.full(200, self.sigma))
        bkgd.fit(order=2)
        rate, uncert = bkgd.interpolate(np.array([10.]), np.array([11.]))
        self.assertEqual(rate.shape, (1, 1))
        self.assertTrue(np.all(uncert > 0))

    def test_too_few_bins(self):
        bkgd = self.cls(self.counts[:2], self.tstart[:2].copy(), self.tstop[:2].copy(),
                        self.exposure[:2], np.full(2, self.sigma))
        with self.assertRaises(RuntimeError):
            bkgd.fit(order=2)

    def test_time_offset(self):
        # Large absolute times (e.g. mission elapsed time) give the same model
        bkgd = self.cls(self.counts, self.tstart.copy(), self.tstop.copy(),
                        self.exposure, np.full(200, self.sigma))
        rate, uncert = bkgd.fit(order=2)

        t0 = 5e8
        tstart, tstop = self.tstart + t0, self.tstop + t0
        tstart_input, tstop_input = tstart.copy(), tstop.copy()
        bkgd_t0 = self.cls(self.counts, tstart, tstop, self.exposure,
                           np.full(200, self.sigma))
        rate_t0, uncert_t0 = bkgd_t0.fit(order=2)

        np.testing.assert_allclose(rate_t0, rate, rtol=1e-6, atol=1e-6)
        np.testing.assert_allclose(uncert_t0, uncert, rtol=1e-4)

        # The input arrays are not modified
        np.testing.assert_array_equal(tstart, tstart_input)
        np.testing.assert_array_equal(tstop, tstop_input)


if __name__ == '__main__':
    unittest.main()
      
        
        