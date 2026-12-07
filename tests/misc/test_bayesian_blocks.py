import unittest

import numpy as np

from gdt.core.data_primitives import TimeBins
from gdt.misc.bayesian_blocks import (bayesian_blocks, bayesian_blocks_gaussian,
                                      gaussian_ncp_prior)


def gaussian_lc(mean_counts, sigma, rng):
    n = mean_counts.size
    edges = np.arange(n + 1, dtype=float)
    counts = mean_counts + rng.normal(0, sigma, n)
    return TimeBins(counts, edges[:-1], edges[1:], np.ones(n),
                    count_uncerts=np.full(n, sigma))


class TestBayesianBlocksGaussian(unittest.TestCase):

    def test_step(self):
        rng = np.random.default_rng(0)
        mean = np.zeros(200)
        mean[80:120] = 20
        lc = gaussian_lc(mean, 5., rng)

        bb_index = bayesian_blocks_gaussian(lc, p0=0.05)

        np.testing.assert_array_equal(bb_index, [0, 80, 120, 200])

    def test_background(self):
        # The step is on top of a known (negative and varying) background
        rng = np.random.default_rng(1)
        bkg = -50 + 0.5 * np.arange(200)
        mean = bkg.copy()
        mean[80:120] += 20
        lc = gaussian_lc(mean, 5., rng)

        bb_index = bayesian_blocks_gaussian(lc, bkg_counts=bkg, p0=0.05)

        np.testing.assert_array_equal(bb_index, [0, 80, 120, 200])

    def test_zero_exposure(self):
        # Bins with zero exposure (and no valid uncertainty) are ignored
        rng = np.random.default_rng(2)
        mean = np.zeros(200)
        mean[80:120] = 20
        lc = gaussian_lc(mean, 5., rng)

        exposure = lc.exposure.copy()
        exposure[150:160] = 0
        sigma = lc.count_uncertainty.copy()
        sigma[150:160] = 0
        counts = lc.counts.copy()
        counts[150:160] = 1000
        lc = TimeBins(counts, lc.lo_edges, lc.hi_edges, exposure, count_uncerts=sigma)

        bb_index = bayesian_blocks_gaussian(lc, p0=0.05)

        np.testing.assert_array_equal(bb_index, [0, 80, 120, 200])

    def test_invalid_sigma(self):
        lc = gaussian_lc(np.zeros(10), 1., np.random.default_rng(3))
        lc = TimeBins(lc.counts, lc.lo_edges, lc.hi_edges, lc.exposure,
                      count_uncerts=np.zeros(10))

        with self.assertRaises(ValueError):
            bayesian_blocks_gaussian(lc)

    def test_false_positive_rate(self):
        # The calibrated prior should give approximately the requested
        # false positive rate on pure noise
        rng = np.random.default_rng(4)
        nsims = 400
        p0 = 0.1

        nfalse = 0
        for _ in range(nsims):
            lc = gaussian_lc(np.zeros(100), 3., rng)
            nfalse += bayesian_blocks_gaussian(lc, p0=p0).size > 2

        # Binomial 3-sigma interval around p0
        tol = 3 * np.sqrt(p0 * (1 - p0) / nsims)
        self.assertLess(abs(nfalse / nsims - p0), tol)

    def test_ncp_prior(self):
        # Monotonic: more bins or lower false positive rate need a stronger prior
        self.assertGreater(gaussian_ncp_prior(1000, 0.05), gaussian_ncp_prior(100, 0.05))
        self.assertGreater(gaussian_ncp_prior(100, 0.01), gaussian_ncp_prior(100, 0.05))

    def test_poisson_unchanged(self):
        # Poisson implementation still finds the same blocks
        rng = np.random.default_rng(5)
        mean = np.full(200, 50.)
        mean[80:120] = 150
        edges = np.arange(201, dtype=float)
        lc = TimeBins(rng.poisson(mean), edges[:-1], edges[1:], np.ones(200))

        np.testing.assert_array_equal(bayesian_blocks(lc, p0=0.05), [0, 80, 120, 200])


if __name__ == '__main__':
    unittest.main()
