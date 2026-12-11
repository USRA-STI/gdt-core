import unittest

import numpy as np
from gdt.core.data_primitives import TimeBins
from gdt.core.temporal import BayesianBlocksLightcurve, estimate_gaussian_uncertainty

from gdt.core.plot.lightcurve import Lightcurve

import matplotlib.pyplot as plt

nbins = 100
time_lo = np.arange(nbins, dtype=float)
time_hi = time_lo + 1.
time_mid = time_lo + .5
exposure = np.ones(nbins)
mean_counts = 100 + .1 * time_mid * time_mid  # Bkg
mean_counts[30:40] += 100
rng = np.random.default_rng(seed=123)  # Make test deterministic
counts = rng.poisson(mean_counts).astype(int)
lc = TimeBins(counts, time_lo, time_hi, exposure)

class TestBayesianBlocksLightcurve(unittest.TestCase):

    def test_compute_bayesian_blocks(self):

        bb_lc = BayesianBlocksLightcurve(lc)
        bb_lc.compute_bayesian_blocks()

        self.assertEqual(bb_lc.duration(1.), 9.0)
        self.assertEqual(bb_lc.signal_range.tstart, 30.0)
        self.assertEqual(bb_lc.signal_range.tstop, 40.0)

    def test_quantile_range(self):

        bb_lc = BayesianBlocksLightcurve(lc)
        bb_lc.compute_bayesian_blocks()

        tstart, tstop = bb_lc.quantile_range(1.)
        self.assertIsInstance(tstart, float)
        # cumulative counts are interpolated at the bin ends
        self.assertEqual((tstart, tstop), (31.0, 40.0))
        self.assertEqual(tstop - tstart, bb_lc.duration(1.))

        quantiles = [1., .9, .5]
        tstart, tstop = bb_lc.quantile_range(quantiles)
        self.assertEqual(tstart.shape, (3,))
        np.testing.assert_allclose(tstop - tstart, bb_lc.duration(quantiles))
        self.assertTrue(np.all(tstart >= 30.) and np.all(tstop <= 40.))

        tstart90, tstop90 = bb_lc.quantile_range(.9)
        self.assertAlmostEqual(tstop90 - tstart90, bb_lc.duration(.9))


def gaussian_grb_lc(seed, signal='short', sigma=40., dt=0.1, curvature=0.03):
    """
    Gaussian background (counts) with a curved trend plus a Poisson signal,
    30 s before and after the trigger at t = 0
    """
    rng = np.random.default_rng(seed)
    edges = np.round(np.arange(-30, 30 + dt / 2, dt), 6)
    lo, hi = edges[:-1], edges[1:]
    mid = (lo + hi) / 2
    exposure = np.full(lo.size, dt)

    bkg = (2000 + 5 * mid + curvature * mid**2) * dt

    if signal == 'short':
        sig = 3000 * dt * np.exp(-0.5 * ((mid - 0.3) / 0.15)**2)
    elif signal == 'truncated':
        sig = np.where(mid > 0, 3000 * dt * (1 - np.exp(-np.clip(mid, 0, None) / 2)), 0)
    else:
        sig = np.zeros(lo.size)

    counts = bkg + rng.normal(0, sigma, lo.size) + rng.poisson(sig)

    return TimeBins(counts, lo, hi, exposure), bkg


class TestEstimateGaussianUncertainty(unittest.TestCase):

    def test_mad(self):
        lc, _ = gaussian_grb_lc(0)
        sigma = estimate_gaussian_uncertainty(lc, 'mad')
        self.assertEqual(sigma.shape, (lc.size,))
        self.assertAlmostEqual(sigma[0], 40., delta=4.)

    def test_window(self):
        lc, _ = gaussian_grb_lc(0)
        sigma = estimate_gaussian_uncertainty(lc, 'window', time_range=(-30, -1), order=2)
        self.assertAlmostEqual(sigma[0], 40., delta=4.)

        with self.assertRaises(ValueError):
            estimate_gaussian_uncertainty(lc, 'window')

    def test_exposure_scaling(self):
        # White noise: the variance is proportional to the exposure
        rng = np.random.default_rng(1)
        n = 2000
        edges = np.arange(n + 1, dtype=float)
        exposure = np.where(np.arange(n) % 2 == 0, 1., 4.)
        counts = 100 * exposure + rng.normal(0, 10 * np.sqrt(exposure))
        lc = TimeBins(counts, edges[:-1], edges[1:], exposure)

        sigma = estimate_gaussian_uncertainty(lc, 'mad')
        self.assertAlmostEqual(sigma[0], 10., delta=1.)
        self.assertAlmostEqual(sigma[1], 20., delta=2.)


class TestBayesianBlocksLightcurveGaussian(unittest.TestCase):

    def get_bb(self, seed=0, signal='short', **kwargs):
        lc, bkg = gaussian_grb_lc(seed, signal)
        sigma = estimate_gaussian_uncertainty(lc, 'mad')
        lc = TimeBins(lc.counts, lc.lo_edges, lc.hi_edges, lc.exposure,
                      count_uncerts=sigma)
        bb = BayesianBlocksLightcurve(lc, likelihood='gaussian')
        bb.compute_bayesian_blocks(**kwargs)
        return bb, bkg

    def test_short_grb(self):
        for seed in range(3):
            bb, bkg = self.get_bb(seed, signal_range=(-1, 10), trigger_time=0.,
                                  min_significance=3)

            self.assertTrue(bb.contained)
            self.assertGreaterEqual(bb.signal_range.tstart, -0.2)
            self.assertLessEqual(bb.signal_range.tstop, 1.)
            self.assertAlmostEqual(bb.duration(.9), 0.4, delta=0.2)

            # Background within 3 sigma of the mean of the Gaussian noise
            self.assertLess(abs(np.mean(bb.bkg_counts - bkg)), 3 * 40 / np.sqrt(30))

    def test_no_initial_guess(self):
        bb, _ = self.get_bb(0)
        self.assertGreaterEqual(bb.signal_range.tstart, -0.2)
        self.assertLessEqual(bb.signal_range.tstop, 1.)

    def test_sigma(self):
        bb, _ = self.get_bb(0, refit_sigma=True, signal_poisson=True)

        # Rescaled sigma close to the input one
        self.assertAlmostEqual(np.mean(bb.sigma_bkg), 40, delta=4)

        # The Poisson variance of the signal is added within the signal
        start, stop = bb._signal_index_range()
        self.assertTrue(np.all(bb.sigma_total[start:stop] >= bb.sigma_bkg[start:stop]))
        self.assertGreater(np.max(bb.sigma_total - bb.sigma_bkg), 1)
        np.testing.assert_array_equal(bb.sigma_total[:start], bb.sigma_bkg[:start])

    def test_duration_error(self):
        bb, _ = self.get_bb(0, signal_range=(-1, 10))
        np.random.seed(0)
        err = bb.duration_error(.9, nsamples=5)
        self.assertEqual(np.shape(err), (2,))
        self.assertLess(err[0], 0)
        self.assertGreater(err[1], 0)

    def test_truncated_end(self):
        # Signal still bright at the end of the light curve
        for seed in range(3):
            for refit_sigma in (False, True):
                with self.assertNoLogs('gdt.core.temporal.bayesian_lc', 'WARNING'):
                    bb, _ = self.get_bb(seed, signal='truncated', truncated='end',
                                        refit_sigma=refit_sigma)
                self.assertFalse(bb.contained)
                self.assertEqual(bb.truncated, (False, True))
                self.assertEqual(bb.signal_range.tstop, 30.)
                self.assertLess(abs(bb.signal_range.tstart), 1.)
                self.assertEqual(bb._bb_args['truncated'], 'end')

                # Background fitted only before the signal
                self.assertTrue(all(tr.tstop <= bb.signal_range.tstart for tr in bb.bkg_times))

    def test_truncated_start(self):
        # Same light curve reversed in time: signal before the start
        lc, _ = gaussian_grb_lc(0, 'truncated')
        sigma = estimate_gaussian_uncertainty(lc, 'mad')
        lc = TimeBins(lc.counts[::-1], lc.lo_edges, lc.hi_edges, lc.exposure,
                      count_uncerts=sigma[::-1])
        bb = BayesianBlocksLightcurve(lc, likelihood='gaussian')
        bb.compute_bayesian_blocks(truncated='start', signal_range=(-30, 1))
        self.assertEqual(bb.truncated, (True, False))
        self.assertEqual(bb.signal_range.tstart, -30.)
        self.assertLess(abs(bb.signal_range.tstop), 1.)
        self.assertTrue(all(tr.tstart >= bb.signal_range.tstop for tr in bb.bkg_times))

    def test_truncated_warning(self):
        # A contained signal declared as truncated: the edge block is not significant
        with self.assertLogs('gdt.core.temporal.bayesian_lc', 'WARNING') as logs:
            bb, _ = self.get_bb(0, signal='short', truncated='end',
                                signal_range=(-1, 10))
        self.assertTrue(any('might not be truncated' in msg for msg in logs.output))
        self.assertEqual(bb.signal_range.tstop, 30.)

    def test_truncated_invalid(self):
        with self.assertRaises(ValueError):
            self.get_bb(0, truncated='both')

        # No background left on the opposite side
        with self.assertRaises(ValueError):
            self.get_bb(0, truncated='end', signal_range=(-40, 1))

    def test_not_truncated_by_default(self):
        bb, _ = self.get_bb(0, signal='truncated', trigger_time=0.)
        self.assertTrue(bb.contained)
        self.assertEqual(bb.truncated, (False, False))

    def test_time_offset(self):
        # Same result with large absolute times (e.g. mission elapsed time)
        lc, _ = gaussian_grb_lc(0)
        sigma = estimate_gaussian_uncertainty(lc, 'mad')

        ranges = []
        for t0 in (0., 5e8):
            lc_t0 = TimeBins(lc.counts, lc.lo_edges + t0, lc.hi_edges + t0, lc.exposure,
                             count_uncerts=sigma)
            bb = BayesianBlocksLightcurve(lc_t0, likelihood='gaussian')
            bb.compute_bayesian_blocks(signal_range=(t0 - 1, t0 + 10), trigger_time=t0)
            ranges.append((bb.signal_range.tstart - t0, bb.signal_range.tstop - t0))

        np.testing.assert_allclose(ranges[1], ranges[0], atol=1e-6)

    def test_zero_exposure_gap(self):
        # Bins without exposure are ignored, whatever their uncertainty
        lc, _ = gaussian_grb_lc(0)
        sigma = estimate_gaussian_uncertainty(lc, 'mad')
        exposure = lc.exposure.copy()
        counts = lc.counts.copy()
        exposure[100:110] = 0
        counts[100:110] = 0

        ranges = []
        for gap_sigma in (0., np.nan, np.inf):
            s = sigma.copy()
            s[exposure == 0] = gap_sigma
            lc_gap = TimeBins(counts, lc.lo_edges, lc.hi_edges, exposure, count_uncerts=s)
            bb = BayesianBlocksLightcurve(lc_gap, likelihood='gaussian')
            bb.compute_bayesian_blocks(signal_range=(-1, 10), min_significance=3)
            self.assertTrue(np.all(np.isfinite(bb.bb_significance)))
            ranges.append((bb.signal_range.tstart, bb.signal_range.tstop))

        self.assertEqual(ranges[0], ranges[1])
        self.assertEqual(ranges[0], ranges[2])
        self.assertGreaterEqual(ranges[0][0], -0.2)
        self.assertLessEqual(ranges[0][1], 1.)

        np.random.seed(0)
        err = bb.duration_error(.9, nsamples=3)
        self.assertTrue(np.all(np.isfinite(err)))

    def test_invalid(self):
        lc, _ = gaussian_grb_lc(0)

        # Poisson uncertainties of negative counts are not valid
        counts = lc.counts - 1000
        lc = TimeBins(counts, lc.lo_edges, lc.hi_edges, lc.exposure)
        with self.assertRaises(ValueError):
            BayesianBlocksLightcurve(lc, likelihood='gaussian')

        with self.assertRaises(ValueError):
            BayesianBlocksLightcurve(lc, likelihood='other')


class TestBayesianBlocksLightcurvePoissonCompatibility(unittest.TestCase):
    """
    The default (Poisson) behaviour must be the same as the original version
    """

    def no_signal_lc(self):
        rng = np.random.default_rng(7)
        edges = np.arange(201, dtype=float)
        return TimeBins(rng.poisson(np.full(200, 100.)), edges[:-1], edges[1:],
                        np.ones(200))

    def test_no_signal(self):
        # Fails in the first iteration, as before, keeping its state
        for signal_range in (None, (80., 120.)):
            bb = BayesianBlocksLightcurve(self.no_signal_lc())

            with self.assertRaises(RuntimeError):
                bb.compute_bayesian_blocks(signal_range=signal_range)

            self.assertEqual(bb._bkg_model._order, 0)

            if signal_range is None:
                self.assertIsNone(bb._signal_range)
            else:
                np.testing.assert_array_equal(bb._signal_range, signal_range)

    def test_bb_args(self):
        # Only the original arguments are stored when the new ones are not used
        bb_lc = BayesianBlocksLightcurve(lc)
        bb_lc.compute_bayesian_blocks(p0=0.05)
        self.assertEqual(set(bb_lc._bb_args),
                         {'p0', 'buffer_blocks', 'signal_range', 'max_iter'})

    def test_subclass_duration_error(self):
        # Subclasses with the original constructor signature still work
        class MyBayesianBlocksLightcurve(BayesianBlocksLightcurve):
            def __init__(self, lc):
                super().__init__(lc)

        rng = np.random.default_rng(8)
        mean_counts = np.full(200, 100.)
        mean_counts[80:100] += 300
        edges = np.arange(201, dtype=float)
        lc_bright = TimeBins(rng.poisson(mean_counts), edges[:-1], edges[1:], np.ones(200))

        bb_lc = MyBayesianBlocksLightcurve(lc_bright)
        bb_lc.compute_bayesian_blocks()

        np.random.seed(0)
        err = bb_lc.duration_error(1., nsamples=3)
        self.assertEqual(np.shape(err), (2,))


if __name__ == '__main__':
    unittest.main()
