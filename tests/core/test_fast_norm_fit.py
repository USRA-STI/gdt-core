import numpy as np
from numpy.testing import assert_allclose
import pytest
from scipy.optimize import brentq
from scipy.stats import poisson

from gdt.core.localization import FastNormFit, profile_likelihood


def test_derivatives_and_likelihood_ratio():
    data, bkg, source = np.array([4., 0., 12.]), np.array([3., 1., 7.]), np.array([.4, .5, 2.])
    scales = np.array([0., 1., 3.])
    mean = bkg + scales[:, None] * source
    reference = 2 * (poisson.logpmf(data, mean) - poisson.logpmf(data, bkg)).sum(axis=1)
    fitter = FastNormFit()
    assert_allclose(fitter.ts(data, bkg, source, scales), reference, atol=2e-14)
    assert_allclose(fitter.dts(data, bkg, source, scales), 2 * (data / mean * source - source).sum(axis=1))
    assert_allclose(fitter.dts(data, bkg, source, scales, 2), -2 * (data * (source/mean)**2).sum(axis=1))
    assert_allclose(fitter.dts(data, bkg, source, scales, 3), 4 * (data * (source/mean)**3).sum(axis=1))


@pytest.mark.parametrize('factor', [1e-100, 1., 1e100])
def test_newton_halley_solution_and_error_against_bracketed_score(factor):
    data, bkg, source = np.array([1., 4., 45.]), np.array([.5, 4., 12.]), np.array([.1, 2., 4.])
    root = brentq(lambda a: np.sum(source * (data / (bkg + a * source) - 1)), 0., 100.)
    mean = bkg + root * source
    reference_ts = 2 * (poisson.logpmf(data, mean) - poisson.logpmf(data, bkg)).sum()
    reference_error = 1 / np.sqrt(np.sum(data * (source / mean)**2))
    ts, norm, error, failed = FastNormFit().solve(data, bkg, factor * source)
    assert not failed
    assert_allclose([ts, factor * norm, factor * error], [reference_ts, root, reference_error], rtol=1e-9)


def test_halley_refines_a_single_newton_step():
    # With one channel, the Newton step from zero gives 4/3. The score is
    # a linear fraction, so a single final Halley step reaches the exact MLE.
    fit = FastNormFit(conv_frac_tol=2)
    ts, norm, error, failed = fit.solve([6], [2], [1])
    assert not failed
    assert_allclose([ts, norm, error], [2 * (6 * np.log(3) - 4), 4., np.sqrt(6)])


@pytest.mark.parametrize('negative', [False, True])
def test_identifiable_zero_score_returns_immediately(negative):
    # Mixed excess and deficit cancel at zero. Curvature still constrains the
    # amplitude. Even a single allowed Newton iteration must suffice.
    fit = FastNormFit(max_iter=1, allow_negative=negative)
    ts, norm, error, failed = fit.solve([0, 4], [1, 2], [1, 1])
    assert (ts, norm, failed) == (0., 0., False)
    assert error == pytest.approx(1.)

    # Dividing by the largest template value (5) would perturb this exact
    # cancellation. The fitted zero must agree with the public score at zero.
    data, bkg, source = [2, 6], [3, 5], [3, 5]
    assert fit.dts(data, bkg, source, 0.) == 0.
    ts, norm, error, failed = fit.solve(data, bkg, source)
    assert (ts, norm, failed) == (0., 0., False)
    assert error == pytest.approx(1 / np.sqrt(8))


def test_no_response_is_distinct_from_a_measured_zero():
    ts, norm, error, failed = FastNormFit().solve([3], [3], [0])
    assert ts == 0. and np.isnan(norm) and np.isnan(error) and failed
    ts, norm, error, failed = FastNormFit().solve([3], [3], [1])
    assert (ts, norm, failed) == (0., 0., False)
    assert error == pytest.approx(np.sqrt(3.))


def test_underfluctuation_and_iteration_status():
    constrained = FastNormFit()
    assert constrained.solve([0], [10], [2]) == (0., 0., .25, False)
    ts, norm, error, failed = FastNormFit(allow_negative=True).solve([8], [10], [1])
    assert not failed
    assert_allclose([ts, norm, error], [-.5, -2.5, np.sqrt(12.5)])
    assert FastNormFit(max_iter=1).solve([100], [1], [1])[-1]


def test_zero_background_and_impossible_directions():
    # One direction can explain the count in the background-free channel.
    # Fit the same row independently by solving its absolute-likelihood score.
    data, bkg = np.array([7., 16., 0.]), np.array([0., 9., 0.])
    source = np.array([3., 5., 2.])
    root = brentq(lambda a: np.sum(source * (data / (bkg + a*source) - 1)), .001, 20.)
    ts, norm, error, failed = FastNormFit().solve(data, bkg, source)
    assert not failed and ts == np.inf
    assert_allclose(norm, root)
    assert np.isfinite(error)
    templates = {'D': [source, [0., 3., 2.], [0., 0., 0.]]}
    ll, null, scales = profile_likelihood(templates, {'D': data}, {'D': bkg})
    assert null == -np.inf
    assert_allclose(ll, [poisson.logpmf(data, bkg + root * source).sum(), -np.inf, -np.inf])
    assert_allclose(scales, [root, np.nan, np.nan])
