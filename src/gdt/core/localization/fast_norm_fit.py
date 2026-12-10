"""Poisson normalization fit adapted from bc-tools (Copyright 2017 BurstCube).

The original MIT notice is included in NOTICE.
"""

from math import factorial
from operator import index

import numpy as np


def _inputs(data, bkg, unit_excess):
    arrays = [np.atleast_1d(np.asarray(a, dtype=float)).ravel() for a in (data, bkg, unit_excess)]
    if (not arrays[0].size or len({a.size for a in arrays}) != 1
            or any(np.any(a < 0) or not np.all(np.isfinite(a)) for a in arrays)):
        raise ValueError('data, bkg and unit_excess must have matching finite nonnegative counts')
    return arrays


def _ts(data, bkg, source, norm):
    """Twice the Poisson log likelihood ratio, stable for a small excess."""
    excess = np.asarray(norm)[..., None] * source
    mean = bkg + excess
    supported = (bkg > 0) & (data > 0)
    with np.errstate(divide='ignore', invalid='ignore'):
        ts = 2 * (np.sum(data[supported] * np.log1p(excess[..., supported] / bkg[supported]),
                         axis=-1) - excess.sum(axis=-1))
    if np.any((bkg == 0) & (data > 0)):
        # The null likelihood is zero. A positive alternative likelihood has
        # infinite TS. When both likelihoods vanish, their ratio is undefined.
        valid = np.all((data == 0) | (mean > 0), axis=-1)
        ts = np.where(valid, np.inf, np.nan)
    return np.where(np.any(mean < 0, axis=-1), np.nan, ts)


def _slope_and_ratio(data, bkg, source, norm):
    """Return the first TS derivative and s/(b + a*s) for higher derivatives."""
    mean = bkg + np.asarray(norm)[..., None] * source
    # An empty bin with zero mean contributes -s to the log-likelihood slope.
    ratio = np.divide(source, mean, out=np.zeros_like(mean), where=mean > 0)
    terms = np.where(mean > 0, (data - mean) * ratio, -source)
    singular = (mean == 0) & (data > 0) & (source > 0)
    return 2 * np.where(singular, np.inf, terms).sum(axis=-1), np.where(singular, np.inf, ratio)


def _derivative(data, ratio, order):
    return 2 * (-1)**(order - 1) * factorial(order - 1) * (data * ratio**order).sum(axis=-1)


class FastNormFit:
    """Fit a source normalization against known Poisson background counts.

    The expected counts are the sum of background and scaled source counts.
    The fit uses Newton iterations followed by a Halley correction.

    Args:
        max_iter (int, optional): Maximum Newton iterations. Default is 1000.
        conv_frac_tol (float, optional): Fractional tolerance on the normalization
            step. Default is 0.001.
        zero_ts_tol (float, optional): Tolerance for rounding a small negative test
            statistic to zero. Default is 1e-5.
        allow_negative (bool, optional): Use a signed Gaussian approximation for
            an underfluctuation. The default constrains the normalization to be nonnegative.
    """

    def __init__(self, max_iter=1000, conv_frac_tol=1e-3, zero_ts_tol=1e-5,
                 allow_negative=False):
        self.max_iter = index(max_iter)
        self.conv_frac_tol = float(conv_frac_tol)
        self.zero_ts_tol = float(zero_ts_tol)
        self.allow_negative = bool(allow_negative)
        if (self.max_iter < 1 or not np.isfinite(self.conv_frac_tol) or self.conv_frac_tol <= 0
                or not np.isfinite(self.zero_ts_tol) or self.zero_ts_tol < 0):
            raise ValueError('expected a positive iteration limit and valid finite tolerances')

    @staticmethod
    def ts(data, bkg, unit_excess, norm):
        """Evaluate twice the source-to-background log likelihood ratio.

        Args:
            data (array-like): Observed counts in independent measurement bins.
            bkg (array-like): Known background counts in the same bins.
            unit_excess (array-like): Expected source counts in each bin at unit normalization.
            norm (float or array-like): Source scale(s) at which to evaluate the statistic.

        Returns:
            float or numpy.ndarray: Test statistic at each requested normalization.
        """
        return _ts(*_inputs(data, bkg, unit_excess), norm)[()]

    @staticmethod
    def dts(data, bkg, unit_excess, norm, order=1):
        """Evaluate the derivative of the test statistic with respect to normalization.

        Args:
            data (array-like): Observed counts in independent measurement bins.
            bkg (array-like): Known background counts in the same bins.
            unit_excess (array-like): Expected source counts in each bin at unit normalization.
            norm (float or array-like): Source scale(s) at which to evaluate the statistic.
            order (int, optional): Positive derivative order. Default is 1.

        Returns:
            float or numpy.ndarray: Derivative at each requested normalization.
        """
        order = index(order)
        if order < 1:
            raise ValueError('derivative order must be positive')
        data, bkg, source = _inputs(data, bkg, unit_excess)
        slope, ratio = _slope_and_ratio(data, bkg, source, norm)
        result = slope if order == 1 else _derivative(data, ratio, order)
        invalid = np.any(bkg + np.asarray(norm)[..., None] * source < 0, axis=-1)
        return np.where(invalid, np.nan, result)[()]

    def solve(self, data, bkg, unit_excess):
        """Fit the source scale for a single direction.

        Args:
            data (array-like): Observed counts in independent measurement bins.
            bkg (array-like): Known background counts in the same bins.
            unit_excess (array-like): Expected source counts in each bin at unit normalization.

        Returns:
            tuple: Test statistic, fitted scale, uncertainty in the scale, and boolean
                failure flag. The uncertainty uses the local quadratic approximation.
                A flat response has undefined scale and uncertainty (NaN) and sets the
                failure flag. With finite null likelihood its test statistic is zero.
        """
        data, bkg, source = _inputs(data, bkg, unit_excess)
        ts, norm, error, failed = self._solve_rows(data, bkg, source[None, :])
        return float(ts[0]), float(norm[0]), float(error[0]), bool(failed[0])

    def _solve_rows(self, data, bkg, source):
        """Apply the same scalar iteration to many independent template rows."""
        # Work in comparable count units across directions. Rescaling a
        # template rescales the fitted amplitude and error inversely, while
        # leaving TS and the fractional convergence test unchanged.
        # Use a power of two so that an exactly balanced initial score stays
        # zero in binary arithmetic (an arbitrary divisor can change its sign).
        _, exponent = np.frexp(source.max(axis=1))
        factor = np.ldexp(1., exponent - 1)
        source = source / factor[:, None]
        rows = source.shape[0]
        norm = np.zeros(rows)
        error = np.full(rows, np.nan)
        ts = np.zeros(rows)
        null_excluded = (bkg == 0) & (data > 0)
        # A data bin with neither source nor background has zero likelihood
        # for every scale. An all-zero source is unidentifiable even if its
        # background-only likelihood is finite.
        impossible = np.any((source == 0) & null_excluded, axis=1)
        failed = impossible | ~np.any(source > 0, axis=1)
        norm[failed] = np.nan
        ts[impossible] = np.nan
        active = np.flatnonzero(~failed)
        if np.any(null_excluded):
            # The score is infinite at zero. For these channels its positive
            # term is sum(d)/a. This gives a strictly positive lower bound on
            # the maximum from which Newton still approaches it from below.
            norm[active] = data[null_excluded].sum() / source[active].sum(axis=1)
        else:
            slope, ratio = _slope_and_ratio(data, bkg, source[active], 0.)
            boundary = slope <= 0
            idx = active[boundary]
            g = slope[boundary]
            h = _derivative(data, ratio[boundary], 2)
            # Solve g*err + h*err**2/2 = -1 at the physical boundary. At
            # exactly zero slope this is sqrt(-2/h), with TS=norm=0.
            error[idx] = 2 / (np.sqrt(g*g - 2*h) - g)
            if self.allow_negative:
                negative = g < 0
                curved = negative & (h < 0)
                j = idx[curved]
                norm[j] = -g[curved] / h[curved]
                ts[j] = g[curved]**2 / (2*h[curved])
                error[j] = np.sqrt(-2 / h[curved])
                j = idx[negative & (h == 0)]
                failed[j] = True
                ts[j] = norm[j] = error[j] = np.nan
            active = active[~boundary]
        if active.size == 0:
            return ts, norm / factor, error / factor, failed

        interior = active
        for _ in range(self.max_iter):
            g, ratio = _slope_and_ratio(data, bkg, source[active], norm[active])
            h = _derivative(data, ratio, 2)
            step = -g / h
            norm[active] += step
            active = active[np.abs(step) > self.conv_frac_tol * norm[active]]
            if active.size == 0:
                break
        failed[active] = True

        # One Halley step corrects the remaining Newton truncation error.
        src = source[interior]
        g, ratio = _slope_and_ratio(data, bkg, src, norm[interior])
        h = _derivative(data, ratio, 2)
        third = _derivative(data, ratio, 3)
        norm[interior] -= 2 * g * h / (2*h*h - g*third)
        _, ratio = _slope_and_ratio(data, bkg, src, norm[interior])
        error[interior] = np.sqrt(-2 / _derivative(data, ratio, 2))
        fitted_ts = _ts(data, bkg, src, norm[interior])
        failed[interior] |= ((norm[interior] < 0) | (fitted_ts < -self.zero_ts_tol)
                             | ~np.isfinite(norm[interior]) | np.isnan(fitted_ts))
        ts[interior] = np.where((fitted_ts < 0) & (fitted_ts >= -self.zero_ts_tol), 0., fitted_ts)
        return ts, norm / factor, error / factor, failed
