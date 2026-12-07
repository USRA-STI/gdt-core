import logging
logger = logging.getLogger(__name__)

import warnings

from gdt.core.data_primitives import TimeRange, TimeBins
from gdt.core.background.binned import Polynomial, PolynomialGaussian
from gdt.core.binning.binned import rebin_by_time, rebin_by_edge_index
from gdt.misc.bayesian_blocks import bayesian_blocks, bayesian_blocks_gaussian

import matplotlib.pyplot as plt

from copy import copy

import numpy as np

from scipy.signal import peak_prominences, argrelmax

_LIKELIHOODS = ('poisson', 'gaussian')

# Defaults of the options added to compute_bayesian_blocks() after the original
# version. They are stored in _bb_args (and passed again in duration_error())
# only if they differ from these values, so existing code sees no change.
_NEW_ARGS_DEFAULTS = {'max_order': 2,
                      'min_bkg_side': None,
                      'min_significance': None,
                      'trigger_time': None,
                      'allow_truncated': False,
                      'truncation_significance': 5.,
                      'signal_poisson': True,
                      'refit_sigma': False}

# Minimum BIC improvement required to consider the signal truncated
# (strong evidence, Kass & Raftery 1995)
_TRUNCATION_BIC_MARGIN = 10.


class _NoSignalError(RuntimeError):
    """
    No signal peak was found. Carries the state of the last iteration.
    """
    def __init__(self, state):
        super().__init__("Could not identify signal.")
        self.state = state


def estimate_gaussian_uncertainty(lc, method = 'mad', time_range = None, order = 1):
    """
    Estimate the 1-sigma Gaussian noise of the counts in each bin of a light curve.

    The noise is assumed to be white, with a variance proportional to the
    exposure, i.e. :math:`\\sigma_n = \\sigma_0 \\sqrt{e_n}`. For a light curve
    with constant exposure this is the same value for all bins.

    The result can be used to construct a light curve for
    :class:`BayesianBlocksLightcurve` with ``likelihood = 'gaussian'``::

        sigma = estimate_gaussian_uncertainty(lc)
        lc = TimeBins(lc.counts, lc.lo_edges, lc.hi_edges, lc.exposure,
                      count_uncerts = sigma)

    Args:
        lc (TimeBins): Light curve
        method (str):

            * ``'mad'`` (default): robust estimation from the median absolute
              deviation of the differences between adjacent bins. It is
              insensitive to slow background trends and to a transient covering
              a minority of the bins, so it can be used on the full light curve.
            * ``'window'``: fit a polynomial of order ``order`` to the rates within
              ``time_range`` and use the standard deviation of the residuals.
              ``time_range`` should contain only background.

        time_range (tuple): (tstart, tstop) of the data used for the estimation.
            Required for ``'window'``. Default for ``'mad'``: full light curve.
        order (int): Polynomial order for the ``'window'`` method.

    Return:
        array: Uncertainty for each bin of ``lc``. Zero for bins with zero exposure.
    """

    if time_range is None:
        if method == 'window':
            raise ValueError("time_range is required for the 'window' method")
        lc_est = lc
    else:
        lc_est = lc.slice(*time_range)

    exposure = np.asarray(lc_est.exposure, dtype = float)
    valid = exposure > 0
    rates = lc_est.counts[valid] / exposure[valid]
    exposure = exposure[valid]

    if method == 'mad':

        if rates.size < 3:
            raise ValueError("Not enough bins to estimate the uncertainty")

        # Var(r_n) = sigma_0^2 / e_n
        diff = np.diff(rates) / np.sqrt(1 / exposure[1:] + 1 / exposure[:-1])

        sigma0 = 1.4826 * np.median(np.abs(diff - np.median(diff)))

    elif method == 'window':

        if rates.size <= order + 1:
            raise ValueError("Not enough bins in time_range to fit a "
                             f"polynomial of order {order}")

        times = lc_est.centroids[valid]
        times = times - np.mean(times)

        coeff = np.polyfit(times, rates, order, w = np.sqrt(exposure))
        residuals = rates - np.polyval(coeff, times)

        sigma0 = np.sqrt(np.sum(exposure * residuals**2) / (rates.size - order - 1))

    else:
        raise ValueError(f"Unknown method '{method}'. Use 'mad' or 'window'.")

    if not np.isfinite(sigma0) or sigma0 <= 0:
        raise RuntimeError("Could not estimate the uncertainty (result is zero "
                           "or not finite)")

    return sigma0 * np.sqrt(np.clip(lc.exposure, 0, None))


class BayesianBlocksLightcurve:
    """
    Get Bayesian blocks from a light curve while simultanously
    fitting the background and finding the signal time range.

    .. note::
       Call the method ``compute_bayesian_blocks()`` manually if you need
       to adjust any parameter of the algorithm. Otherwise it will be called with
       default parameters.

    Two likelihoods are supported:

    * ``'poisson'`` (default): the counts follow Poisson statistics.
    * ``'gaussian'``: the background counts have Gaussian noise, with 1-sigma
      uncertainties given by the ``count_uncerts`` of the light curve (see
      :func:`estimate_gaussian_uncertainty`). The signal can optionally add its
      own Poisson variance (see ``signal_poisson`` in
      :meth:`compute_bayesian_blocks`). The Bayesian blocks represent a
      constant excess rate on top of the fitted background.

    Args:
        lc (TimeBins): Light curve
        likelihood (str): ``'poisson'`` or ``'gaussian'``
    """

    def __init__(self, lc, likelihood = 'poisson'):

        if likelihood not in _LIKELIHOODS:
            raise ValueError(f"Unknown likelihood '{likelihood}'. "
                             f"Use one of {_LIKELIHOODS}")

        if likelihood == 'gaussian':
            sigma = np.asarray(lc.count_uncertainty, dtype = float)
            valid = lc.exposure > 0
            if np.any(~np.isfinite(sigma[valid])) or np.any(sigma[valid] <= 0):
                raise ValueError("The Gaussian likelihood needs finite and positive "
                                 "count_uncerts for all bins with non-zero exposure. "
                                 "See estimate_gaussian_uncertainty().")

        self._lc = lc
        self._likelihood = likelihood

        self._lc_bayes = None
        self._lc_bb_index = None
        self._lc_bkg_counts = None
        self._bkg_times = None
        self._bkg_model = None
        self._signal_range = None
        self._truncated = (False, False)
        self._sigma_bkg = None
        self._sigma_total = None
        self._bb_significance = None

        self._bb_args = None

    @property
    def lightcurve(self):
        """
        Get light curve

        Return:
            TimeBins
        """

        return self._lc

    @property
    def likelihood(self):
        """
        Likelihood used: ``'poisson'`` or ``'gaussian'``

        Return:
            str
        """
        return self._likelihood

    def compute_bayesian_blocks(self,
                                p0 = 0.05,
                                buffer_blocks = 5,
                                signal_range = None,
                                max_iter = 100,
                                max_order = 2,
                                min_bkg_side = None,
                                min_significance = None,
                                trigger_time = None,
                                allow_truncated = False,
                                truncation_significance = 5.,
                                signal_poisson = True,
                                refit_sigma = False):

        """
        Bayesian blocks with iterative background fitting

        Args:
            p0 (float): False alarm probability for bayesian blocks algorithm
            buffer_blocks (int): Define the exclusion zone around the signal
                to compute the background in multiple of the size of the first and last
                bayesian block that are part of the signal
            signal_range (TimeRange): Optional: provide a first guess for the time range
              that contained the signal.
            max_iter (int): Maximum number of iterations.
            max_order (int): Maximum order of the background polynomial. The order
                increases by one at each iteration, starting from 0, up to this value.
            min_bkg_side (float): Optional. If the background interval before or
                after the signal is shorter than this duration, the background
                polynomial order is limited to 1, since a short interval cannot
                constrain the curvature.
            min_significance (float): Optional. Discard the peaks of the Bayesian blocks
                whose excess over the background is less significant than this
                number of sigmas. Use it to avoid that noise fluctuations far from
                the signal widen the signal range.
            trigger_time (float): Optional. Time of the trigger. If all peaks are
                discarded by ``min_significance``, the one closest to the trigger is
                kept. A warning is issued if the signal range does not contain
                the trigger time.
            allow_truncated (bool): Allow the signal to extend beyond the beginning or
                the end of the light curve. Otherwise, the first and last Bayesian blocks
                are always considered background. If True, the algorithm also runs
                assuming that the signal is truncated at the start or at the end,
                fitting the background only on the opposite side (order <= 1), and
                keeps the hypothesis with the lowest Bayesian information criterion (BIC).
                Since a truncated signal can be degenerate with a curved background,
                a truncated hypothesis needs a BIC lower by at least 10 (strong evidence),
                and the edge block must be more
                significant than ``truncation_significance`` with respect to the
                extrapolated background. If the signal is truncated, the durations
                are lower limits. See ``contained``.

                .. warning::
                   A truncated signal is degenerate with a background that changes
                   on the truncated side, so the detection is only reliable if the
                   background is well described by a polynomial of order <= 1
                   (``max_order = 1``). With higher orders, a short background
                   interval on the truncated side lets the polynomial absorb
                   the signal, and the signal is considered contained.
            truncation_significance (float): See ``allow_truncated``.
            signal_poisson (bool): Gaussian likelihood only. Add the Poisson variance
                of the signal counts, estimated from the Bayesian blocks of the
                previous iteration, to the Gaussian background variance.
            refit_sigma (bool): Gaussian likelihood only. At each iteration, rescale
                the input uncertainties by sqrt(chi2/dof) of the background fit.

        Return:
           bb_index (array): Identified bayesian blocks, corresponding to indices of the ligh curve bins
           lc_bayes (TimeBins): Lightcurve bins in resulting bayesian blocks

        """

        self._bb_args = {'p0':p0,
                         'buffer_blocks':buffer_blocks,
                         'signal_range':signal_range,
                         'max_iter':max_iter}

        new_args = {'max_order':max_order,
                    'min_bkg_side':min_bkg_side,
                    'min_significance':min_significance,
                    'trigger_time':trigger_time,
                    'allow_truncated':allow_truncated,
                    'truncation_significance':truncation_significance,
                    'signal_poisson':signal_poisson,
                    'refit_sigma':refit_sigma}

        self._bb_args.update({key:value for key,value in new_args.items()
                              if value != _NEW_ARGS_DEFAULTS[key]})

        # Standarize input
        lc = self.lightcurve

        if signal_range is None:
            bkg_times = [(lc.range[0], lc.range[-1])]
        else:
            if len(signal_range) != 2:
                raise ValueError("Wrong signal_range shape.")

            signal_range = np.sort(signal_range)

            bkg_times = [(lc.range[0], signal_range[0]),
                         (signal_range[-1], lc.range[-1])]

            # The initial guess might extend beyond the light curve
            bkg_times = [(ti, tf) for ti, tf in bkg_times if tf > ti]

            if len(bkg_times) == 0:
                raise ValueError("signal_range covers the whole light curve")

        iter_args = dict(p0 = p0,
                         buffer_blocks = buffer_blocks,
                         max_iter = max_iter,
                         max_order = max_order,
                         min_bkg_side = min_bkg_side,
                         min_significance = min_significance,
                         trigger_time = trigger_time,
                         signal_poisson = signal_poisson,
                         refit_sigma = refit_sigma)

        # Hypotheses: (truncated at start, truncated at end)
        hypotheses = [(False, False)]

        if allow_truncated:
            hypotheses += [(False, True), (True, False)]

        results = []
        failed_state = None

        for truncated in hypotheses:

            if not any(truncated):
                init_bkg_times = bkg_times
            elif truncated[1]:
                # Only the background before the signal
                init_bkg_times = [bkg_times[0]]
            else:
                # Only the background after the signal
                init_bkg_times = [bkg_times[-1]]

            try:
                results += [self._iterate(init_bkg_times, truncated, signal_range, **iter_args)]
            except _NoSignalError as e:
                if failed_state is None:
                    failed_state = e.state
            except (RuntimeError, ValueError, IndexError, np.linalg.LinAlgError) as e:
                if not any(truncated):
                    raise
                # A truncated hypothesis that cannot be evaluated is just discarded
                logger.debug(f"Truncated hypothesis {truncated} failed: {e!r}")

        # Select hypothesis
        candidates = [res for res in results
                      if not any(res['truncated']) or
                      self._edge_significance(res) > truncation_significance]

        if len(candidates) == 0:

            if failed_state is None:
                # Only truncated hypotheses converged, but not significant
                failed_state = results[0]

            self._set_state(failed_state)

            raise RuntimeError("Could not identify signal. Try with a different "
                               "false positive rate or signal range initial guess.")

        best = candidates[0]

        if len(candidates) > 1:
            # A truncated signal can be degenerate with a curved background.
            # Prefer the contained hypothesis unless there is strong evidence
            # against it.
            bic = [self._bic(res) + (0 if any(res['truncated']) else -_TRUNCATION_BIC_MARGIN)
                   for res in candidates]
            best = candidates[np.argmin(bic)]

        # Cache
        self._set_state(best)

        signal_range = best['signal_range']

        if not self.contained:
            logger.warning("The signal is not fully contained in the light curve. "
                           "Durations are lower limits.")

        if (trigger_time is not None and
            not (signal_range[0] <= trigger_time <= signal_range[1])):
            logger.warning(f"The identified signal range {signal_range} does not "
                           f"contain the trigger time {trigger_time}.")

    def _set_state(self, state):
        """
        Cache the result of one hypothesis
        """
        self._signal_range = state['signal_range']
        self._bkg_times = state['bkg_times']
        self._bkg_model = state['bkg_model']
        self._lc_bkg_counts = state['bkg_counts']
        self._lc_bb_index = state['bb_index']
        self._lc_bayes = state['lc_bayes']
        self._truncated = state['truncated']
        self._sigma_bkg = state['sigma_bkg']
        self._sigma_total = state['sigma_total']
        self._bb_significance = state['bb_significance']

    def _iterate(self, bkg_times, truncated, signal_range, p0, buffer_blocks, max_iter, max_order,
                 min_bkg_side, min_significance, trigger_time, signal_poisson,
                 refit_sigma):
        """
        Iterative background fitting and Bayesian blocks, for a given hypothesis
        about the signal being truncated at the (start, end) of the light curve,
        starting from the initial guess ``signal_range`` (can be None).
        See ``compute_bayesian_blocks()``

        Return:
            dict: State after convergence
        """

        lc = self.lightcurve
        gaussian = self._likelihood == 'gaussian'

        # Gaussian noise and signal counts. The latter are used to add the
        # Poisson variance of the signal.
        if gaussian:
            # Bins without exposure carry no information. Their uncertainty
            # might be NaN or inf, which would propagate to the block sums.
            sigma_input = np.where(lc.exposure > 0,
                                   np.asarray(lc.count_uncertainty, dtype = float), 0.)
        else:
            sigma_input = None

        sigma_scale = 1.
        sigma_bkg = sigma_input
        sigma_total = sigma_input
        signal_counts = np.zeros(lc.size)

        # Iterative method
        previous_bkg_times = []

        for i in range(max_iter):

            # ---- Fit bkg ------
            max_order_i = max_order

            if any(truncated):
                # Extrapolation. Higher orders diverge quickly.
                max_order_i = min(max_order_i, 1)

            if (min_bkg_side is not None and len(bkg_times) == 2 and
                min(tf - ti for ti, tf in bkg_times) < min_bkg_side):
                max_order_i = min(max_order_i, 1)

            order = min(max_order_i, i)

            bkg_model, sigma_scale = self._fit_background(bkg_times, order, refit_sigma)

            if gaussian:
                sigma_bkg = sigma_scale * sigma_input

            bkg_rate, bkg_rate_err = bkg_model.interpolate(lc.lo_edges, lc.hi_edges)

            bkg_counts = bkg_rate.flatten() * lc.exposure

            # ---- Bayesian blocks --------

            if gaussian:

                if signal_poisson:
                    sigma_total = np.sqrt(sigma_bkg**2 + signal_counts)
                else:
                    sigma_total = sigma_bkg

                lc_sigma = TimeBins(counts = lc.counts,
                                    lo_edges = lc.lo_edges,
                                    hi_edges = lc.hi_edges,
                                    exposure = lc.exposure,
                                    count_uncerts = sigma_total)

                bb_index = bayesian_blocks_gaussian(lc_sigma, bkg_counts, p0 = p0)

            else:
                # Make effective time bin ~bkg rate so the effective rate is
                # constant (homogeneous poisson process)
                # Same as Giacomo's "trick" in 3ML
                # https://github.com/threeML/threeML/blob/e31db70daf8777ce12be7aa694b21efc3f15dae0/threeML/utils/bayesian_blocks.py#L171

                lc_eff = TimeBins(counts = lc.counts,
                                  lo_edges = lc.lo_edges,
                                  hi_edges = lc.hi_edges,
                                  exposure = bkg_counts)

                bb_index = bayesian_blocks(lc_eff, p0 = p0)

            lc_bayes = lc.rebin(rebin_by_edge_index, bb_index)

            lc_bkg_sub = TimeBins(lc.counts - bkg_counts, lc.lo_edges, lc.hi_edges, lc.exposure,
                                  count_uncerts = lc.count_uncertainty)
            lc_bayes_bkg_sub = lc_bkg_sub.rebin(rebin_by_edge_index, bb_index)

            bb_significance = self._block_significance(lc_bayes_bkg_sub.counts, bb_index,
                                                       self._null_variance(bkg_counts, sigma_bkg))

            state = dict(signal_range = signal_range,
                         bkg_times = bkg_times,
                         bkg_model = bkg_model,
                         bkg_counts = bkg_counts,
                         bb_index = bb_index,
                         lc_bayes = lc_bayes,
                         truncated = truncated,
                         sigma_bkg = sigma_bkg,
                         sigma_total = sigma_total,
                         bb_significance = bb_significance,
                         order = order)

            # ----- Find peaks ----
            bb_rates = lc_bayes_bkg_sub.rates

            peaks = argrelmax(bb_rates)[0]

            if bb_rates.size > 1:
                # If truncated, the signal might peak before the start or after the end
                edge_peaks = []
                if truncated[0] and bb_rates[0] > bb_rates[1]:
                    edge_peaks += [0]
                if truncated[1] and bb_rates[-1] > bb_rates[-2]:
                    edge_peaks += [bb_rates.size - 1]
                if len(edge_peaks) > 0:
                    peaks = np.sort(np.append(peaks, edge_peaks)).astype(int)

            if min_significance is not None and len(peaks) > 0:
                good_peaks = peaks[bb_significance[peaks] >= min_significance]

                if len(good_peaks) == 0 and trigger_time is not None:
                    # Keep the peak closest to the trigger
                    peak_times = lc_bayes.centroids[peaks]
                    good_peaks = peaks[[np.argmin(np.abs(peak_times - trigger_time))]]
                    logger.info("No peak above the minimum significance. "
                                "Using the one closest to the trigger time.")

                peaks = good_peaks

            if len(peaks) == 0:
                # Need least 1 peak

                if gaussian and order < max_order_i and i < max_iter - 1:
                    # A strong background trend can hide the signal for low
                    # polynomial orders. Try again with a higher order.
                    # (Not done for the Poisson likelihood, to keep its original behaviour)
                    continue

                raise _NoSignalError(state)

            with warnings.catch_warnings():
                # Edge peaks have zero prominence on the edge side
                warnings.simplefilter('ignore')
                _, left_base, right_base = peak_prominences(bb_rates, peaks)

            # Start and end of signal based on peaks, in histogram bins
            leftmost_base = np.min(left_base)
            rightmost_base = np.max(right_base)

            new_start_signal = bb_index[leftmost_base + 1]
            new_stop_signal = bb_index[rightmost_base]

            if truncated[0]:
                new_start_signal = 0
            if truncated[1]:
                new_stop_signal = lc.size

            signal_tstart = lc.lo_edges[new_start_signal]
            signal_tstop  = lc.hi_edges[new_stop_signal-1]
            signal_range = (signal_tstart, signal_tstop)

            # Remove an extra chunk the size of the end blocks
            # Do not remove more than half the distance to the ends
            block_widths = lc_bayes.widths

            new_start, new_stop = 0, lc.size - 1

            if not truncated[0]:
                left_buffer = min(buffer_blocks*block_widths[left_base[0] + 1], (lc.lo_edges[new_start_signal] - lc.range[0])/2)
                new_start = np.digitize(lc.lo_edges[new_start_signal] - left_buffer, lc.lo_edges) - 1

            if not truncated[1]:
                right_buffer = min(buffer_blocks*block_widths[right_base[-1] - 1], (lc.range[1] - lc.hi_edges[new_stop_signal])/2)
                new_stop = np.digitize(lc.hi_edges[new_stop_signal-1] + right_buffer, lc.lo_edges) - 1

            # ----- Update background times ------
            # If they didn't change, then it has converge
            bkgex_tstart = lc.lo_edges[new_start]
            bkgex_tstop  = lc.hi_edges[new_stop]

            # Assume that the signal is fully contained. i.e. there is some background on both sides
            bkgex_tstart = max(bkgex_tstart, lc.lo_edges[bb_index[1]])
            bkgex_tstop = min(bkgex_tstop, lc.hi_edges[bb_index[-2]-1])

            bkg_times = []

            if not truncated[0]:
                bkg_times += [(lc.lo_edges[0], bkgex_tstart)]

            if not truncated[1]:
                bkg_times += [(bkgex_tstop, lc.hi_edges[-1])]

            # ---- Signal counts, for the variance in the next iteration -----
            if gaussian and signal_poisson:
                bb_excess_counts = (lc_bayes_bkg_sub.rates[np.repeat(np.arange(bb_index.size - 1),
                                                                     np.diff(bb_index))]
                                    * lc.exposure)
                signal_counts = np.zeros(lc.size)
                signal_counts[new_start_signal:new_stop_signal] = \
                    np.clip(bb_excess_counts[new_start_signal:new_stop_signal], 0, None)

            # Check if we are repeating a pattern.
            # Usually, when the method converges, 2 consecutive iteration have the same bayesian
            # blocks, but sometimes there is a 2-3 pattern that repeats with almost identical
            # block representations
            if bkg_times in previous_bkg_times and i >= 2:
                break

            previous_bkg_times += [bkg_times]

            if i == max_iter - 1:
                logger.warning("Maximum number of iterations reached without converging.")

        state['signal_range'] = signal_range
        state['bkg_times'] = bkg_times

        return state

    def _fit_background(self, bkg_times, order, refit_sigma = False, sigma_scale = 1.):
        """
        Fit the background polynomial in the given time ranges.

        Args:
            bkg_times (list): List of (tstart, tstop)
            order (int): Polynomial order
            refit_sigma (bool): Gaussian likelihood only: rescale the
                uncertainties by sqrt(chi2/dof)
            sigma_scale (float): Gaussian likelihood only: factor applied to the
                uncertainties of the light curve. Ignored if ``refit_sigma``

        Return:
            (bkg_model, sigma_scale): Background model, and factor applied to
                the uncertainties of the light curve (None for Poisson)
        """

        lc = self.lightcurve

        lc_bkg_times = TimeBins.merge([lc.slice(ti,tf) for ti,tf in bkg_times])

        if self._likelihood == 'poisson':

            bkg_model = Polynomial(counts = lc_bkg_times.counts[:,np.newaxis],
                                   tstart = lc_bkg_times.lo_edges,
                                   tstop = lc_bkg_times.hi_edges,
                                   exposure = lc_bkg_times.exposure)

            bkg_model.fit(order = order)

            return bkg_model, None

        # Gaussian
        def fit(scale):
            bkg_model = PolynomialGaussian(counts = lc_bkg_times.counts[:,np.newaxis],
                                           tstart = lc_bkg_times.lo_edges,
                                           tstop = lc_bkg_times.hi_edges,
                                           exposure = lc_bkg_times.exposure,
                                           count_uncerts = scale * lc_bkg_times.count_uncertainty)
            bkg_model.fit(order = order)
            return bkg_model

        if not refit_sigma:
            return fit(sigma_scale), sigma_scale

        bkg_model = fit(1.)

        dof = bkg_model.dof.item()

        if dof <= 0:
            logger.warning("Not enough background bins to refit the uncertainty.")
            return bkg_model, 1.

        sigma_scale = np.sqrt(bkg_model.statistic.item() / dof)

        # Same coefficients, consistent covariance
        bkg_model = fit(sigma_scale)

        return bkg_model, sigma_scale

    def _null_variance(self, bkg_counts, sigma_bkg):
        """
        Variance of the counts in each bin under the background-only hypothesis
        """
        if self._likelihood == 'gaussian':
            return sigma_bkg**2
        else:
            return np.clip(bkg_counts, 0, None)

    @staticmethod
    def _block_significance(excess_counts, bb_index, null_variance, extra_variance = 0):
        """
        Significance of the excess counts in each block over the background

        Args:
            excess_counts (array): Background-subtracted counts in each block
            bb_index (array): Block edges, in bin indices
            null_variance (array): Variance of each bin under the background-only
                hypothesis
            extra_variance (array or float): Additional variance in each block
                (e.g. background model uncertainty)

        Return:
            array
        """
        variance = np.diff(np.append(0, np.cumsum(null_variance))[bb_index]) + extra_variance

        significance = np.zeros(excess_counts.size)
        np.divide(excess_counts, np.sqrt(variance), out = significance, where = variance > 0)

        return significance

    def _bkg_mask(self, bkg_times):
        """
        Light curve bins with exposure within the given time ranges
        """
        lc = self.lightcurve
        mask = np.zeros(lc.size, dtype = bool)
        for ti, tf in bkg_times:
            mask |= (lc.lo_edges < tf) & (lc.hi_edges > ti)
        return mask & (lc.exposure > 0)

    def _bic(self, state):
        """
        Bayesian information criterion of the model described by a hypothesis:
        the background polynomial, with no excess in the background time ranges,
        plus a constant excess rate for each Bayesian block (or part of a block)
        outside of them.

        The same variance is used for all hypotheses: the input uncertainties
        for the Gaussian likelihood, and the observed counts for the Poisson one.
        """

        lc = self.lightcurve

        if self._likelihood == 'gaussian':
            variance = np.asarray(lc.count_uncertainty, dtype = float)**2
        else:
            variance = np.clip(lc.counts, 1, None).astype(float)

        valid = lc.exposure > 0
        excess_mask = ~self._bkg_mask(state['bkg_times']) & valid

        bkg_counts = state['bkg_counts']
        model = bkg_counts.copy()

        nblocks = 0

        for start, stop in zip(state['bb_index'][:-1], state['bb_index'][1:]):

            bins = np.arange(start, stop)
            bins = bins[excess_mask[bins]]

            if bins.size == 0:
                continue

            nblocks += 1

            exposure = lc.exposure[bins]
            excess_rate = (np.sum((lc.counts[bins] - bkg_counts[bins]) * exposure / variance[bins]) /
                           np.sum(exposure**2 / variance[bins]))
            model[bins] += excess_rate * exposure

        chisq = np.sum((lc.counts[valid] - model[valid])**2 / variance[valid])

        nparams = state['order'] + 1 + nblocks

        return chisq + nparams * np.log(np.sum(valid))

    def _edge_significance(self, state):
        """
        Significance of the edge Bayesian block on the truncated side, with respect
        to the extrapolated background, including the uncertainty of the
        background model.
        """

        lc = self.lightcurve
        bb_index = state['bb_index']

        if state['truncated'][0]:
            start, stop = bb_index[0], bb_index[1]
        else:
            start, stop = bb_index[-2], bb_index[-1]

        bkg_rate, bkg_rate_err = state['bkg_model'].interpolate(lc.lo_edges[start:stop].copy(),
                                                                lc.hi_edges[start:stop].copy())

        exposure = lc.exposure[start:stop]
        bkg_counts = bkg_rate.flatten() * exposure

        # The model uncertainty is fully correlated within the block
        bkg_model_var = np.sum(bkg_rate_err.flatten() * exposure)**2

        excess = np.sum(lc.counts[start:stop] - bkg_counts)

        sigma_bkg = state['sigma_bkg']
        sigma = None if sigma_bkg is None else sigma_bkg[start:stop]

        return self._block_significance(np.array([excess]),
                                        np.array([0, stop - start]),
                                        self._null_variance(bkg_counts, sigma),
                                        bkg_model_var)[0]

    def _compute_bayesian_blocks(self):
        """
        Call compute_bayesian_blocks with default parameters if it hasn't been called before
        """
        if self._lc_bayes is None:
            self.compute_bayesian_blocks()

    def plot(self, ax = None, rebin_dt = None, subtract_bkg = False):
        """
        Quick plot of original light curve, Bayesian blocks, estimated background, and
        identified signal range.

        Parameters:
        ax (matplotlib.axes): Axes where to draw the plot. A new
                one will be created by default.
        rebin_dt (float): Rebin the raw light curve in bins of this width

        """
        self._compute_bayesian_blocks()

        if ax is None:
            fig,ax = plt.subplots()

        # Underying data
        lc = self.lightcurve

        if subtract_bkg:
            lc_bkg_sub = TimeBins(lc.counts - self.bkg_counts, lc.lo_edges, lc.hi_edges, lc.exposure,
                                  count_uncerts = lc.count_uncertainty)

            if rebin_dt is not None:
                lc_bkg_sub = lc_bkg_sub.rebin(rebin_by_time, rebin_dt)

        if rebin_dt is not None:
            lc_rebin = lc.rebin(rebin_by_time, rebin_dt)
        else:
            lc_rebin = lc

        if subtract_bkg:
            lc_plotting = lc_bkg_sub
        else:
            lc_plotting = lc_rebin

        # Plots
        ax.errorbar(lc_plotting.centroids, lc_plotting.rates,
                    xerr = [lc_plotting.centroids - lc_plotting.lo_edges,
                            lc_plotting.hi_edges - lc_plotting.centroids],
                    yerr = lc_plotting.rate_uncertainty,
                    ls = 'none', color = '.7',
                    label = 'Raw data')

        # Bayes on top
        lc_bayes = self.bb_lightcurve

        if subtract_bkg:
            bkg_bb = np.diff(np.append(0, np.cumsum(self.bkg_counts))[self._lc_bb_index])
            bb_bkg_sub_counts = self.bb_lightcurve.counts - bkg_bb
            bb_eff_rate = bb_bkg_sub_counts / self.bb_lightcurve.exposure

            ax.plot(np.append(lc_bayes.lo_edges, lc_bayes.hi_edges[-1]),
                    np.append(bb_eff_rate, bb_eff_rate[-1]),
                    drawstyle='steps-post',
                    label='Bayesian blocks')

        else:

            # Weight them by the background, since they are changes on top of the
            # non-homogeneous background

            bb_eff_rate = self.bkg_counts / lc.exposure

            for n, (start_idx, stop_idx) in enumerate(zip(self._lc_bb_index[:-1], self._lc_bb_index[1:])):
                # Make bb_eff_rate have the same average the actual data by adding a constant rate
                bb_eff_rate[start_idx:stop_idx] += lc_bayes.rates[n] - np.mean(bb_eff_rate[start_idx:stop_idx])

            ax.plot(np.append(lc.lo_edges, lc.hi_edges[-1]),
                    np.append(bb_eff_rate, bb_eff_rate[-1]),
                    drawstyle='steps-post',
                    label='Bayesian blocks')


        # Background
        if not subtract_bkg:
            ax.plot(lc.centroids, self.bkg_counts/lc.exposure, color = 'red', ls = ':',
                    label = "Fitted background")

        # Vertical lines showing the start and stop of the identified signal
        ax.axvline(self.signal_range.tstart, ls = "--", color = 'olive', label = "Signal start/stop")
        ax.axvline(self.signal_range.tstop, ls = "--", color = 'olive')

        ax.legend()

        ax.set_xlabel("Time")

        if subtract_bkg:
            ax.set_ylabel("Background-subtracted rate [Hz]")
        else:
            ax.set_ylabel("Rate [Hz]")

        return ax

    @property
    def bb_lightcurve(self):
        """
        Get the light curve rebin in bayesian blocks

        Return:

        """

        self._compute_bayesian_blocks()

        return self._lc_bayes

    @property
    def bkg_counts(self):
        """
        Return the estimated background counts corresponding to each bin in the
        original light curve.

        Return:
           array
        """

        self._compute_bayesian_blocks()

        return self._lc_bkg_counts

    @property
    def bkg_model(self):
        """
        Fitted background model

        Return:
           Binned background model. :class:`Polynomial` for the Poisson likelihood,
           :class:`PolynomialGaussian` for the Gaussian likelihood
        """
        return self._bkg_model

    @property
    def bkg_times(self):
        """
        Time ranges used to fit the background

        Return:
            list of TimeRange
        """
        return [TimeRange(*tr) for tr in self._bkg_times]

    @property
    def signal_range(self):
        """
        Get the time range of identified signal

        Return:
           TimeRange
        """

        self._compute_bayesian_blocks()

        return TimeRange(*self._signal_range)

    @property
    def contained(self):
        """
        Whether the signal is fully contained in the light curve. It can only be
        False if ``allow_truncated = True`` was used. If False, the durations
        are lower limits.

        Return:
           bool
        """

        self._compute_bayesian_blocks()

        return not any(self._truncated)

    @property
    def truncated(self):
        """
        Whether the signal is truncated at the (start, end) of the light curve.
        See ``contained``.

        Return:
           (bool, bool)
        """

        self._compute_bayesian_blocks()

        return self._truncated

    @property
    def bb_significance(self):
        """
        Significance (in sigmas) of the excess over the background of each Bayesian
        block. Computed using the background-only variance.

        Return:
           array
        """

        self._compute_bayesian_blocks()

        return self._bb_significance

    @property
    def sigma_bkg(self):
        """
        Gaussian likelihood only: 1-sigma Gaussian background noise used for each bin
        of the light curve (rescaled if ``refit_sigma = True``).

        Return:
           array or None
        """

        self._compute_bayesian_blocks()

        return self._sigma_bkg

    @property
    def sigma_total(self):
        """
        Gaussian likelihood only: total 1-sigma uncertainty used for each bin
        of the light curve in the last iteration, including the Poisson variance
        of the signal if ``signal_poisson = True``.

        Return:
           array or None
        """

        self._compute_bayesian_blocks()

        return self._sigma_total

    def _signal_index_range(self, signal_range = None):
        """
        Light curve bin indices [start, stop) corresponding to the signal range
        """

        if signal_range is None:
            signal_range = self._signal_range

        lc = self.lightcurve

        start = np.searchsorted(lc.lo_edges, signal_range[0], side = 'right') - 1
        stop = np.searchsorted(lc.hi_edges, signal_range[1], side = 'left') + 1

        return max(start, 0), min(stop, lc.size)

    def _quantile_times(self, quantile):
        """
        Edges of the symmetric quantile range, relative to the start of the
        first signal bin.

        Return:
            tstart, tstop (float or array): relative times, with shape
                ``np.shape(quantile)`` if quantile is an array
            t0 (float): absolute time of the start of the first signal bin
        """

        self._compute_bayesian_blocks()

        lc = self.lightcurve
        bkg_counts = self.bkg_counts

        # Percentile calculation
        start_signal,stop_signal = self._signal_index_range()

        cumtime = lc.hi_edges[start_signal:stop_signal] - lc.lo_edges[start_signal]

        # Background subtraction
        cumcounts = np.cumsum(lc.counts[start_signal:stop_signal] -
                              bkg_counts[start_signal:stop_signal])

        half_inv_quant = (1-np.array(quantile))/2

        tstart, tstop = np.interp([half_inv_quant, 1-half_inv_quant],
                                  cumcounts/cumcounts[-1],
                                  cumtime)

        return tstart, tstop, lc.lo_edges[start_signal]

    @staticmethod
    def _shape_like(values, quantile):
        if np.isscalar(quantile):
            return values.item()
        return np.reshape(values, np.shape(quantile))

    def quantile_range(self, quantile):
        """
        Compute the symmetric time range that contains a given quantile of
        bkg-subtracted counts

        Args:
            quantile (float or array): Quantile(s) e.g. .9 for T90,
                                       [1,.9,.5] for [T100, T90, T50]

        Return:
            tstart, tstop: absolute times corresponding to the quantile edges.
                Each a float, or an array with the same shape as quantile.
        """

        tstart, tstop, t0 = self._quantile_times(quantile)

        return (self._shape_like(tstart + t0, quantile),
                self._shape_like(tstop + t0, quantile))

    def duration(self, quantile):
        """
        Duration of the symmetric time range that contains a given quantile of
        bkg-subtracted counts (see :meth:`quantile_range`)

        Args:
            quantile (float or array): Quantile(s) e.g. .9 for T90, [1,.9,.5] for [T100, T90, T50]

        Return:
           float or array: Same shape as quantile
        """

        # Difference of relative times, so the result does not lose precision
        # with large absolute times (e.g. MET)
        tstart, tstop, _ = self._quantile_times(quantile)

        return self._shape_like(tstop - tstart, quantile)

    def duration_error(self, quantile, containment = .68, nsamples = 100):
        """
        Compute the confidence interval for the burst duration using random sampling.

        For the Gaussian likelihood, each sample is the fitted background plus
        Gaussian noise (``sigma_bkg``) plus the signal of the Bayesian blocks,
        Poisson-fluctuated if ``signal_poisson = True``.

        Args:
            quantile (float or array): Quantile(s) e.g. .9 for T90, [1,.9,.5] for [T100, T90, T50]
            containment (float or array): Confidence interval containment fraction

        Return:
            array: Negative and positive error. Shaped (2, size(containment), size(quantile))
        """

        self._compute_bayesian_blocks()

        lc = self.lightcurve
        lc_bayes = self._lc_bayes
        bkg_counts = self._lc_bkg_counts

        # Create fake LC with mean signal counts on top of calculated background
        bb_mean_counts = lc_bayes.rates[np.digitize(lc.centroids, lc_bayes.lo_edges)-1] * lc.exposure

        start_signal,stop_signal = self._signal_index_range()

        mean_counts = copy(bkg_counts)
        mean_counts[start_signal:stop_signal] = bb_mean_counts[start_signal:stop_signal]

        gaussian = self._likelihood == 'gaussian'

        if gaussian:
            signal_counts = np.clip(mean_counts - bkg_counts, 0, None)
            signal_poisson = self._bb_args.get('signal_poisson', True)
            sigma_bkg = self._sigma_bkg

        lc_sim = copy(lc)

        # Fluctuate counts and get samples
        tquant_samples = np.empty((nsamples,) + np.shape(quantile))

        for s in range(nsamples):

            logger.debug(f"Sample {s}/{nsamples}")

            if gaussian:
                if signal_poisson:
                    sim_signal = np.random.poisson(signal_counts)
                else:
                    sim_signal = signal_counts

                sim_counts = bkg_counts + sim_signal + np.random.normal(0, sigma_bkg)

                lc_sim = TimeBins(counts = sim_counts,
                                  lo_edges = lc_sim.lo_edges,
                                  hi_edges = lc_sim.hi_edges,
                                  exposure = lc_sim.exposure,
                                  count_uncerts = sigma_bkg)
            else:
                lc_sim = TimeBins(counts = np.random.poisson(mean_counts),
                                  lo_edges = lc_sim.lo_edges,
                                  hi_edges = lc_sim.hi_edges,
                                  exposure = lc_sim.exposure)

            if gaussian:
                bb_lc_sim = self.__class__(lc_sim, likelihood = self._likelihood)
            else:
                # Same call as the original version, e.g. for subclasses
                bb_lc_sim = self.__class__(lc_sim)

            bb_lc_sim.compute_bayesian_blocks(**self._bb_args)

            tquant = bb_lc_sim.duration(quantile)

            tquant_samples[s] = tquant

        # Quantiles, subtracting the median
        containment = np.asarray(containment)

        tquant_median = np.quantile(tquant_samples,
                                    q = .5,
                                    axis = 0)

        tquant_bounds = np.quantile(tquant_samples,
                                    q = [(1-containment)/2, 1-(1-containment)/2],
                                    axis = 0)

        tquant_error = tquant_bounds - tquant_median

        # Add the size of the bins to the error
        binning_error = (lc.widths[start_signal] + lc.widths[min(stop_signal, lc.size - 1)])/2
        tquant_error[0] -= binning_error
        tquant_error[-1] += binning_error

        return tquant_error

