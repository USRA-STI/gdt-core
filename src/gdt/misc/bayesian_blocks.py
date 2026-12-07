from gdt.core.data_primitives import TimeBins

import numpy as np

# Copyright (c) 2011-2022, Astropy Developers
#
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without modification, are permitted
# provided that the following conditions are met:
#
#  * Redistributions of source code must retain the above copyright notice, this list of conditions
#    and the following disclaimer.
#  * Redistributions in binary form must reproduce the above copyright notice, this list of conditions
#    and the following disclaimer in the documentation and/or other materials provided with the
#    distribution.
#  * Neither the name of the Astropy Team nor the names of its contributors may be used to endorse
#    or promote products derived from this software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR
# IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND
# FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS
# BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
# BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR
# BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
# LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE,
# EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

# From Israel Martinez:
# Much of this code was copied from the bayesian blocks implementation
# in astropy https://github.com/astropy/astropy/blob/2db2f820eb51c95fcb3e187328c8cbd99ecd24df/astropy/stats/bayesian_blocks.py
# With the following differences:
# 1. The following issue was fixed https://github.com/astropy/astropy/issues/14017
# 2. It can handle bins with 0 events (Scargle's convention is to always have at least 1)
# 3. The code was simplified to handle the specific case of binned data
# 4. In returns change point indices, instead of edges.

def bayesian_blocks(lc, p0=0.05, gamma=None, ncp_prior=None):
    """
    Perform a binned bayesian blocks identification (Scargle, 2013),
    taking the exposure into account.

    Args:
        lc (TimeBins): Lighcurve
        p0 (float): False positive rate
        gamma (float): Alternatively, provide the gamma parameter 
            (slope in the prior). Take precedence over ``p0``
        ncp_prior (float): Specify the prior in the number of bins,
            taking precedence over ``p0`` and ``gamma``.

    Return:
        bb_indices (array): Bin indices of change points. A new lightcurve can be 
            computed as lc.rebin(rebin_by_edge_index, bb_indices)
    """
    
    # Compute prior
    if ncp_prior is None:
        if gamma is not None:
            ncp_prior = -np.log(gamma)
        elif p0 is not None:
            #Eq. 21 in Scargle (2013) (log missing)
            ncp_prior = 4 - np.log(73.53 * p0 * (lc.size**-0.478))
        else:
            raise RuntimeError("Specify either p0, gamma or ncp_prior")
        
    # ----------------------------------------------------------------
    # Fitness of every block ending at cell R. Eq. 19 from Scargle 2013
    # ----------------------------------------------------------------
    exposure_cumsum = np.append(np.cumsum(lc.exposure[::-1])[::-1], 0)
    counts_cumsum = np.append(np.cumsum(lc.counts[::-1])[::-1], 0)

    def block_fitness(R):
        T_k = exposure_cumsum[: R + 1] - exposure_cumsum[R + 1]
        N_k = counts_cumsum[: R + 1] - counts_cumsum[R+1] 

        # When N_k = 0, fit_vec is nan, but it should be 0
        fit_vec_log = np.zeros(N_k.size) #Prevent uninitialized values
        np.log(N_k / T_k, out = fit_vec_log, where = N_k != 0)
        
        return N_k * fit_vec_log

    return _optimal_partition(lc.size, block_fitness, ncp_prior)


def _optimal_partition(size, block_fitness, ncp_prior):
    """
    Dynamic programming core of the Bayesian blocks algorithm (Scargle, 2013).

    Args:
        size (int): Number of data cells
        block_fitness (callable): ``block_fitness(R)`` returns an array of size
            ``R + 1`` with the fitness of the blocks ``[i, R]`` for ``i = 0..R``
        ncp_prior (float): Prior on the number of change points

    Return:
        change_points (array): Bin indices of change points, including 0 and ``size``
    """

    # ----------------------------------------------------------------
    # Start with first data cell; add one cell at each iteration
    # ----------------------------------------------------------------
    best = np.zeros(size, dtype=float)
    last = np.zeros(size, dtype=int)

    for R in range(size):

        A_R = block_fitness(R) - ncp_prior
        A_R[1:] += best[:R]

        i_max = np.argmax(A_R)
        last[R] = i_max
        best[R] = A_R[i_max]

    # ----------------------------------------------------------------
    # Now find changepoints by iteratively peeling off the last block
    # ----------------------------------------------------------------
    change_points = np.zeros(size, dtype=int)
    i_cp = size
    ind = size
    while i_cp > 0:
        i_cp -= 1
        change_points[i_cp] = ind
        if ind == 0:
            break
        ind = last[ind - 1]
    if i_cp == 0:
        change_points[i_cp] = 0
    change_points = change_points[i_cp:]

    return change_points


# Coefficients of the empirical prior for Gaussian data. See gaussian_ncp_prior()
_GAUSSIAN_NCP_PRIOR_COEFFS = (-2.4645, 3.0908, -1.1109, 0.1417)


def gaussian_ncp_prior(size, p0):
    """
    Prior on the number of change points for the Gaussian fitness used by
    :func:`bayesian_blocks_gaussian`, as a function of the false positive rate.

    .. math::
        \\mathrm{ncp\\_prior} = c_0 + c_1 \\ln \\ln N + (c_2 + c_3 \\ln \\ln N) \\ln p_0

    The coefficients were calibrated with simulations of pure Gaussian noise
    (no signal, known uncertainties): ``p0`` is the probability of finding one
    or more spurious change points in a light curve with ``size`` = N bins.
    Since the Gaussian fitness is scale-free when the uncertainties are
    correct, the calibration only depends on N and ``p0``. 

    The calibration covers 32 <= N <= 4096 and 0.01 <= p0 <= 0.3 (1500 to 4000
    simulations for each N). For 0.01 <= p0 <= 0.1 the resulting false positive
    rate is within 20% of ``p0`` (35% up to p0 = 0.3). Outside this range the
    formula is an extrapolation. The calibration can be reproduced with
    ``tools/calibrate_gaussian_ncp_prior.py``. The :math:`\\ln \\ln N` dependence 
    follows the asymptotic behaviour of the change-point likelihood ratio 
    (Darling-Erdos).

    Args:
        size (int): Number of bins
        p0 (float): False positive rate

    Return:
        float
    """
    c0, c1, c2, c3 = _GAUSSIAN_NCP_PRIOR_COEFFS
    lnlnn = np.log(np.log(max(size, 3)))
    return c0 + c1 * lnlnn + (c2 + c3 * lnlnn) * np.log(p0)


def bayesian_blocks_gaussian(lc, bkg_counts=None, p0=0.05, gamma=None, ncp_prior=None):
    """
    Perform a binned bayesian blocks identification (Scargle, 2013)
    for data with Gaussian uncertainties, on top of a known background.

    The counts in bin ``n`` are modeled as

    .. math::
        x_n = B_n + s_k e_n + \\epsilon_n, \\quad \\epsilon_n \\sim N(0, \\sigma_n^2)

    where :math:`B_n` is the background, :math:`e_n` the exposure and
    :math:`s_k` the (constant) excess rate of the block :math:`k`
    containing the bin. Maximizing the likelihood over :math:`s_k` gives the
    block fitness (Eq. 41 in Scargle 2013 applied to the residuals)

    .. math::
        F_k = \\frac{\\left(\\sum_{n \\in k} r_n e_n / \\sigma_n^2\\right)^2}
                    {2 \\sum_{n \\in k} e_n^2 / \\sigma_n^2},
                    \\quad r_n = x_n - B_n

    The uncertainties :math:`\\sigma_n` are taken from ``lc.count_uncertainty``.
    Bins with zero exposure are ignored.

    Args:
        lc (TimeBins): Lighcurve, with Gaussian ``count_uncerts``
        bkg_counts (array): Background counts in each bin. Default: 0
        p0 (float): False positive rate. See :func:`gaussian_ncp_prior`
        gamma (float): Alternatively, provide the gamma parameter 
            (slope in the prior). Take precedence over ``p0``
        ncp_prior (float): Specify the prior in the number of bins,
            taking precedence over ``p0`` and ``gamma``.

    Return:
        bb_indices (array): Bin indices of change points. A new lightcurve can be 
            computed as lc.rebin(rebin_by_edge_index, bb_indices)
    """

    # Compute prior
    if ncp_prior is None:
        if gamma is not None:
            ncp_prior = -np.log(gamma)
        elif p0 is not None:
            ncp_prior = gaussian_ncp_prior(lc.size, p0)
        else:
            raise RuntimeError("Specify either p0, gamma or ncp_prior")

    counts = np.asarray(lc.counts, dtype=float)
    exposure = np.asarray(lc.exposure, dtype=float)
    sigma = np.asarray(lc.count_uncertainty, dtype=float)

    if bkg_counts is None:
        bkg_counts = np.zeros(lc.size)
    else:
        bkg_counts = np.asarray(bkg_counts, dtype=float)

        if bkg_counts.shape != counts.shape:
            raise ValueError("bkg_counts must have the same size as the light curve")

    valid = exposure > 0

    if np.any(~np.isfinite(sigma[valid])) or np.any(sigma[valid] <= 0):
        raise ValueError("Gaussian uncertainties (count_uncerts) must be finite "
                         "and positive for all bins with non-zero exposure")

    weights = np.zeros(lc.size)
    weights[valid] = 1 / sigma[valid]**2

    a = exposure * exposure * weights
    b = np.zeros(lc.size)
    b[valid] = (counts[valid] - bkg_counts[valid]) * exposure[valid] * weights[valid]

    a_cumsum = np.append(np.cumsum(a[::-1])[::-1], 0)
    b_cumsum = np.append(np.cumsum(b[::-1])[::-1], 0)

    def block_fitness(R):
        a_k = a_cumsum[: R + 1] - a_cumsum[R + 1]
        b_k = b_cumsum[: R + 1] - b_cumsum[R + 1]

        # Blocks with only zero-exposure bins have no information
        fit_vec = np.zeros(R + 1)
        np.divide(b_k * b_k, 2 * a_k, out = fit_vec, where = a_k > 0)

        return fit_vec

    return _optimal_partition(lc.size, block_fitness, ncp_prior)
