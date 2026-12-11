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


# ----------------------------------------------------------------------------
# Bayesian blocks for data with Gaussian noise
# ----------------------------------------------------------------------------

# Coefficients (c0, c1, c2, c3) of gaussian_ncp_prior(). They were fitted with
# tools/calibrate_gaussian_ncp_prior.py
_GAUSSIAN_NCP_PRIOR_COEFFS = (-2.4645, 3.0908, -1.1109, 0.1417)


def gaussian_ncp_prior(size, p0):
    """
    Prior on the number of change points for :func:`bayesian_blocks_gaussian`.

    ``p0`` is the probability that a light curve of pure Gaussian noise (with
    the correct uncertainties) is split into more than one block. The prior
    for a light curve of N = ``size`` bins is::

        ncp_prior = c0 + c1 ln(ln N) + (c2 + c3 ln(ln N)) ln(p0)

    The coefficients were fitted on simulations of pure Gaussian noise, with
    32 <= N <= 4096 and 0.01 <= p0 <= 0.3 (see
    ``tools/calibrate_gaussian_ncp_prior.py``). In this range the false
    positive rate is within 20% of ``p0`` for p0 <= 0.1, and within 35% up to
    p0 = 0.3. Outside this range the formula is an extrapolation.

    The noise level does not enter: the Gaussian fitness only depends on the
    data in units of sigma.

    Args:
        size (int): Number of bins
        p0 (float): False positive rate

    Return:
        float
    """
    c0, c1, c2, c3 = _GAUSSIAN_NCP_PRIOR_COEFFS

    # ln(ln N) is negative or undefined for N < 3
    lnlnn = np.log(np.log(max(size, 3)))

    return c0 + c1 * lnlnn + (c2 + c3 * lnlnn) * np.log(p0)


def bayesian_blocks_gaussian(lc, bkg_counts=None, p0=0.05, gamma=None, ncp_prior=None):
    """
    Perform a binned bayesian blocks identification (Scargle, 2013)
    for data with Gaussian uncertainties, on top of a known background.

    The counts in bin ``n`` are modeled as::

        x_n = B_n + s_k * e_n + noise,   noise ~ Normal(0, sigma_n^2)

    where ``B_n`` is the background, ``e_n`` the exposure and ``s_k`` the
    constant excess rate of the block ``k`` that contains the bin. With the
    best ``s_k``, the fitness of a block is (Scargle 2013, Eq. 41, applied to
    the background-subtracted counts ``r_n = x_n - B_n``)::

        F_k = (sum of r_n e_n / sigma_n^2)^2 / (2 * sum of e_n^2 / sigma_n^2)

    The uncertainties ``sigma_n`` are taken from ``lc.count_uncertainty``.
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

    # 1. Penalty for each new block (prior on the number of change points)
    if ncp_prior is None:
        if gamma is not None:
            ncp_prior = -np.log(gamma)
        elif p0 is not None:
            ncp_prior = gaussian_ncp_prior(lc.size, p0)
        else:
            raise RuntimeError("Specify either p0, gamma or ncp_prior")

    # 2. Input data
    counts = np.asarray(lc.counts, dtype=float)
    exposure = np.asarray(lc.exposure, dtype=float)
    sigma = np.asarray(lc.count_uncertainty, dtype=float)

    if bkg_counts is None:
        bkg_counts = np.zeros(lc.size)
    else:
        bkg_counts = np.asarray(bkg_counts, dtype=float)

        if bkg_counts.shape != counts.shape:
            raise ValueError("bkg_counts must have the same size as the light curve")

    # Bins with zero exposure have no information: they get zero weight,
    # whatever their uncertainty
    valid = exposure > 0

    if np.any(~np.isfinite(sigma[valid])) or np.any(sigma[valid] <= 0):
        raise ValueError("Gaussian uncertainties (count_uncerts) must be finite "
                         "and positive for all bins with non-zero exposure")

    # 3. Terms of the fitness for each bin:
    #    a_n = e_n^2 / sigma_n^2  and  b_n = (x_n - B_n) e_n / sigma_n^2,
    #    so that the fitness of a block is (sum of b)^2 / (2 * sum of a)
    weights = np.zeros(lc.size)
    weights[valid] = 1 / sigma[valid]**2

    a = exposure * exposure * weights
    b = np.zeros(lc.size)
    b[valid] = (counts[valid] - bkg_counts[valid]) * exposure[valid] * weights[valid]

    # 4. Sums over any block from cumulative sums: a_tail[i] is the sum of
    #    a[i:], so the sum over the block [i, R] is a_tail[i] - a_tail[R + 1]
    a_tail = np.append(np.cumsum(a[::-1])[::-1], 0)
    b_tail = np.append(np.cumsum(b[::-1])[::-1], 0)

    def block_fitness(R):
        """Fitness of the blocks [i, R], for i = 0..R"""
        a_k = a_tail[: R + 1] - a_tail[R + 1]
        b_k = b_tail[: R + 1] - b_tail[R + 1]

        # A block made only of zero-exposure bins has zero fitness
        fitness = np.zeros(R + 1)
        np.divide(b_k * b_k, 2 * a_k, out=fitness, where=a_k > 0)

        return fitness

    # 5. Best partition, with the same dynamic program as the Poisson case
    return _optimal_partition(lc.size, block_fitness, ncp_prior)
