#!/usr/bin/env python
"""Calibrate the prior of the Gaussian Bayesian blocks
(``gaussian_ncp_prior`` in ``gdt.misc.bayesian_blocks``).

What is calibrated
------------------
The Bayesian blocks split a light curve into a new block only if this
improves the fitness by more than ``ncp_prior``. On a light curve of pure
noise every split is a false positive. We want the ``ncp_prior`` for which a
light curve of pure noise with N bins is split with probability ``p0``.

How
---
1. Simulate light curves of pure noise: N bins of standard normal noise
   (sigma = 1, exposure = 1, background = 0). The Gaussian fitness only
   depends on the data in units of sigma, so this holds for any noise level.
2. For each light curve, find its *critical prior* by bisection: the largest
   ``ncp_prior`` that still splits it.
3. A light curve is split if ``ncp_prior`` is below its critical prior. So the
   prior that splits a fraction ``p0`` of the light curves is the (1 - p0)
   quantile of the critical priors.
4. Fit these quantiles, for all N and p0, with

       ncp_prior = c0 + c1 ln(ln N) + (c2 + c3 ln(ln N)) ln(p0)

5. Print the false positive rate that the fitted formula gives on the
   simulations, to compare with p0.

The coefficients go in ``_GAUSSIAN_NCP_PRIOR_COEFFS`` in
``gdt/misc/bayesian_blocks.py``. With the settings below, ``simulate`` and
``fit`` reproduce the current ones.

Usage
-----
    python tools/calibrate_gaussian_ncp_prior.py simulate critical_priors.npz   # ~25 min
    python tools/calibrate_gaussian_ncp_prior.py fit critical_priors.npz
    python tools/calibrate_gaussian_ncp_prior.py check   # this script vs gdt, a few seconds
"""
import argparse
import time

import numpy as np

# ---- Settings ----

# Number of bins N of the light curves, and number of simulated light curves for each N
N_SIMULATIONS = {32: 4000, 64: 4000, 128: 4000, 256: 4000, 512: 4000,
                 1024: 4000, 2048: 2500, 4096: 1500}

# False positive rates used in the fit: the calibrated range is 0.01 <= p0 <= 0.3
P0_VALUES = np.array([0.3, 0.2, 0.1, 0.05, 0.02, 0.01])

SEED = 1

# Light curves processed together (limits the memory)
CHUNK = 500


# ---- Steps 1-2: simulations and critical priors ----

def is_split(z, ncp_prior):
    """
    Bayesian blocks of many light curves at once.

    Same dynamic program as ``bayesian_blocks_gaussian``, with sigma = 1,
    exposure = 1 and zero background, so that the fitness of a block is
    (sum of the counts in the block)^2 / (2 * number of bins).

    Args:
        z (array): Counts, one light curve per row, shape (number of light curves, N)
        ncp_prior (array): Prior for each light curve

    Return:
        array of bool: True where the light curve is split into more than one block
    """
    n_lc, n = z.shape

    # Sum over the block [i, R] from cumulative sums from the end:
    # z_tail[:, i] is the sum of z[:, i:], so the block sum is z_tail[:, i] - z_tail[:, R + 1]
    z_tail = np.concatenate([np.cumsum(z[:, ::-1], axis=1)[:, ::-1],
                             np.zeros((n_lc, 1))], axis=1)
    n_tail = np.arange(n, -1, -1, dtype=float)

    # best[:, R]: total fitness of the best partition of the bins 0..R
    # last[:, R]: first bin of the last block of that partition
    best = np.zeros((n_lc, n))
    last = np.zeros((n_lc, n), dtype=int)
    rows = np.arange(n_lc)

    for R in range(n):
        # Fitness of the last block [i, R] for every start i, plus the best
        # partition of the bins before it
        block_sum = z_tail[:, :R + 1] - z_tail[:, R + 1:R + 2]
        block_size = n_tail[:R + 1] - n_tail[R + 1]
        total = block_sum ** 2 / (2 * block_size) - ncp_prior[:, None]
        total[:, 1:] += best[:, :R]

        i = total.argmax(axis=1)
        last[:, R] = i
        best[:, R] = total[rows, i]

    # The light curve is one block only if its last block starts at bin 0
    return last[:, n - 1] > 0


def critical_prior(z, lo=0., hi=40., steps=14):
    """
    Largest ncp_prior that still splits each light curve (row of ``z``),
    found by bisection between ``lo`` and ``hi``. 14 steps give a precision
    of 40 / 2^14 = 0.002.
    """
    lo = np.full(z.shape[0], lo)
    hi = np.full(z.shape[0], hi)

    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        split = is_split(z, mid)
        # Split: the critical prior is above mid. Not split: below mid.
        lo = np.where(split, mid, lo)
        hi = np.where(split, hi, mid)

    return 0.5 * (lo + hi)


def simulate(outfile, n_simulations=N_SIMULATIONS, seed=SEED):
    """
    Critical priors of pure-noise light curves, for each N. Saved in
    ``outfile`` (one array per N) after each N, so a long run can be
    inspected while it runs.
    """
    rng = np.random.default_rng(seed)
    critical = {}

    for n, n_sim in n_simulations.items():
        t_start = time.time()

        values = []
        for start in range(0, n_sim, CHUNK):
            z = rng.standard_normal((min(CHUNK, n_sim - start), n))
            values.append(critical_prior(z))

        critical[str(n)] = np.concatenate(values)
        np.savez(outfile, **critical)

        quantiles = ' '.join(f'{np.quantile(critical[str(n)], 1 - p0):.3f}' for p0 in P0_VALUES)
        print(f'N = {n:5d}, {n_sim:5d} light curves. ncp_prior for p0 = {P0_VALUES.tolist()}: '
              f'{quantiles}  [{time.time() - t_start:.0f} s]', flush=True)


# ---- Steps 3-5: fit ----

def design_matrix(n, p0):
    """Columns of the formula: 1, ln(ln N), ln(p0), ln(p0) ln(ln N)"""
    lnlnn = np.log(np.log(n))
    lnp0 = np.log(p0)
    return np.column_stack([np.ones_like(lnlnn), lnlnn, lnp0, lnp0 * lnlnn])


def fit(infile):
    """Fit the formula to the quantiles of the critical priors saved by simulate()"""
    critical = np.load(infile)
    sizes = sorted(int(k) for k in critical.files)

    # Step 3: ncp_prior that splits a fraction p0 of the light curves, for each (N, p0)
    n = np.repeat(sizes, P0_VALUES.size).astype(float)
    p0 = np.tile(P0_VALUES, len(sizes))
    target = np.array([np.quantile(critical[str(int(ni))], 1 - pi) for ni, pi in zip(n, p0)])

    # Step 4: least squares fit
    coeffs, *_ = np.linalg.lstsq(design_matrix(n, p0), target, rcond=None)

    print('coefficients (c0, c1, c2, c3):',
          np.array2string(coeffs, precision=4, separator=', '))

    # Step 5: false positive rate with the fitted formula = fraction of the
    # light curves whose critical prior is above the formula
    print('\nfalse positive rate with the fitted prior (to compare with p0)')
    print('    N  ' + '  '.join(f'p0={p:<5}' for p in P0_VALUES))
    for ni in sizes:
        ncp_prior = design_matrix(np.full(P0_VALUES.size, float(ni)), P0_VALUES) @ coeffs
        rate = [np.mean(critical[str(ni)] > c) for c in ncp_prior]
        print(f'{ni:5d}  ' + '  '.join(f'{r:<8.4f}' for r in rate))

    return coeffs


# ---- Check ----

def check(n_lc=20, n=64, seed=0):
    """
    Check that is_split() gives the same result as gdt's bayesian_blocks_gaussian:
    just below its critical prior a light curve must be split, just above it not.
    """
    from gdt.core.data_primitives import TimeBins
    from gdt.misc.bayesian_blocks import bayesian_blocks_gaussian

    rng = np.random.default_rng(seed)
    z = rng.standard_normal((n_lc, n))
    critical = critical_prior(z, steps=30)

    edges = np.arange(n + 1, dtype=float)
    ok = True
    for zi, c in zip(z, critical):
        lc = TimeBins(zi, edges[:-1], edges[1:], np.ones(n), count_uncerts=np.ones(n))
        split_below = bayesian_blocks_gaussian(lc, ncp_prior=c - 1e-4).size > 2
        split_above = bayesian_blocks_gaussian(lc, ncp_prior=c + 1e-4).size > 2
        ok &= split_below and not split_above

    print('this script and bayesian_blocks_gaussian agree:', bool(ok))
    return ok


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    sub = parser.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('simulate', help='simulate the critical priors')
    p.add_argument('outfile')
    p.add_argument('--seed', type=int, default=SEED)
    p.add_argument('--quick', action='store_true',
                   help='small run for testing (N <= 256, 300 light curves)')
    p = sub.add_parser('fit', help='fit the formula of the prior')
    p.add_argument('infile')
    sub.add_parser('check', help='compare this script with bayesian_blocks_gaussian')
    args = parser.parse_args()

    if args.cmd == 'simulate':
        if args.quick:
            n_simulations = {n: 300 for n in N_SIMULATIONS if n <= 256}
        else:
            n_simulations = N_SIMULATIONS
        simulate(args.outfile, n_simulations, seed=args.seed)
    elif args.cmd == 'fit':
        fit(args.infile)
    else:
        check()
