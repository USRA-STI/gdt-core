#!/usr/bin/env python
"""Calibrate the prior on the number of change points of the Gaussian
Bayesian blocks (``gdt.misc.bayesian_blocks.gaussian_ncp_prior``).

Method
------
For pure Gaussian noise with known sigma the block fitness of
``bayesian_blocks_gaussian`` is scale-free, so the false-positive rate depends
only on the number of bins N and on ``ncp_prior``. For each simulated light
curve (standard normal counts, unit exposure, unit sigma, zero background) the
script finds by bisection the *critical prior*: the largest ``ncp_prior`` for
which the optimal partition still has more than one block. For a requested
false-positive probability p0, the calibrated prior is the (1 - p0) quantile
of the critical priors. The quantiles are then fitted with

    ncp_prior = c0 + c1 ln(ln N) + (c2 + c3 ln(ln N)) ln(p0)

and the realized false-positive rate of the fitted formula is printed.

The dynamic program here is a vectorized copy (over simulations) of the one in
``gdt.misc.bayesian_blocks``; ``check`` verifies that both give the same
answer.

Usage
-----
    python tools/calibrate_gaussian_ncp_prior.py simulate thresholds.npz   # ~25 min
    python tools/calibrate_gaussian_ncp_prior.py fit thresholds.npz
    python tools/calibrate_gaussian_ncp_prior.py check

``simulate`` with the default seed and sizes reproduces the coefficients
stored in ``gdt.misc.bayesian_blocks._GAUSSIAN_NCP_PRIOR_COEFFS``.
"""
import argparse
import time

import numpy as np

# (N, number of simulations) used for the published coefficients
SIZES = [(32, 4000), (64, 4000), (128, 4000), (256, 4000), (512, 4000),
         (1024, 4000), (2048, 2500), (4096, 1500)]
P0S = np.array([0.3, 0.2, 0.1, 0.05, 0.02, 0.01])
CHUNK = 500


def more_than_one_block(z, ncp_prior):
    """Optimal partition of each row of ``z`` (unit exposure and sigma, zero
    background) with a per-row ``ncp_prior``; True where it has > 1 block."""
    nsim, n = z.shape
    # reverse cumulative sums: fitness of block [i, R] = b**2 / (2 a)
    cs = np.concatenate([np.cumsum(z[:, ::-1], axis=1)[:, ::-1],
                         np.zeros((nsim, 1))], axis=1)
    acs = np.arange(n, -1, -1, dtype=float)
    best = np.zeros((nsim, n))
    last = np.zeros((nsim, n), dtype=int)
    rows = np.arange(nsim)
    for r in range(n):
        b = cs[:, :r + 1] - cs[:, r + 1:r + 2]
        a = acs[:r + 1] - acs[r + 1]
        total = b ** 2 / (2 * a) - ncp_prior[:, None]
        total[:, 1:] += best[:, :r]
        i = total.argmax(axis=1)
        last[:, r] = i
        best[:, r] = total[rows, i]
    return last[:, n - 1] > 0


def critical_prior(z, lo=0., hi=40., steps=14):
    """Bisection of the largest ncp_prior that still gives > 1 block."""
    lo = np.full(z.shape[0], lo)
    hi = np.full(z.shape[0], hi)
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        more = more_than_one_block(z, mid)
        lo = np.where(more, mid, lo)
        hi = np.where(more, hi, mid)
    return 0.5 * (lo + hi)


def simulate(outfile, seed=1, sizes=SIZES):
    rng = np.random.default_rng(seed)
    res = {}
    for n, nsim in sizes:
        t0 = time.time()
        thr = []
        for start in range(0, nsim, CHUNK):
            z = rng.standard_normal((min(CHUNK, nsim - start), n))
            thr.append(critical_prior(z))
        res[str(n)] = np.concatenate(thr)
        np.savez(outfile, **res)  # save after each N
        q = ' '.join('%.3f' % np.quantile(res[str(n)], 1 - p) for p in P0S)
        print(f'N={n:5d} nsim={nsim:5d} quantiles(p0={P0S.tolist()}): {q} '
              f'[{time.time() - t0:.0f} s]', flush=True)


def design(n, p0):
    lnlnn = np.log(np.log(n))
    lnp = np.log(p0)
    return np.column_stack([np.ones_like(lnlnn), lnlnn, lnp, lnp * lnlnn])


def fit(infile):
    d = np.load(infile)
    sizes = sorted(int(k) for k in d.files)
    n = np.repeat(sizes, P0S.size).astype(float)
    p0 = np.tile(P0S, len(sizes))
    q = np.array([np.quantile(d[str(int(ni))], 1 - pi) for ni, pi in zip(n, p0)])
    coeffs, *_ = np.linalg.lstsq(design(n, p0), q, rcond=None)
    print('coefficients (c0, c1, c2, c3):',
          np.array2string(coeffs, precision=4, separator=', '))
    print('\nrealized false-positive rate with the fitted prior')
    print('    N  ' + '  '.join(f'p0={p:<5}' for p in P0S))
    for ni in sizes:
        ncp = design(np.full(P0S.size, float(ni)), P0S) @ coeffs
        real = [np.mean(d[str(ni)] > c) for c in ncp]
        print(f'{ni:5d}  ' + '  '.join(f'{r:<8.4f}' for r in real))
    return coeffs


def check(nsim=20, n=64, seed=0):
    """Compare the vectorized DP with gdt's bayesian_blocks_gaussian."""
    from gdt.core.data_primitives import TimeBins
    from gdt.misc.bayesian_blocks import bayesian_blocks_gaussian
    rng = np.random.default_rng(seed)
    z = rng.standard_normal((nsim, n))
    thr = critical_prior(z, steps=30)
    edges = np.arange(n + 1, dtype=float)
    ok = True
    for zi, t in zip(z, thr):
        lc = TimeBins(zi, edges[:-1], edges[1:], np.ones(n),
                      count_uncerts=np.ones(n))
        below = bayesian_blocks_gaussian(lc, ncp_prior=t - 1e-4).size > 2
        above = bayesian_blocks_gaussian(lc, ncp_prior=t + 1e-4).size > 2
        ok &= below and not above
    print('vectorized DP matches bayesian_blocks_gaussian:', bool(ok))
    return ok


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    sub = parser.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('simulate', help='simulate critical priors')
    p.add_argument('outfile')
    p.add_argument('--seed', type=int, default=1)
    p.add_argument('--quick', action='store_true',
                   help='small run (N <= 256, 300 simulations) for testing')
    p = sub.add_parser('fit', help='fit the prior formula')
    p.add_argument('infile')
    sub.add_parser('check', help='check the DP against gdt')
    args = parser.parse_args()

    if args.cmd == 'simulate':
        sizes = [(n, 300) for n, _ in SIZES if n <= 256] if args.quick else SIZES
        simulate(args.outfile, seed=args.seed, sizes=sizes)
    elif args.cmd == 'fit':
        fit(args.infile)
    else:
        check()
