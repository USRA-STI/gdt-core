# Gaussian background likelihood for `BayesianBlocksLightcurve`

## Summary

`BayesianBlocksLightcurve` gets an optional **Gaussian likelihood**. It is
meant for light curves where the background noise is Gaussian, with a known σ
per bin, and the signal (e.g. a GRB) is Poissonian.

- New mode: `BayesianBlocksLightcurve(lc, likelihood='gaussian')`. σ is read
  from the light curve's `count_uncerts`.
- **Nothing changes for existing users.** All new options are opt-in. 808 of
  811 Poisson scenarios give identical output before and after the change. The
  other 3 used to crash and now run (see
  [Backward compatibility](#backward-compatibility)).

## Usage

```python
from gdt.core.data_primitives import TimeBins
from gdt.core.temporal import BayesianBlocksLightcurve, estimate_gaussian_uncertainty

sigma = estimate_gaussian_uncertainty(lc, method='mad')   # or method='window', time_range=(t0-30, t0-2)
lc_g = TimeBins(lc.counts, lc.lo_edges, lc.hi_edges, lc.exposure, count_uncerts=sigma)

bb = BayesianBlocksLightcurve(lc_g, likelihood='gaussian')
bb.compute_bayesian_blocks(p0=0.05, signal_range=(t0 - 1, t0 + 10),
                           trigger_time=t0, min_significance=3, refit_sigma=True)
bb.signal_range, bb.duration(0.9), bb.duration_error(0.9)
```

## What is new

**`gdt.misc.bayesian_blocks`**

- `bayesian_blocks_gaussian()`: Bayesian blocks for Gaussian data above a
  known background.
- `gaussian_ncp_prior(N, p0)`: prior on the number of change points,
  calibrated with simulations.
- The shared dynamic program was moved to a private helper. The Poisson
  `bayesian_blocks()` is unchanged.

**`gdt.core.background.binned`**

- `PolynomialGaussian`: polynomial background fitted by weighted least squares
  with weights 1/σ².
  - Accepts zero or negative counts.
  - Normalizes time internally, so it also works with large absolute times
    such as mission elapsed time.

**`gdt.core.temporal`**

- `estimate_gaussian_uncertainty(lc, method)` estimates σ per bin:
  - `'mad'`: robust estimate from adjacent-bin differences over the whole
    light curve.
  - `'window'`: residuals of a polynomial fit on a background-only window.
- New optional arguments of `compute_bayesian_blocks()`, added after the
  existing ones:

| Argument | Default | Effect |
|---|---|---|
| `max_order` | 2 | Maximum order of the background polynomial (2 as before). |
| `min_bkg_side` | None | Use order ≤ 1 if a background side is shorter than this. |
| `min_significance` | None | Ignore Bayesian-block peaks below this many sigmas. |
| `trigger_time` | None | Fallback peak when none passes `min_significance`; also triggers a warning if the signal range does not contain the trigger. |
| `truncated` | None | `'start'` or `'end'`: the user declares that the signal is cut by that edge of the light curve. The signal range extends to that edge, the background is fitted only on the other side (order ≤ 1) and the durations are lower limits. A warning flags an edge block below 3σ. |
| `signal_poisson` | True | Gaussian mode only: add the Poisson variance of the signal to σ². |
| `refit_sigma` | False | Gaussian mode only: rescale σ by sqrt(χ²/dof) of the background fit. |

- New properties:
  - `likelihood`
  - `contained`, `truncated`
  - `bb_significance`
  - `sigma_bkg`, `sigma_total`
- New method `quantile_range(quantile)`: absolute start and stop times of the
  T90/T50/... interval, ported from bc-tools
  ([MR !49](https://gitlab.com/burstcube/bc-tools/-/merge_requests/49)).
  `duration()` uses the same computation and its results are unchanged, bit
  for bit. The signal-end fix in that MR (`lo_edges[new_stop_signal]`) was
  already in gdt-core (`hi_edges[new_stop_signal - 1]`).

## Model in one paragraph

**Data model.** The counts are `x = B + s_k·e + ε`, with `ε ~ N(0, σ²)`. Here
`B` is the polynomial background, `e` the exposure, and `s_k` the excess rate
of block `k`.

**Block fitness.** `(Σ r e/σ²)² / (2 Σ e²/σ²)`, with `r = x − B` (Scargle 2013,
eq. 41, applied to background-subtracted data).

**Variance.** `σ² = σ_bkg² + S`. `S` is the signal counts taken from the
previous iteration's blocks, not from the data of the same bin, to avoid bias.

**Prior.** `ncp_prior = c0 + c1·lnlnN + (c2 + c3·lnlnN)·ln p0`, calibrated
by exact dynamic-program simulations of pure noise for N = 32–4096 bins.
To reproduce it, run `tools/calibrate_gaussian_ncp_prior.py`. Its `simulate`
step takes about 25 min; `fit` and `check` take seconds.

## Backward compatibility

**Safeguards.**

- All new arguments default to the original behaviour.
- `Polynomial` and the Poisson `bayesian_blocks()` are untouched.
- The stored `_bb_args` hold only the original four keys unless a new option
  is used.
- `duration_error()` still calls `self.__class__(lc_sim)`, so subclasses with
  the old constructor keep working.
- The failure state is unchanged.
- No `__all__` was added.

**Checked by running original vs new code on 811 Poisson scenarios.**

- The scenarios cover signals, trends, no-signal cases, floating-point and
  mission-elapsed-time edges, gaps, and zero exposure.
- The comparison covers the signal range, blocks, background, durations, the
  failure state and `plot()` data.
- **808 are identical.**
- **3 differ:** an initial `signal_range` that extends beyond the light curve,
  or starts exactly at its edge. These used to raise `IndexError` and now run.
  This is a deliberate fix.

**Other differences.**

- A spurious `sqrt` `RuntimeWarning` is gone.
- `logger.warn` is now `logger.warning`.

**Tests.**

- 31 new tests.
- Full suite: 1020 pass. 5 `spectra/test_fitting.py` failures are pre-existing:
  the environment had scipy 1.15, while the project requires ≥ 1.16.3.

## Validation (simulations)

**Setup.** 60 s light curves of 0.1 s bins:

- background ~2000 counts/s with a mild trend;
- Gaussian noise σ = 40 counts per bin;
- Poisson signal;
- 4 seeds per case.

**Results.**

| Case | Result |
|---|---|
| Short GRB (0.15 s pulse, 3000 counts/s peak) | Always found, signal range [0.1, 0.5–0.6] s, T90 0.27–0.36 s (true ≈ 0.49 s). `refit_sigma` scale 0.94–1.02. |
| Long FRED (peak ≈ 500 counts/s, decay 6 s) | Always found and contained, T90 5.8–9.0 s (true ≈ 18 s, the tail is below the noise). |
| Pure noise, 100 light curves | False detections: 1 with `p0=0.05`; 0 with `p0=0.01, min_significance=3`. |
| Prior calibration | Measured false-positive rate within 20% of `p0` for 0.01–0.1, and within 35% up to 0.3. |
| σ estimate, `'mad'` | Bias −0.3% (no burst) to +15% (bright 20 s burst). |
| σ estimate, `'window'` | Bias −0.3% in all cases. |
| Time offset up to 5·10⁸ s | Identical results. |

## Known limitations

1. **Truncated signals are not detected automatically.** From the data alone,
   a truncated signal is hard to tell apart from a background trend on that
   side. An automatic test based on the BIC was prototyped and dropped: it
   found 3/10 truncated signals with `max_order=2` and 10/10 with
   `max_order=1`. The user therefore declares it with `truncated='start'` or
   `'end'`. The background is then extrapolated from one side only, so it is
   reliable only if it is close to linear.
2. **T90 is underestimated for faint tails.** Durations are computed inside
   the detected signal range. This is the same as in the Poisson mode.
3. **σ must be right.** An underestimated σ produces spurious blocks; an
   overestimated σ hides weak signals.
   - For bright or long bursts, prefer `'window'` or `refit_sigma=True`.
   - With ≲ 5 counts per bin, use the Poisson mode.
4. **Prior range.** The prior is calibrated for 32–4096 bins and
   0.01 ≤ p0 ≤ 0.3.

**Pre-existing issues, not changed (for compatibility).**

- `Polynomial` fails with large absolute times (≳ 10⁵ s).
- `Polynomial._eval_basis` modifies `tstop` in place.
- The bounds of the buffer around the signal are slightly asymmetric.

## Decisions

- **Truncation:** declared by the user (`truncated='start'|'end'`), not
  detected automatically.
- **`IndexError` fix:** kept.
- **COSI:** the COSI pipelines will import these classes directly from
  gdt-core instead of the copy in bc-tools.

## Files changed

- `src/gdt/misc/bayesian_blocks.py`
- `src/gdt/core/background/binned.py`
- `src/gdt/core/temporal/bayesian_lc.py`
- `src/gdt/core/temporal/__init__.py`
- `tools/calibrate_gaussian_ncp_prior.py` (new): reproduces the prior
  calibration. It is not packaged.
- tests:
  - `tests/misc/test_bayesian_blocks.py` (new)
  - `tests/core/background/test_background.py`
  - `tests/core/temporal/test_bayesian_blocks_lc.py`

Trailing whitespace was stripped in `bayesian_lc.py`; review the diff with
`git diff -w`.

```bash
pip install -e ".[test]" && pytest tests/misc tests/core/background tests/core/temporal
```
