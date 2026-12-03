"""Poisson localization of a far-field source with unknown nonnegative strength."""

from dataclasses import dataclass

import astropy.units as u
from astropy.coordinates import SkyCoord
import healpy as hp
import numpy as np
from scipy.special import gammaln, logsumexp, xlogy
from scipy.stats import chi2

from ..healpix import HealPixLocalization
from .fast_norm_fit import FastNormFit


def _observed(values):
    if isinstance(values, u.Quantity):
        values = values.to_value(u.ct)
    return np.atleast_1d(np.asarray(values, dtype=float))


def profile_likelihood(expected, counts, background):
    """Profile one common nonnegative source normalization per direction.

    expected maps detectors to reference source counts (direction, group).
    counts and background map the same detectors to observed and expected
    background counts for those groups. Returns (log likelihood per direction,
    background-only log likelihood, dimensionless scale per direction). A
    direction with no source response has undefined scale (NaN) and the
    background-only log likelihood.
    """
    if not expected or set(expected) != set(counts) or set(expected) != set(background):
        raise ValueError('expected, observed and background detectors must agree')
    sources, observations, backgrounds = [], [], []
    for det in expected:
        data, bkg = _observed(counts[det]), _observed(background[det])
        source = _observed(expected[det])
        if source.ndim != 2 or data.ndim != 1 or bkg.shape != data.shape or source.shape[1] != data.size:
            raise ValueError(f'group shapes disagree for {det}')
        for arr in (data, source, bkg):
            if not arr.size or not np.all(np.isfinite(arr)) or np.any(arr < 0):
                raise ValueError('counts and expectations must be finite and nonnegative')
        observations.append(data)
        backgrounds.append(bkg)
        sources.append(source)
    data = np.concatenate(observations)
    bkg = np.concatenate(backgrounds)
    source = np.concatenate(sources, axis=1)
    null = np.sum(xlogy(data, bkg) - bkg - gammaln(data + 1))
    loglike, scale = np.empty(source.shape[0]), np.empty(source.shape[0])
    fitter = FastNormFit()
    # Limit peak array size for fine grids and large detector collections.
    batch = max(1, 65536 // data.size)
    for start in range(0, source.shape[0], batch):
        part = slice(start, start + batch)
        rows = source[part]
        ts, fitted, _, failed = fitter._solve_rows(data, bkg, rows)
        if np.any(failed):
            unidentifiable = ~np.any(rows > 0, axis=1)
            impossible = np.any((rows == 0) & (data > 0) & (bkg == 0), axis=1)
            if np.any(failed & ~(unidentifiable | impossible)):
                raise RuntimeError('Poisson template normalization fit did not converge')
        scale[part] = fitted
        if np.isfinite(null):
            loglike[part] = null + ts / 2
        else:
            # TS is infinite where a source explains a positive count with
            # zero background. Compare directions by absolute log likelihood.
            mean = bkg + np.where(np.isfinite(fitted), fitted, 0.)[:, None] * rows
            loglike[part] = (xlogy(data, mean) - mean - gammaln(data + 1)).sum(axis=1)
    return loglike, null, scale


def _icrs_pixels(nside, pixels):
    lon, lat = hp.pix2ang(nside, pixels, lonlat=True)
    return SkyCoord(lon * u.deg, lat * u.deg, frame='icrs')


@dataclass
class LocalizationResult:
    """ICRS RING maps of the fitted amplitude, likelihood and sky probability.

    probability is the normalized profile likelihood times a directional prior.
    Its credible regions differ from likelihood-ratio confidence regions.
    """
    probability: HealPixLocalization
    log_likelihood: np.ndarray
    null_log_likelihood: float
    scale: np.ndarray
    reference_amplitude: u.Quantity

    @property
    def amplitude(self):
        """Fitted template normalization with the reference amplitude's units."""
        return self.scale * self.reference_amplitude

    @property
    def ts(self):
        """Twice the log likelihood ratio to the background-only model."""
        if np.isneginf(self.null_log_likelihood):
            return np.where(np.isfinite(self.log_likelihood), np.inf, np.nan)
        return np.maximum(0., 2 * (self.log_likelihood - self.null_log_likelihood))

    @property
    def best_position(self):
        """ICRS center of the most probable pixel, including the prior."""
        return _icrs_pixels(self.probability.nside, np.argmax(self.probability.prob))

    @property
    def best_fit_position(self):
        """ICRS center of the maximum-likelihood pixel."""
        return _icrs_pixels(self.probability.nside, np.argmax(self.log_likelihood))

    def credible_area(self, containment=0.9):
        """Smallest number of whole pixels enclosing at least the requested mass."""
        if not 0 < containment <= 1:
            raise ValueError('containment must be in (0, 1]')
        probability = self.probability.prob
        ordered = np.sort(probability[probability > 0])[::-1]
        cumulative = np.cumsum(ordered)
        pixels = min(len(ordered), np.searchsorted(cumulative, containment) + 1)
        return pixels * self.probability.pixel_area * u.deg**2

    def ts_area(self, containment=0.9):
        """Area of the nominal two-coordinate likelihood-ratio confidence region."""
        if not 0 < containment < 1:
            raise ValueError('containment must be between zero and one')
        delta = 2 * (np.max(self.log_likelihood) - self.log_likelihood)
        return np.count_nonzero(delta <= chi2.ppf(containment, 2)) * self.probability.pixel_area * u.deg**2


def localize(table, counts, background, *, frames, exposures, nside, prior=None):
    """Localize counts on an ICRS RING HEALPix grid.

    Project the table using observing frames and live exposures, then fit the
    template normalization separately at each sky position. prior is an
    optional array of probability masses or a HealPixLocalization on the same
    ICRS grid. A zero prior masks a direction. The default is uniform on sky.
    """
    if not isinstance(nside, (int, np.integer)) or not hp.isnsideok(nside):
        raise ValueError('invalid HEALPix nside')
    pixel = np.arange(hp.nside2npix(nside))
    expected = table.expected_counts(_icrs_pixels(nside, pixel), frames=frames, exposures=exposures)
    loglike, null, scale = profile_likelihood(expected, counts, background)
    logmass = loglike.copy()
    if prior is not None:
        prior = np.asarray(prior.prob if isinstance(prior, HealPixLocalization) else prior, dtype=float)
        if (prior.shape != pixel.shape or not np.all(np.isfinite(prior)) or np.any(prior < 0)
                or not np.any(prior > 0)):
            raise ValueError('prior must contain nonnegative finite masses on the same RING grid')
        with np.errstate(divide='ignore'):
            logmass += np.log(prior)
    if not np.any(np.isfinite(logmass)):
        raise ValueError('no sky position has both finite likelihood and nonzero prior')
    probability = HealPixLocalization.from_data(np.exp(logmass - logsumexp(logmass)))
    return LocalizationResult(probability, loglike, null, scale, table.amplitude)
