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
    """Fit a common nonnegative source scale to all detector groups at each trial direction.

    Args:
        expected (dict): Source counts at the reference normalization. Values have
            shape (directions, groups) for each detector.
        counts (dict): Observed counts by detector, with one value per channel group.
        background (dict): Expected background counts in the same detector groups.

    Returns:
        tuple: Profiled log likelihood per direction, scalar background-only log
            likelihood, and dimensionless fitted scale per direction. A flat response
            has undefined scale (NaN).

    Raises:
        ValueError: Detector sets, group shapes or count values are invalid.
        RuntimeError: The normalization fit fails to converge for an identifiable direction.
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
    """The result of profiling a source template on an ICRS HEALPix sky grid.

    Use :meth:`from_table` to fit detector counts. For a result constructed
    directly, supply all map arrays in the same pixel order as the probability.

    Args:
        probability (:class:`~gdt.core.healpix.HealPixLocalization`): Normalized
            sky probability including the prior, in ICRS RING order.
        log_likelihood (numpy.ndarray): Profiled Poisson log likelihood per pixel.
        null_log_likelihood (float): Log likelihood of the background-only model.
        scale (numpy.ndarray): Dimensionless best-fit source scale per pixel.
        reference_amplitude (astropy.units.Quantity): Reference flux or normalization
            at which the source table was computed.
    """
    probability: HealPixLocalization
    log_likelihood: np.ndarray
    null_log_likelihood: float
    scale: np.ndarray
    reference_amplitude: u.Quantity

    @classmethod
    def from_table(cls, table, counts, background, *, frames, exposures, nside, prior=None):
        """Fit a folded response table and create a localization on an ICRS RING grid.

        Each pixel has one source scale shared by all its detector groups.
        The probability map is the normalized product of profile likelihood and prior.

        Args:
            table (:class:`~gdt.core.localization.LocalLocTable`): Folded rates
                for one spectral template.
            counts (dict): Observed counts by detector, with one value per channel group.
            background (dict): Expected background counts in the same detector groups.
            frames (:class:`~gdt.core.coords.SpacecraftFrame` or sequence): Spacecraft attitude(s)
                during the observation.
            exposures (array-like, astropy.time.TimeDelta, or dict): Live time per attitude,
                in seconds or time quantities. Use a single sequence for all detectors or
                map each detector name to its own sequence.
            nside (int): HEALPix resolution of the output ICRS RING map.
            prior (array-like or :class:`~gdt.core.healpix.HealPixLocalization`, optional):
                Nonnegative prior masses at the output pixel centers in RING order. Zero
                excludes a pixel. The default is uniform over the sky.

        Returns:
            :class:`LocalizationResult`: Probability map, log likelihoods, source scale
                and reference amplitude for the trial sky.

        Raises:
            ValueError: The sky grid or prior is invalid, or no allowed pixel has
                finite likelihood.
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
        return cls(probability, loglike, null, scale, table.amplitude)

    @property
    def amplitude(self):
        """(astropy.units.Quantity): Fitted amplitude per pixel in the reference amplitude's units."""
        return self.scale * self.reference_amplitude

    @property
    def ts(self):
        """(numpy.ndarray): Twice the log likelihood ratio to the background-only model per pixel."""
        if np.isneginf(self.null_log_likelihood):
            return np.where(np.isfinite(self.log_likelihood), np.inf, np.nan)
        return np.maximum(0., 2 * (self.log_likelihood - self.null_log_likelihood))

    @property
    def best_position(self):
        """(astropy.coordinates.SkyCoord): ICRS center of the highest-probability pixel, including the prior."""
        return _icrs_pixels(self.probability.nside, np.argmax(self.probability.prob))

    @property
    def best_fit_position(self):
        """(astropy.coordinates.SkyCoord): ICRS center of the maximum-likelihood pixel, before applying the prior."""
        return _icrs_pixels(self.probability.nside, np.argmax(self.log_likelihood))

    def credible_area(self, containment=0.9):
        """Calculate the smallest whole-pixel area enclosing a given probability mass.

        Args:
            containment (float, optional): Enclosed probability in (0, 1]. Default is 0.9.

        Returns:
            astropy.units.Quantity: Area in square degrees, including the prior.
        """
        if not 0 < containment <= 1:
            raise ValueError('containment must be in (0, 1]')
        probability = self.probability.prob
        ordered = np.sort(probability[probability > 0])[::-1]
        cumulative = np.cumsum(ordered)
        pixels = min(len(ordered), np.searchsorted(cumulative, containment) + 1)
        return pixels * self.probability.pixel_area * u.deg**2

    def ts_area(self, containment=0.9):
        """Calculate the nominal two-coordinate likelihood-ratio confidence area.

        Args:
            containment (float, optional): Confidence level in (0, 1). Default is 0.9.

        Returns:
            astropy.units.Quantity: Area in square degrees within the chi-squared
                threshold of the maximum log likelihood.
        """
        if not 0 < containment < 1:
            raise ValueError('containment must be between zero and one')
        delta = 2 * (np.max(self.log_likelihood) - self.log_likelihood)
        return np.count_nonzero(delta <= chi2.ppf(containment, 2)) * self.probability.pixel_area * u.deg**2


def localize(table, counts, background, *, frames, exposures, nside, prior=None):
    """Fit a response table using :meth:`LocalizationResult.from_table`.

    Args:
        table (:class:`~gdt.core.localization.LocalLocTable`): Folded rates
            for one spectral template.
        counts (dict): Observed counts by detector, with one value per channel group.
        background (dict): Expected background counts in the same detector groups.
        frames (:class:`~gdt.core.coords.SpacecraftFrame` or sequence): Spacecraft attitude(s)
            during the observation.
        exposures (array-like, astropy.time.TimeDelta, or dict): Live time per attitude,
            in seconds or time quantities. Use a single sequence for all detectors or
            map each detector name to its own sequence.
        nside (int): HEALPix resolution of the output ICRS RING map.
        prior (array-like or :class:`~gdt.core.healpix.HealPixLocalization`, optional):
            Nonnegative prior masses at the output pixel centers in RING order. Zero
            excludes a pixel. The default is uniform over the sky.

    Returns:
        :class:`LocalizationResult`: Probability map, log likelihoods, source scale
            and reference amplitude for the trial sky.
    """
    return LocalizationResult.from_table(table, counts, background, frames=frames,
                                         exposures=exposures, nside=nside, prior=prior)
