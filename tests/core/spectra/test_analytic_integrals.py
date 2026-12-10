"""Bin-integrated spectra compared with independent density quadrature."""
import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.integrate import quad

from gdt.core.data_primitives import ResponseMatrix
from gdt.core.spectra.functions import Band, Comptonized, Function, GaussLine, Mono, PowerLaw


@pytest.mark.parametrize("model, params, bounds", [
    (PowerLaw(), [0.5, -1, 73], (3, 300)),
    (PowerLaw(), [0.5, -2 + 1e-10, 73], (20, 600)),
    (Comptonized(), [0.2, 80, -1, 50], (3, 150)),
    (Comptonized(), [0.2, 80, -1 + 1e-9, 50], (0.01, 0.02)),
    (Comptonized(), [0.2, 80, -1 - 1e-9, 50], (2, 550)),
    (Comptonized(), [0.2, 80, -1.6, 50], (2, 550)),
    (Comptonized(), [0.2, 80, -0.5, 50], (3000, 3010)),
    (Comptonized(), [0.2, 80, -1.3, 50], (12, 12.00000001)),
    (Band(), [0.4, 100, -0.8, -2.3, 70], (2, 90)),     # below the break at 125
    (Band(), [0.4, 100, -0.8, -2.3, 70], (50, 350)),   # straddles the break
    (Band(), [0.4, 100, -0.8, -2.3, 70], (160, 800)),  # above the break
])
def test_continuum_moments(model, params, bounds):
    lower, upper = bounds
    for energy in (False, True):
        def density(x):
            return model.eval(params, np.array([x]))[0] * (x if energy else 1)
        points = []
        if isinstance(model, Band):
            _, peak, alpha, beta, _ = params
            join = (alpha - beta) * peak / (2 + alpha)
            if lower < join < upper:
                points.append(join)
        expected = quad(density, lower, upper, points=points, epsabs=0, epsrel=1e-12)[0]
        expected *= 1.602e-9 if energy else 1
        actual = model.integrate(params, bounds, num_points=2, log=False, energy=energy)
        assert_allclose(actual, expected, atol=0, rtol=1e-10)
        assert model.integrate(params, (upper, lower), energy=energy) == -actual
        assert model.integrate(params, (lower, lower), energy=energy) == 0


def test_fixed_params_and_integer_arrays():
    pl = PowerLaw()
    pl.free = [False, True, False]
    pl.default_values = [1, 0, 100]
    expected = (2.0**3 - 1.0) / (3 * 100**2)
    assert_allclose(pl.integrate([2], (1, 2)), expected)
    assert_allclose(pl.integrate(np.array([1, 2, 100]), (1, 2)), expected)
    assert_allclose(pl.integrate([1., 200., 100.], (0.01, 100.)), 100./201)
    with pytest.raises(ValueError, match='number of parameters'):
        pl.integrate([1, 2], (1, 2))


@pytest.mark.parametrize("lo_sigma, hi_sigma", [(-2, 3), (-10, -9), (8, 9), (0, 1e-8)])
def test_gaussian_line_moments(lo_sigma, hi_sigma):
    amp, center, sigma = 2.0, 170., 1.5
    lower, upper = center + lo_sigma*sigma, center + hi_sigma*sigma
    model = GaussLine()
    # Fixed FWHM and free amplitude/centroid exercise the line's fit interface.
    model.default_values = [amp, center, 2.35482*sigma]
    model.free = [True, True, False]
    for energy in (False, True):
        def density(t):
            # Using a fractional bin coordinate retains significant digits in a tiny bin.
            z = (lower - center + t * (upper - lower)) / sigma
            dnde = amp * np.exp(-0.5*z*z) / (sigma * np.sqrt(2*np.pi))
            return dnde * (lower + t*(upper - lower) if energy else 1)
        expected = (upper - lower) * quad(density, 0, 1, epsabs=0, epsrel=1e-12)[0]
        expected *= 1.602e-9 if energy else 1
        actual = model.integrate([amp, center], (lower, upper), energy=energy)
        assert_allclose(actual, expected, atol=0, rtol=1e-10)


def test_line_folding_across_photon_edges():
    # A narrow line exactly on an edge splits evenly. The centroid rule can
    # miss such a line. A delta line instead belongs to one half-open bin.
    edges = np.array([90, 100, 110])
    matrix = ResponseMatrix(np.eye(2), edges[:-1], edges[1:], [0, 1], [1, 2])
    model = GaussLine()
    assert_allclose(matrix.fold_spectrum(model, [4., 100., 1e-4], method='integral'), [2, 2])
    assert_allclose(matrix.fold_spectrum(model, [4., 100., 0.0], method='integral'), [0, 4])
    assert model.integrate([4., 100., 0.0], (100, 110), energy=True) == 400 * 1.602e-9


def test_integral_fold_with_mask_and_exposure():
    edges = np.array([90., 100., 110.])
    matrix = ResponseMatrix(np.eye(2), edges[:-1], edges[1:], [0, 1], [1, 2])
    # Half of the line falls in the selected channel: 2 counts/s for 3 seconds.
    spectrum = matrix.fold_spectrum(GaussLine(), [4., 100., 0.1],
                                    channel_mask=[False, True], exposure=3., method='integral')
    assert_allclose(spectrum.lo_edges, [1.])
    assert_allclose(spectrum.hi_edges, [2.])
    assert_allclose(spectrum.rates, [2.])
    assert_allclose(spectrum.counts, [6.])


def test_gaussian_tail_energy_flows_into_positive_bins():
    # In the left tail the mean and endpoint terms have opposite signs.
    model = GaussLine()
    params = [1., 9., 2.35482]
    lo, hi = 0., 0.2
    expected = quad(lambda x: x * np.exp(-0.5*(x-9)**2) / np.sqrt(2*np.pi), lo, hi,
                    epsabs=0, epsrel=1e-12)[0]
    assert_allclose(model.integrate(params, (lo, hi), energy=True), expected*1.602e-9,
                    atol=0, rtol=1e-10)


def test_customized_model_keeps_its_own_density():
    class SquaredPowerLaw(PowerLaw):
        def eval(self, params, x):
            return super().eval(params, x)**2

    model = SquaredPowerLaw()
    params = [3., 1., 10.]
    assert model.integrate(params, (1., 5.)) == Function.integrate(model, params, (1., 5.))


def test_custom_fit_eval_keeps_its_free_parameter_integral():
    class ScaledFit(PowerLaw):
        def fit_eval(self, params, x, **kwargs):
            return 3 * super().fit_eval(params, x, **kwargs)

    model = ScaledFit()
    assert model.integrate([1., 2.], (1., 5.)) == Function.integrate(model, [1., 2.], (1., 5.))
    assert model.integrate([1., 2., 100.], (1., 5.)) == PowerLaw().integrate([1., 2., 100.], (1., 5.))


def test_integrable_infinite_limits():
    assert_allclose(PowerLaw().integrate([1., -2., 1.], (2, np.inf)), 0.5)
    cutoff = Comptonized()
    params = [0.1, 100, -1.2, 80]
    expected = quad(lambda x: cutoff.eval(params, x), 2, np.inf)[0]
    assert_allclose(cutoff.integrate(params, (2, np.inf)), expected)
    line = GaussLine()
    assert_allclose(line.integrate([3., 50., 1.], (-np.inf, np.inf), energy=True),
                    150 * 1.602e-9)

@pytest.mark.parametrize("line_energy,expected", [
    (9.99, [0, 0]), (10, [3, 0]), (12.5, [3, 0]),
    (20, [0, 3]), (30, [0, 0]), (30.01, [0, 0]),
])
def test_mono_line_moments_and_edges(line_energy, expected):
    line = Mono()
    line.default_values = [1., line_energy]
    for bounds, photons in zip([(10., 20.), (20., 30.)], expected):
        assert line.integrate([3], bounds) == photons
        energy_flux = line.integrate([3, line_energy], bounds, energy=True)
        assert energy_flux == photons * line_energy * 1.602e-9
        assert line.integrate([3], bounds[::-1]) == -photons
    assert line.integrate([3], (line_energy, line_energy)) == 0


def test_independent_line_energies_in_same_fit():
    first, second = Mono(), Mono()
    first.default_values[1] = 30
    second.default_values[1] = 90
    model = first + second
    assert model.integrate([4, 7], (20, 70)) == 4
    assert model.integrate([4, 7], (70, 100)) == 7


def test_mono_pointwise_and_invalid_parameters():
    line = Mono()
    for callback, params in [(line.eval, [2., 50.]), (line.fit_eval, [2.])]:
        with pytest.raises(ValueError, match='no pointwise photon density'):
            callback(params, np.array([10., 50., 100.]))
    for params in [[-1, 100], [np.nan, 100], [1, 0], [1, np.inf]]:
        with pytest.raises(ValueError, match='must be finite'):
            line.integrate(params, (10., 100.))
    assert line.integrate([0., 50.], (10., 100.)) == 0


def test_additive_mono_integral_and_folding():
    edges = np.array([1., 4., 16.])
    drm = ResponseMatrix(np.eye(2), edges[:-1], edges[1:], [1, 2], [2, 3])
    continuum = PowerLaw()
    continuum.default_values = [1., -1., 1.]
    line = Mono()
    line.default_values = [3., 4.]
    model = continuum + line
    params = [1., -1., 3.]  # fixed pivot and line energy
    assert_allclose(model.integrate(params, (1, 16)), np.log(16) + 3)
    assert_allclose(model.integrate(params, (1, 16), energy=True), (15 + 3*4) * 1.602e-9)

    for method, weight in [('integral', np.log(4)), ('centroid', 1.5)]:
        assert_allclose(drm.fold_spectrum(model.fit_eval, params, method=method),
                        [weight, weight + 3])
        # Combining a previous sum must leave its parameters and flux intact.
        two_lines = model + line
        assert_allclose(drm.fold_spectrum(two_lines, params + [2.], method=method),
                        [weight, weight + 5])
        assert_allclose(drm.fold_spectrum(model, params, method=method),
                        [weight, weight + 3])
    with pytest.raises(ValueError, match='Products containing a Mono'):
        model * PowerLaw()


def test_fit_integrated_line_flux_at_fixed_energy():
    from gdt.core.background.primitives import BackgroundSpectrum
    from gdt.core.data_primitives import EnergyBins, Gti
    from gdt.core.pha import Pha
    from gdt.core.response import Rsp
    from gdt.core.spectra.fitting import SpectralFitterChisq

    lo, hi = [50., 100.], [100., 200.]
    drm = ResponseMatrix(10 * np.eye(2), lo, hi, lo, hi)
    # A source of 3 ph/cm²/s gives 30 excess counts through a 10 cm² DRM
    # and 1 s exposure. The background contributes two counts per channel.
    counts = EnergyBins([2, 32], lo, hi, 1.)
    pha = Pha.from_data(counts, gti=Gti.from_list([(0., 1.)]))
    background = BackgroundSpectrum([2, 2], [1, 1], lo, hi, 1.)
    fitter = SpectralFitterChisq([pha], [background], [Rsp.from_data(drm)])
    fitter.fit(Mono())  # default fixed energy is the shared 100 keV edge
    assert fitter.success
    assert_allclose(fitter.parameters, [3.], atol=1e-5)
