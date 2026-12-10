"""Photon weights shared by individual and all-sky response matrices."""

import numpy as np
from scipy.integrate import trapezoid

from ..spectra.functions import Function, Mono, SuperFunction


def photon_flux(function, params, lower, upper, method):
    """Photon flux per incident bin in ph cm^-2 s^-1."""
    # Function.integrate uses either free or full parameters. Match this
    # convention when a GDT model instance is passed to the centroid rule.
    if hasattr(function, 'fit_eval'):
        evaluate = function.eval if len(params) == function.nparams else function.fit_eval
    else:
        evaluate = function
    if method not in ('centroid', 'integral'):
        raise ValueError("method must be 'centroid' or 'integral'")
    # Rsp and the fitters also take bound model.eval and model.fit_eval
    # callbacks. Use the same bin integral for those public entry points.
    model = getattr(function, '__self__', None)
    if isinstance(model, Function):
        if function == model.eval and len(params) == model.nparams:
            function = model
        elif getattr(function, '__func__', None) is Function.fit_eval and len(params) == sum(model.free):
            function = model
    if isinstance(function, SuperFunction) and function._line_terms is not None:
        return sum(photon_flux(term, values, lower, upper, method)
                   for term, values in function._line_terms_with_params(params))
    # A delta line is a distribution. Its bin weights are exact even for
    # callers using the default centroid rule, including spectral fitters.
    if method == 'centroid' and not isinstance(function, Mono):
        return evaluate(params, np.sqrt(lower * upper)) * (upper - lower)
    if hasattr(function, 'integrate'):
        return np.asarray([function.integrate(params, (lo, hi))
                           for lo, hi in zip(lower, upper)])
    # Use the same log grid and trapezoid rule as GDT Function.integrate
    # for plain callables accepted by the pre-existing public API.
    flux = []
    for lo, hi in zip(lower, upper):
        energy = np.geomspace(lo, hi, 1000)
        flux.append(trapezoid(evaluate(params, energy), energy))
    return np.asarray(flux)


def fold_matrix(matrix, weights):
    """Apply incident photon weights on the penultimate (photon) axis."""
    return np.matmul(weights, matrix)
