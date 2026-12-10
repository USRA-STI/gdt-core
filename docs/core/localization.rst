.. _core-localization:

*************************************************************
Far-field source localization (:mod:`~gdt.core.localization`)
*************************************************************

A local response table describes the rate expected in each detector and
channel group at a fixed spectral shape and normalization. The common
:class:`~gdt.core.localization.LocalLocTable` interface handles exposure and
spacecraft attitude. Two table types use different native sky grids.

* :class:`~gdt.core.localization.HealpixLocalLocTable` interpolates folded
  rates between four neighboring HEALPix pixels. Create it with
  :meth:`~gdt.core.data_primitives.ResponseMatrixGrid.fold_spectrum` or use ``.open(filename)`` for a
  bc-tools ``LocalLocTable`` HDF5 group. Its per-detector rates have shape
  ``(pixel, group)`` and channel masks have shape ``(group, channel)``.
* :class:`~gdt.core.localization.SkyGridLocalLocTable` retains the ordered
  directions of a targeted-search table. Its input is already folded for
  one spectral template. It uses the nearest tabulated direction on the
  sphere for each query, including across longitude zero. Selecting exact
  native coordinates retrieves the original samples.

Building a table from rates
---------------------------

Use :meth:`~gdt.core.localization.HealpixLocalLocTable.from_data` for
pre-folded rates in HEALPix order. The following one-channel example has one
detector and 12 spacecraft directions (NSIDE 1). A source with the reference
flux produces 12 counts/s in pixel 4.

.. code-block:: python

    import numpy as np
    from gdt.core.localization import HealpixLocalLocTable

    rates = np.full((12, 1), 2.0)
    rates[4, 0] = 12.0
    table = HealpixLocalLocTable.from_data({"det-A": rates}, ordering="ring")

For arrays sampled on a custom grid, use
:meth:`~gdt.core.localization.SkyGridLocalLocTable.from_data` and pass the
spacecraft directions in array order. Both factories take counts/s grouped
in measured channels. Their optional channel masks describe those groups.

Reading pre-folded templates
----------------------------

For the published Fermi/GBM templates, use
:meth:`~gdt.core.localization.SkyGridLocalLocTable.open_targeted_search`.
It uses the reader and native sky grid from
`gamma-ray-targeted-search <https://github.com/USRA-STI/gamma-ray-targeted-search>`_.
The GDT checkout links to the tested version of that repository. To use
this reader, install ``astro-gdt-fermi`` and run the following from the GDT
checkout before starting Python or Jupyter:

.. code-block:: bash

    git submodule update --init .external/gamma-ray-targeted-search
    export PYTHONPATH="$PWD/.external/gamma-ray-targeted-search${PYTHONPATH:+:$PYTHONPATH}"

With a wheel installation, clone the linked repository at tag ``v1.1.0``
and add that checkout directory to ``PYTHONPATH`` instead.

Pass the extracted ``templates/GBM`` directory, a spacecraft frame, and the
spectral template and detectors to select. The atmospheric and combined
responses use the frame at the time of interest to locate Earth relative
to the instrument. The worked example below shows how to obtain the files
and frame.

.. code-block:: python

    from astropy import units as u
    from gdt.core.localization import SkyGridLocalLocTable

    table = SkyGridLocalLocTable.open_targeted_search(
        "templates/GBM", component="combined", frame=frame,
        detectors=["n0", "n1"], template_index=1, template_name="normal",
        amplitude=1 * u.ph / (u.cm**2 * u.s),
    )

For other missions or standalone arrays, use
:meth:`~gdt.core.localization.SkyGridLocalLocTable.from_npy` directly.
Targeted-search NPY arrays use the axis order ``(template, direction, channel,
detector)``. The file does not encode detector names, coordinates or the
spectral parameters. Supply the detector indices within each file, the
template identity and index, its reference amplitude, and the native spacecraft
directions in the same order as the array. Group files may differ in detector
and channel count. In a mission application the caller can combine direct and
atmospheric rates and account for occultation using the observing geometry.

.. code-block:: python

    from astropy import units as u
    from astropy.coordinates import SkyCoord
    from gdt.core.coords import SpacecraftFrame
    from gdt.core.localization import SkyGridLocalLocTable

    # native_az and native_el are the ordered azimuth and elevation quantities
    # that accompany the calibration. The array contains rates for each point.
    directions = SkyCoord(az=native_az, el=native_el, frame=SpacecraftFrame())
    table = SkyGridLocalLocTable.from_npy(
        {"crystals": "direct.npy"},
        detector_map={"det-A": ("crystals", 0), "det-B": ("crystals", 1)},
        directions=directions, template_index=1, template_name="nominal",
        amplitude=1 * u.ph / (u.cm**2 * u.s),
    )

A table stores counts/s at its stated reference flux, or at a dimensionless
template normalization. Record the energy band defining an integrated photon
flux with the template identity. A fitted scale of two predicts twice these
rates. To predict counts for a given fluence, divide fluence by the wall
duration to obtain mean flux, divide by the reference flux, then multiply the
reference counts by that dimensionless factor. With full livetime, doubling
the duration at fixed fluence halves the flux and leaves counts unchanged.
Measured detector livetimes account for dead time separately.

Projecting and fitting
----------------------

Use GDT spacecraft frames at the observation time, with the spacecraft's
orientation, to rotate every ICRS trial direction into local axes. For a
varying attitude, pass multiple frames and matching live exposures. A
dictionary of exposure sequences enables a different livetime for each
detector. Supply counts and background in identical, disjoint channel groups.

.. code-block:: python

    from gdt.core.localization import LocalizationResult, profile_likelihood

    # Use a mission frame from spacecraft data, for example frame = poshist.at(t).
    result = LocalizationResult.compute(
        table, observed_counts, background_counts,
        frames=frame, exposures=live_seconds, nside=32)
    position = result.best_position
    probability = result.probability  # GDT HealPixLocalization in ICRS/RING
    credible_area = result.credible_area(0.9)
    confidence_area = result.ts_area(0.9)

    # Evaluate in a caller-defined trial order, for comparison on a native grid.
    expected = table.expected_counts(trial_icrs, frames=frame, exposures=live_seconds)
    loglike, null, scale = profile_likelihood(expected, observed_counts, background_counts)

For each direction, the model is an independent Poisson count in each
measurement with mean equal to the background plus a common nonnegative scale
times the template source counts. Background counts are treated as known.
The test statistic is twice the difference between the profiled and
background-only log likelihoods. The probability map normalizes the profiled
likelihood times the sky prior over equal-area pixels. Supply ``prior=`` as
probability masses in the output ICRS RING order. Zero prior gives zero
probability, including when masking Earth-occulted pixels.
``best_fit_position`` locates the maximum likelihood and ``best_position``
includes the prior. The nominal two-coordinate likelihood-ratio confidence
area uses a chi-squared threshold. Probability-map containment uses enclosed
probability mass.

The function :func:`~gdt.core.localization.localize` accepts the same inputs
and returns the same :class:`~gdt.core.localization.LocalizationResult`.

Fitting the source amplitude
----------------------------

:class:`~gdt.core.localization.FastNormFit` is the normalization solver used by
``profile_likelihood`` and ``localize``. It adapts the Newton iterations and
final Halley update of the
`bc-tools implementation <https://gitlab.com/burstcube/bc-tools/-/blob/c849285aca3dbc3788879d4c03a2d9852fca82b2/bctools/fitting/fast_norm_fit.py>`_.
The derivatives follow from the Poisson log likelihood with fixed background.
Each sky position has one fitted source normalization shared by all its
detectors and channel groups. Positions are evaluated in batches.

.. code-block:: python

    from gdt.core.localization import FastNormFit

    # Three counts against three expected background counts. The template
    # predicts one source count per unit amplitude.
    ts, scale, error, failed = FastNormFit().solve([3], [3], [1])
    # ts = 0, scale = 0, error = sqrt(3), failed = False

With finite background-only likelihood, an identifiable normalization whose
first derivative is exactly zero at zero flux is returned immediately. The
uncertainty comes from the curvature, :math:`\sqrt{-2/TS''(0)}`. An
entirely zero response has a flat likelihood equal to the null. Its TS is
zero, while its scale and error are NaN and the standalone fit returns
``failed=True``. The localization probability map retains that null likelihood.

If a channel has positive counts on zero background, its null log likelihood
is minus infinity. For directions that can explain the counts, the solver
starts at a positive lower bound on the maximum and uses the same Newton
and Halley equations. Such directions have infinite TS against the null;
the sky map compares their **absolute log likelihoods**. A direction
predicting zero total counts for an occupied channel at every scale has
minus-infinite log likelihood and undefined scale.

Worked example
--------------

This Fermi/GBM example uses the same observed counts, interval, spectral
template and visible sky to compare direct templates with direct plus
atmospheric templates.

.. toctree::
   :maxdepth: 1

   ../examples/GBM_atmospheric_localization

Reference/API
-------------

.. automodapi:: gdt.core.localization
   :inherited-members:
