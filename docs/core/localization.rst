Far-field source localization
=============================

A local response table describes the rate expected in each detector and
channel group at a fixed spectral shape and normalization. The common
:class:`~gdt.core.localization.LocalLocTable` interface handles exposure and
spacecraft attitude. Two table types use different native sky grids.

* :class:`~gdt.core.localization.HealpixLocalLocTable` interpolates folded
  rates between four neighboring HEALPix pixels. Create it with
  ``InstrumentResponse.fold_spectrum`` or use ``.open(filename)`` for a
  bc-tools ``LocalLocTable`` HDF5 group. Its per-detector rates have shape
  ``(pixel, group)`` and channel masks have shape ``(group, channel)``.
* :class:`~gdt.core.localization.SkyGridLocalLocTable` retains the ordered
  directions of a targeted-search table. Its input is already folded for
  one spectral template. It uses the nearest tabulated direction on the
  sphere for each query, including across longitude zero. Selecting exact
  native coordinates retrieves the original samples.

Reading pre-folded templates
----------------------------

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

    from gdt.core.localization import localize, profile_likelihood

    # Use a mission frame from spacecraft data, for example frame = poshist.at(t).
    result = localize(table, observed_counts, background_counts,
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

Worked example
--------------

The :doc:`Fermi/GBM localization notebook <../examples/GBM_atmospheric_localization>`
uses the same observed counts, interval, spectral template, and visible sky to
compare direct templates with direct plus atmospheric templates. Its example
helper implements the instrument-specific calibration and verifies the public
data against checksums before use.

Reference/API
-------------

.. automodapi:: gdt.core.localization
   :inherited-members:
