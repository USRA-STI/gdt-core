"""HEALPix ordering and spacecraft-frame angle conventions for all-sky tables."""

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord

from .spacecraft import SpacecraftFrame


def _standardize_healpix_ordering(ordering):
    """Return the lowercase HEALPix ordering name from text or ASCII bytes."""
    if isinstance(ordering, bytes):
        ordering = ordering.decode('ascii')
    value = str(ordering).lower()
    if value not in ('ring', 'nested'):
        raise ValueError("HEALPix ordering must be 'ring' or 'nested'")
    return value


def _standardize_sc_frame_angles(coords):
    """Return colatitude and eastward longitude in radians for far-field spacecraft directions."""
    coords = SkyCoord(coords)
    if not isinstance(coords.frame, SpacecraftFrame):
        raise ValueError('directions must be in a GDT spacecraft frame')
    if coords.spherical.distance.unit != u.one:
        raise ValueError('expected far-field directions without a physical distance')
    return np.pi / 2 - coords.spherical.lat.rad, coords.spherical.lon.rad
