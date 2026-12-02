"""Geometry conventions used by all-sky responses and rate tables."""

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord

from ..coords import SpacecraftFrame


def ordering_name(ordering):
    if isinstance(ordering, bytes):
        ordering = ordering.decode('ascii')
    value = str(ordering).lower()
    if value not in ('ring', 'nested'):
        raise ValueError("HEALPix ordering must be 'ring' or 'nested'")
    return value


def angles(coords):
    """Colatitude and eastward longitude of far-field spacecraft directions."""
    coords = SkyCoord(coords)
    if not isinstance(coords.frame, SpacecraftFrame):
        raise ValueError('directions must be in a GDT spacecraft frame')
    if coords.spherical.distance.unit != u.one:
        raise ValueError('expected far-field directions without a physical distance')
    return np.pi / 2 - coords.spherical.lat.rad, coords.spherical.lon.rad
