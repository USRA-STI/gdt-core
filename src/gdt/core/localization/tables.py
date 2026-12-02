"""Spacecraft-frame tables of expected counts per second for a fixed template."""

from abc import ABC, abstractmethod
from collections.abc import Mapping
from operator import index

import astropy.units as u
from astropy.coordinates import SkyCoord, UnitSphericalRepresentation
from astropy.time import TimeDelta
import h5py
import healpy as hp
import numpy as np
from scipy.spatial import cKDTree

from ..coords import SpacecraftFrame
from ..response._sky import angles, ordering_name


def channel_groups(mask, num_channels):
    if mask is None:
        return np.eye(num_channels, dtype=bool)
    mask = np.asarray(mask)
    if (mask.dtype != bool or mask.ndim != 2 or mask.shape[1] != num_channels
            or not mask.shape[0] or np.any(~mask.any(axis=1))):
        raise ValueError('channel masks must be nonempty boolean (group, channel) arrays')
    if np.any(mask.sum(axis=0) > 1):
        raise ValueError('channel groups must be disjoint for independent count likelihoods')
    return mask


def _seconds(exposures):
    if isinstance(exposures, TimeDelta):
        exposures = exposures.to_value(u.s)
    return np.atleast_1d(u.Quantity(exposures, unit=u.s).to_value(u.s))


class LocalLocTable(ABC):
    """Expected detector/group rates in spacecraft axes for one spectral template.

    The reference amplitude is metadata defining the incident source used to
    calculate these rates. A fitted scale of one reproduces this template.
    """

    def __init__(self, rates, *, channel_masks, template_name, amplitude):
        if not rates:
            raise ValueError('at least one detector is required')
        self.template_name = template_name
        self.amplitude = u.Quantity(amplitude)
        if (not self.amplitude.isscalar or not np.isfinite(self.amplitude.value)
                or self.amplitude.value <= 0):
            raise ValueError('template amplitude must be finite and positive')
        flux = u.ph / (u.s * u.cm**2)
        supported = (u.one, flux, flux / u.keV, 1 / (u.s * u.cm**2),
                     1 / (u.s * u.cm**2 * u.keV), u.erg / (u.cm**2 * u.s))
        if not any(self.amplitude.unit.is_equivalent(unit) for unit in supported):
            raise ValueError('amplitude must be a dimensionless normalization or reference flux, not fluence')
        self.rates = {}
        self.channel_masks = {}
        if channel_masks is not None and set(channel_masks) != set(rates):
            raise ValueError('channel masks and rate tables must have the same detectors')
        for detector, values in rates.items():
            if not isinstance(detector, str) or not detector:
                raise ValueError('detectors must have nonempty string names')
            if isinstance(values, u.Quantity):
                values = values.to_value(u.ct / u.s)
            values = np.asarray(values)
            if (values.ndim != 2 or min(values.shape) == 0 or not np.all(np.isfinite(values))
                    or np.any(values < 0)):
                raise ValueError(f'expected finite nonnegative (direction, group) rates for {detector}')
            if channel_masks is None:
                mask = channel_groups(None, values.shape[1])
            else:
                supplied = np.asarray(channel_masks[detector])
                if supplied.ndim != 2:
                    raise ValueError('expected (group, channel) mask')
                mask = channel_groups(supplied, supplied.shape[1])
            if mask.shape[0] != values.shape[1]:
                raise ValueError(f'rates and group count disagree for {detector}')
            self.rates[detector] = values
            self.channel_masks[detector] = mask
        self.detectors = tuple(self.rates)

    @abstractmethod
    def get_rates(self, coords):
        """Return detector rates at spacecraft directions, with groups on the last axis."""

    def expected_counts(self, directions, *, frames, exposures):
        """Rotate sky positions into each attitude and sum rate times live exposure.

        directions is a scalar or one-dimensional SkyCoord. frames may be a
        single spacecraft frame or a sequence. exposures are seconds, time
        quantities or TimeDelta with one value per frame, optionally keyed by
        detector to account for different livetimes.
        """
        directions = SkyCoord(directions)
        if directions.ndim > 1 or directions.spherical.distance.unit != u.one:
            raise ValueError('expected scalar or one-dimensional far-field directions')
        if isinstance(frames, SpacecraftFrame):
            frames = [frames] if frames.isscalar else list(frames)
        else:
            frames = list(frames)
        if not frames or any(not isinstance(f, SpacecraftFrame) or not f.isscalar for f in frames):
            raise ValueError('expected one or more scalar GDT spacecraft frames')
        if isinstance(exposures, Mapping) and set(exposures) != set(self.detectors):
            raise ValueError('exposure and rate detectors differ')
        times = {}
        for detector in self.detectors:
            time = exposures[detector] if isinstance(exposures, Mapping) else exposures
            time = _seconds(time)
            if time.shape != (len(frames),) or not np.all(np.isfinite(time)) or np.any(time < 0):
                raise ValueError('each detector needs one finite nonnegative exposure per frame')
            times[detector] = time
        counts = {det: np.zeros((directions.size, rates.shape[1])) for det, rates in self.rates.items()}
        # Transform an explicit position vector, including in the scalar case.
        sky = directions.icrs.reshape(-1)
        for i, frame in enumerate(frames):
            local = sky.transform_to(frame)
            for det, rates in self.get_rates(local).items():
                counts[det] += rates * times[det][i]
        return counts


class HealpixLocalLocTable(LocalLocTable):
    """Folded response rates on RING/NESTED pixels, bilinearly interpolated."""

    def __init__(self, rates, *, ordering='ring', channel_masks=None, template_name=None, amplitude=1):
        super().__init__(rates, channel_masks=channel_masks, template_name=template_name,
                         amplitude=amplitude)
        self.ordering = ordering_name(ordering)
        self.npix = next(iter(self.rates.values())).shape[0]
        self.nside = hp.npix2nside(self.npix)
        if not hp.isnsideok(self.nside, nest=self.ordering == 'nested'):
            raise ValueError('invalid HEALPix grid for ordering')
        if any(rates.shape[0] != self.npix for rates in self.rates.values()):
            raise ValueError('detectors have different sky grids')

    def get_rates(self, coords, *, interp=True):
        theta, phi = angles(coords)
        nest = self.ordering == 'nested'
        if not interp:
            pix = hp.ang2pix(self.nside, theta, phi, nest=nest)
            return {det: rate[pix] for det, rate in self.rates.items()}
        pix, weights = hp.get_interp_weights(self.nside, theta, phi, nest=nest)
        return {det: np.sum(weights[..., None] * rate[pix], axis=0)
                for det, rate in self.rates.items()}

    @classmethod
    def open(cls, filename, *, name='LocalLocTable', template_name=None, amplitude=None):
        """Read a bc-tools LocalLocTable HDF5 group. Supply missing template metadata."""
        with h5py.File(filename, 'r') as stream:
            group = stream[name]
            rates = {det: sub['rates'][...] for det, sub in group.items()}
            masks = {det: sub['channel_mask'][...] for det, sub in group.items()}
            if template_name is None:
                template_name = group.attrs.get('template_name')
            if amplitude is None:
                amplitude = group.attrs.get('amplitude', 1.) * u.Unit(group.attrs.get('amplitude_unit', ''))
            table = cls(rates, ordering=group.attrs.get('scheme', 'ring'), channel_masks=masks,
                        template_name=template_name, amplitude=amplitude)
            if table.nside != group.attrs['nside']:
                raise ValueError('nside does not match the stored rates')
            return table

    def write(self, filename, *, name='LocalLocTable'):
        """Append a new group using the bc-tools layout, including template metadata."""
        with h5py.File(filename, 'a') as stream:
            group = stream.create_group(name)
            try:
                group.attrs.update(nside=self.nside, scheme=self.ordering,
                                   amplitude=self.amplitude.value, amplitude_unit=self.amplitude.unit.to_string())
                if self.template_name is not None:
                    group.attrs['template_name'] = self.template_name
                for det in self.detectors:
                    sub = group.create_group(det)
                    sub.create_dataset('rates', data=self.rates[det])
                    sub.create_dataset('channel_mask', data=self.channel_masks[det])
            except BaseException:
                del stream[name]
                raise


class SkyGridLocalLocTable(LocalLocTable):
    """Folded rates at explicitly ordered spacecraft directions.

    Queries select the nearest tabulated direction by angular separation on
    the sphere. Native samples retain their original order and rate values.
    """

    def __init__(self, directions, rates, *, template_name, amplitude, channel_masks=None):
        super().__init__(rates, channel_masks=channel_masks, template_name=template_name,
                         amplitude=amplitude)
        self.directions = SkyCoord(directions)
        angles(self.directions)
        if self.directions.ndim != 1 or any(r.shape[0] != self.directions.size for r in self.rates.values()):
            raise ValueError('each sky direction must have one row per detector')
        self._tree = cKDTree(self._unit_vectors(self.directions))

    @staticmethod
    def _unit_vectors(coords):
        unit = SkyCoord(coords).represent_as(UnitSphericalRepresentation)
        return np.moveaxis(unit.to_cartesian().xyz.value, 0, -1)

    def get_rates(self, coords):
        angles(coords)
        _, indices = self._tree.query(self._unit_vectors(coords))
        return {det: values[indices] for det, values in self.rates.items()}

    @classmethod
    def from_npy(cls, files, *, detector_map, directions, template_index, template_name, amplitude,
                 channel_masks=None):
        """Read targeted-search arrays ordered (template, direction, channel, detector).

        files maps group names to .npy paths. detector_map maps each detector
        name to its (file group, detector index). The caller provides ordered
        native positions, template identity and reference amplitude because
        the arrays do not encode them. Values are counts/s at the supplied
        reference flux. For a response quoted as counts per unit incident
        fluence, supply the rates that the matching flux produces in one
        second. Convert a burst fluence to mean flux using wall duration
        before applying livetime. Optional channel masks group the
        recorded channels for each detector.
        """
        if channel_masks is not None and set(channel_masks) != set(detector_map):
            raise ValueError('supply channel masks for each selected detector')
        rates, masks, arrays = {}, {}, {}
        template_index = index(template_index)
        for detector, (group, det_index) in detector_map.items():
            if group not in arrays:
                arrays[group] = np.load(files[group], mmap_mode='r', allow_pickle=False)
            values = arrays[group]
            det_index = index(det_index)
            if values.ndim != 4 or not 0 <= template_index < values.shape[0] or not 0 <= det_index < values.shape[3]:
                raise ValueError('expected (template, direction, channel, detector) with valid indices')
            arr = np.asarray(values[template_index, :, :, det_index], dtype=float)
            mask = None if channel_masks is None else channel_masks[detector]
            masks[detector] = channel_groups(mask, arr.shape[1])
            rates[detector] = arr.copy() if mask is None else arr @ masks[detector].T
        return cls(directions, rates, template_name=template_name, amplitude=amplitude, channel_masks=masks)
