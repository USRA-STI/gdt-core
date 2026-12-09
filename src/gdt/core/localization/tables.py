"""Spacecraft-frame tables of expected counts per second for a fixed template."""

from abc import ABC, abstractmethod
from collections.abc import Mapping

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.time import TimeDelta
import h5py
import healpy as hp
import numpy as np

from ..coords import SpacecraftFrame
from ..response._conventions import _standardize_healpix_ordering, _standardize_sc_frame_angles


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
    """Base class for spacecraft-frame rates folded through one spectral template.

    Attributes:
        rates (dict): Arrays of counts/s at the reference amplitude, keyed by
            detector. Each array has shape (directions, channel groups).
        channel_masks (dict): Boolean arrays of shape (groups, channels) keyed by detector.
        detectors (tuple): Detector names in table order.
        template_name (str or None): Spectral template identifier.
        amplitude (astropy.units.Quantity): Reference flux or dimensionless normalization.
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
        """Evaluate the spectral template at spacecraft directions.

        Args:
            coords (astropy.coordinates.SkyCoord): Far-field direction(s) in a GDT spacecraft frame.

        Returns:
            dict: Count rates in counts/s by detector. The output shape is the
                coordinate shape followed by the channel-group axis.
        """

    def expected_counts(self, directions, *, frames, exposures):
        """Project sky positions through the observing attitudes and sum the exposed rates.

        Args:
            directions (astropy.coordinates.SkyCoord): A scalar or one-dimensional
                array of far-field sky positions.
            frames (:class:`~gdt.core.coords.SpacecraftFrame` or sequence): Spacecraft attitude(s)
                during the observation.
            exposures (array-like, astropy.time.TimeDelta, or dict): Live time per attitude,
                in seconds or time quantities. Use a single sequence for all detectors or
                map each detector name to its own sequence.

        Returns:
            dict: Expected source counts at the reference amplitude, keyed by detector.
                Each array has shape (directions, groups), including a leading dimension
                of one for a scalar sky position.

        Raises:
            ValueError: Coordinates have physical distances, or live times do not
                match the attitudes and detectors.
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
    """Folded count rates on a spacecraft-frame HEALPix grid.

    Args:
        rates (dict): Rates in counts/s by detector. Each array has shape
            (pixels, groups), with the same HEALPix grid for all detectors.
        ordering (str, optional): HEALPix order, 'ring' (default) or 'nested'.
        channel_masks (dict, optional): Boolean arrays of shape (groups, channels)
            describing the supplied channel groups. Groups must be disjoint.
            The default assigns one channel to each group.
        template_name (str, optional): Spectral template identifier.
        amplitude (float or astropy.units.Quantity, optional): Reference flux or
            dimensionless normalization of the rates. Default is 1.

    Attributes:
        nside (int): HEALPix resolution parameter.
        npix (int): Number of pixels.
        ordering (str): Pixel order, 'ring' or 'nested'.
    """

    def __init__(self, rates, *, ordering='ring', channel_masks=None, template_name=None, amplitude=1):
        super().__init__(rates, channel_masks=channel_masks, template_name=template_name,
                         amplitude=amplitude)
        self.ordering = _standardize_healpix_ordering(ordering)
        self.npix = next(iter(self.rates.values())).shape[0]
        self.nside = hp.npix2nside(self.npix)
        if not hp.isnsideok(self.nside, nest=self.ordering == 'nested'):
            raise ValueError('invalid HEALPix grid for ordering')
        if any(rates.shape[0] != self.npix for rates in self.rates.values()):
            raise ValueError('detectors have different sky grids')

    @classmethod
    def from_data(cls, rates, *, ordering='ring', channel_masks=None,
                  template_name=None, amplitude=1):
        """Create a HEALPix table from rates already folded with a spectrum.

        Args:
            rates (dict): Rates in counts/s by detector. Each array has shape
                (pixels, groups), with the same HEALPix grid for all detectors.
            ordering (str, optional): HEALPix order, 'ring' (default) or 'nested'.
            channel_masks (dict, optional): Boolean arrays of shape (groups, channels)
                describing the supplied channel groups. Groups must be disjoint.
                The default assigns one channel to each group.
            template_name (str, optional): Spectral template identifier.
            amplitude (float or astropy.units.Quantity, optional): Reference flux or
                dimensionless normalization of the rates. Default is 1.

        Returns:
            :class:`HealpixLocalLocTable`: The spacecraft-frame rate table.
        """
        return cls(rates, ordering=ordering, channel_masks=channel_masks,
                   template_name=template_name, amplitude=amplitude)

    def get_rates(self, coords, *, interp=True):
        """Evaluate rates on the HEALPix grid.

        Args:
            coords (astropy.coordinates.SkyCoord): Far-field direction(s) in a GDT spacecraft frame.
            interp (bool, optional): Interpolate using four neighboring pixels (default).
                False selects the containing pixel.

        Returns:
            dict: Count rates in counts/s by detector. The output shape is the
                coordinate shape followed by the channel-group axis.
        """
        theta, phi = _standardize_sc_frame_angles(coords)
        nest = self.ordering == 'nested'
        if not interp:
            pix = hp.ang2pix(self.nside, theta, phi, nest=nest)
            return {det: rate[pix] for det, rate in self.rates.items()}
        pix, weights = hp.get_interp_weights(self.nside, theta, phi, nest=nest)
        return {det: np.sum(weights[..., None] * rate[pix], axis=0)
                for det, rate in self.rates.items()}

    @classmethod
    def open(cls, filename, *, name='LocalLocTable', template_name=None, amplitude=None):
        """Read a folded HEALPix rate table from an HDF5 file.

        Args:
            filename (str or pathlib.Path): Path to the table file.
            name (str, optional): HDF5 group name. Default is 'LocalLocTable'.
            template_name (str, optional): Override the stored spectral identifier.
                Older files may omit the identifier.
            amplitude (float or astropy.units.Quantity, optional): Override the stored
                reference flux or normalization. Older files default to 1.

        Returns:
            :class:`HealpixLocalLocTable`: The table loaded into memory.
        """
        with h5py.File(filename, 'r') as stream:
            group = stream[name]
            rates = {det: sub['rates'][...] for det, sub in group.items()}
            masks = {det: sub['channel_mask'][...] for det, sub in group.items()}
            if template_name is None:
                template_name = group.attrs.get('template_name')
            if amplitude is None:
                amplitude = group.attrs.get('amplitude', 1.) * u.Unit(group.attrs.get('amplitude_unit', ''))
            table = cls.from_data(rates, ordering=group.attrs.get('scheme', 'ring'),
                                  channel_masks=masks, template_name=template_name,
                                  amplitude=amplitude)
            if table.nside != group.attrs['nside']:
                raise ValueError('nside does not match the stored rates')
            return table

    def write(self, filename, *, name='LocalLocTable'):
        """Write rates, channel masks and template metadata to an HDF5 group.

        Args:
            filename (str or pathlib.Path): File to create or append to.
            name (str, optional): Name of the new group. Default is 'LocalLocTable'.

        Raises:
            ValueError: The requested HDF5 group already exists.
        """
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
