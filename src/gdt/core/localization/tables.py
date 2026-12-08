"""Spacecraft-frame tables of expected counts per second for a fixed template."""

from abc import ABC, abstractmethod
from collections.abc import Mapping
from copy import copy
from operator import index
from pathlib import Path
from tempfile import TemporaryDirectory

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


def _targeted_scattering(reader, detector, azimuth, zenith):
    """Read upstream atmospheric rates, accommodating rounded GBM filenames."""
    try:
        return reader.load_atmospheric_response(detector, azimuth, zenith)
    except FileNotFoundError as error:
        # The native reader discovers the right angles, but builds filenames
        # with int(degrees(angle)). This can turn 15 into 14, for example,
        # and the synthetic wraparound angle 360 refers to the file at 0.
        folder = Path(reader.templates_directory) / ('atmo_' + reader.get_detector_type(detector))
        aliases = {}
        for angle in np.degrees(reader.available_azimuths):
            requested = f'atmrates_az{int(angle)}_zen130.npy'
            canonical = f'atmrates_az{round(angle) % 360}_zen130.npy'
            aliases[requested] = folder / canonical
        missing = Path(error.filename)
        if missing.parent != folder or missing.name not in aliases or not aliases[missing.name].is_file():
            raise

    # Use the already discovered grid and upstream weights. Only its file
    # lookup directory changes for this call; the caller's archive is read-only.
    with TemporaryDirectory() as temporary:
        view = Path(temporary) / folder.name
        view.mkdir()
        for name, source in aliases.items():
            if source.is_file():
                (view / name).symlink_to(source.resolve())
        local_reader = copy(reader)
        local_reader.templates_directory = temporary
        return local_reader.load_atmospheric_response(detector, azimuth, zenith)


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
        self.ordering = ordering_name(ordering)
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


class SkyGridLocalLocTable(LocalLocTable):
    """Folded rates tabulated at explicitly ordered spacecraft directions.

    Args:
        directions (astropy.coordinates.SkyCoord): One-dimensional array of native
            spacecraft directions in the same order as the rows of the rate arrays.
        rates (dict): Detector names mapped to (directions, groups) arrays in counts/s.
        template_name (str): Identifier of the folded spectral template.
        amplitude (float or astropy.units.Quantity): Reference flux or
            dimensionless normalization of the rates.
        channel_masks (dict, optional): Boolean arrays of shape (groups, channels)
            describing the supplied channel groups. Groups must be disjoint.
            The default assigns one channel to each group.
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

    @classmethod
    def from_data(cls, directions, rates, *, template_name, amplitude, channel_masks=None):
        """Create a table from pre-folded rates on an explicitly ordered sky grid.

        Args:
            directions (astropy.coordinates.SkyCoord): One-dimensional array of native
                spacecraft directions in the same order as the rows of the rate arrays.
            rates (dict): Detector names mapped to (directions, groups) arrays in counts/s.
            template_name (str): Identifier of the folded spectral template.
            amplitude (float or astropy.units.Quantity): Reference flux or
                dimensionless normalization of the rates.
            channel_masks (dict, optional): Boolean arrays of shape (groups, channels)
                describing the supplied channel groups. Groups must be disjoint.
                The default assigns one channel to each group.

        Returns:
            :class:`SkyGridLocalLocTable`: The spacecraft-frame rate table.
        """
        return cls(directions, rates, template_name=template_name,
                   amplitude=amplitude, channel_masks=channel_masks)

    def get_rates(self, coords):
        """Look up the nearest tabulated direction by angular separation.

        Args:
            coords (astropy.coordinates.SkyCoord): Far-field direction(s) in a GDT spacecraft frame.

        Returns:
            dict: Count rates in counts/s by detector. The output shape is the
                coordinate shape followed by the channel-group axis.
        """
        angles(coords)
        _, indices = self._tree.query(self._unit_vectors(coords))
        return {det: values[indices] for det, values in self.rates.items()}

    @classmethod
    def open_targeted_search(cls, directory, *, frame, detectors, template_index,
                             template_name, amplitude, channel_masks=None, component='direct'):
        """Load GBM targeted-search rates on the native five-degree sky grid.

        The optional ``gamma-ray-targeted-search`` checkout must be on the Python
        import path so its ``response`` and ``utils`` modules are available.

        Args:
            directory (str or pathlib.Path): Extracted GBM templates directory
                containing the direct and atmospheric response subdirectories.
            frame (:class:`~gdt.core.coords.SpacecraftFrame`): Spacecraft attitude
                at the observation time. Atmospheric responses also use its position.
            detectors (sequence of str): GBM detector names in the requested order.
            template_index (int): Zero-based spectral template index.
            template_name (str): Identifier of the selected spectral template.
            amplitude (float or astropy.units.Quantity): Reference flux or
                dimensionless normalization at which the rates are tabulated.
            channel_masks (dict, optional): Disjoint boolean (group, channel)
                masks by detector. The default retains each native channel.
            component (str, optional): 'direct' (default), 'atmospheric', or
                'combined'. Outside the atmospheric tables' zenith coverage the
                scattered rate is zero.

        Returns:
            :class:`SkyGridLocalLocTable`: Rates in counts/s at the reference amplitude.

        Raises:
            ImportError: The targeted-search reader or its dependencies are unavailable.
            ValueError: The component, attitude, detector selection, template
                index, or channel groups are invalid.
        """
        if component not in ('direct', 'atmospheric', 'combined'):
            raise ValueError("component must be 'direct', 'atmospheric', or 'combined'")
        if not isinstance(frame, SpacecraftFrame) or not frame.isscalar:
            raise ValueError('expected one scalar GDT spacecraft frame')
        if isinstance(detectors, str):
            raise ValueError('supply a sequence of detector names')
        detectors = tuple(detectors)
        if not detectors or len(detectors) != len(set(detectors)):
            raise ValueError('supply one or more distinct detector names')
        if channel_masks is not None and set(channel_masks) != set(detectors):
            raise ValueError('supply channel masks for each selected detector')
        template_index = index(template_index)

        try:
            from response import GbmResponse
            from utils import SkyGrid, get_geo_coordinates
        except ImportError as error:
            raise ImportError('open_targeted_search requires the gamma-ray-targeted-search '
                              'checkout and its dependencies on the Python import path') from error

        grid = SkyGrid(5)
        azimuth, zenith = grid.radians
        directions = SkyCoord(az=azimuth * u.rad, el=(np.pi / 2 - zenith) * u.rad,
                              frame=frame)
        # Component readers use one attitude. No search timeline is needed.
        reader = GbmResponse(detectors, grid, str(directory), spacecraft_frames=frame, t0=0.)
        if component != 'direct':
            geo_az, geo_zen, _ = get_geo_coordinates(frame, single=True)
        rates, masks = {}, {}
        for detector in detectors:
            direct = reader.direct[detector]
            if direct.ndim != 3 or not 0 <= template_index < direct.shape[0]:
                raise ValueError('expected (template, direction, channel) rates with a valid template index')
            selected = np.asarray(direct[template_index], dtype=float)
            if component != 'direct':
                scattered = _targeted_scattering(reader, detector, geo_az, geo_zen)
                # Upstream returns scalar zero outside the atmospheric grid.
                scattered = np.broadcast_to(scattered, direct.shape)[template_index]
                selected = selected + scattered if component == 'combined' else scattered
            mask = None if channel_masks is None else channel_masks[detector]
            masks[detector] = channel_groups(mask, selected.shape[1])
            values = np.asarray(selected, dtype=float)
            rates[detector] = values.copy() if mask is None else values @ masks[detector].T
        return cls.from_data(directions, rates, template_name=template_name,
                             amplitude=amplitude, channel_masks=masks)

    @classmethod
    def from_npy(cls, files, *, detector_map, directions, template_index, template_name, amplitude,
                 channel_masks=None):
        """Read targeted-search arrays ordered (template, direction, channel, detector).

        Args:
            files (dict): File group names mapped to NumPy file paths. Values in each
                file are count rates at the template reference flux.
            detector_map (dict): Detector names mapped to (file group, detector index)
                pairs. Detector indices are zero-based within each file.
            directions (astropy.coordinates.SkyCoord): One-dimensional array of native
                spacecraft directions in the same order as the rows of the rate arrays.
            template_index (int): Zero-based index along the template axis.
            template_name (str): Identifier of the folded spectral template.
            amplitude (float or astropy.units.Quantity): Reference flux or
                dimensionless normalization of the rates.
            channel_masks (dict, optional): Disjoint boolean (groups, channels) masks
                used to sum recorded channels for each selected detector. The default
                retains each native channel.

        Returns:
            :class:`SkyGridLocalLocTable`: Rates for the selected template.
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
        return cls.from_data(directions, rates, template_name=template_name,
                             amplitude=amplitude, channel_masks=masks)
