"""Response tables on ordered sky grids, including GBM targeted-search templates."""

from copy import copy
from operator import index
from pathlib import Path
from tempfile import TemporaryDirectory

import astropy.units as u
from astropy.coordinates import SkyCoord, UnitSphericalRepresentation
import numpy as np
from scipy.spatial import cKDTree

from ..coords import SpacecraftFrame
from ..response._conventions import _standardize_sc_frame_angles
from .tables import LocalLocTable, channel_groups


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
        _standardize_sc_frame_angles(self.directions)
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
        _standardize_sc_frame_angles(coords)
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
