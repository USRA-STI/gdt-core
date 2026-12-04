"""Fermi/GBM conventions for the public targeted-search example data.

The archive README and the upstream SkyGrid define the order of the rows.
See https://fermi.gsfc.nasa.gov/ssc/data/analysis/gbm/ and
https://github.com/USRA-STI/gamma-ray-targeted-search/blob/1bc1e913/utils.py .
"""

import hashlib
from pathlib import Path
import shutil
import tarfile
import tempfile
from urllib.request import urlopen

import astropy.units as u
from astropy.coordinates import SkyCoord
import numpy as np

BURST = '160408268'
DETECTORS = tuple('n' + digit for digit in '0123456789ab')
# GBM targeted-search channel boundary indices in the 128-channel TTE.
NAI_CHANNEL_EDGES = np.array([0, 8, 20, 33, 51, 85, 106, 127, 128])
TEMPLATE_INDEX = 1  # Band spectrum, Epeak=230 keV, alpha=-1, beta=-2.3
TEMPLATE_NAME = 'GBM normal Band'
REFERENCE_FLUX = 1 * u.ph / (u.cm**2 * u.s)  # photon flux integrated over 50–300 keV
ARCHIVE_URL = 'https://fermi.gsfc.nasa.gov/ssc/data/analysis/gbm/templates.tar.gz'
DATA_URL = f'https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/bursts/2016/bn{BURST}/current/'
TRIGDAT = f'glg_trigdat_all_bn{BURST}_v02.fit'
TCAT = f'glg_tcat_all_bn{BURST}_v01.fit'
BCAT = f'glg_bcat_all_bn{BURST}_v02.fit'


def example_files(directory):
    """Download pinned files on first use and verify existing files on each run."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    manifest = Path(__file__).with_name('gbm_160408268.sha256')
    result = {}
    for record in manifest.read_text().splitlines():
        digest, name = record.split()
        target = directory / name
        if not target.exists():
            url = ARCHIVE_URL if name == 'templates.tar.gz' else DATA_URL + name
            with tempfile.NamedTemporaryFile(dir=directory, delete=False) as tmp:
                tmp_path = Path(tmp.name)
                try:
                    with urlopen(url, timeout=120) as response:
                        shutil.copyfileobj(response, tmp)
                    tmp.close()
                    _verify(tmp_path, digest)
                    tmp_path.replace(target)
                finally:
                    tmp_path.unlink(missing_ok=True)
        else:
            _verify(target, digest)
        result[name] = target
    return result


def _verify(path, expected):
    with path.open('rb') as stream:
        digest = hashlib.file_digest(stream, 'sha256').hexdigest()
    if digest != expected:
        raise ValueError(f'Checksum mismatch for {path}: expected {expected}, found {digest}')


def native_grid(frame):
    """Return the 1634 native row coordinates in the supplied spacecraft frame."""
    azimuths, zeniths = [0.0], [0.0]
    for zenith in range(5, 180, 5):
        count = int(np.floor(np.sin(np.deg2rad(zenith)) * 72.0 + 1e-8))
        azimuths.extend(np.linspace(0, 360, count, endpoint=False))
        zeniths.extend([zenith] * count)
    azimuths.append(0.0)
    zeniths.append(180.0)
    return SkyCoord(az=np.array(azimuths)*u.deg, el=(90 - np.array(zeniths))*u.deg,
                    frame=frame)


def geocenter_angles(frame):
    """Return body-frame geocenter azimuth and zenith for one spacecraft attitude."""
    # GDT's geocenter is a finite-distance geocentric vector. Use its sky
    # direction, as in the targeted search, before applying the attitude.
    direction = SkyCoord(frame.geocenter.ra, frame.geocenter.dec).transform_to(frame)
    return direction.az.reshape(()), (90*u.deg - direction.el).reshape(())


def atmospheric_bracket(azimuth, zenith):
    """The two periodic 5-degree azimuths and upper weight, or None outside coverage."""
    if abs(zenith.to_value(u.deg) - 130) > 5:
        return None
    az = azimuth.to_value(u.deg) % 360
    lower = int(np.floor(az / 5)) * 5
    return lower, (lower + 5) % 360, (az - lower) / 5


def _load_templates(archive, directions, names):
    """Load selected members of the NASA archive on the common NaI grid."""
    from gdt.core.localization import SkyGridLocalLocTable

    channel_masks = {det: np.eye(8, dtype=bool)[1:7] for det in DETECTORS}
    detector_map = {det: ('nai', i) for i, det in enumerate(DETECTORS)}
    tables = {}
    # Stream the archive and extract only the requested arrays.
    with tempfile.TemporaryDirectory() as temporary, tarfile.open(archive, 'r|gz') as package:
        for member in package:
            if member.name not in names:
                continue
            path = Path(temporary) / Path(member.name).name
            with package.extractfile(member) as stream, path.open('wb') as out:
                shutil.copyfileobj(stream, out)
            if np.load(path, mmap_mode='r', allow_pickle=False).shape != (4, 1634, 8, 12):
                raise ValueError(f'Unexpected GBM template shape in {member.name}')
            tables[member.name] = SkyGridLocalLocTable.from_npy(
                {'nai': path}, detector_map=detector_map, directions=directions,
                template_index=TEMPLATE_INDEX, template_name=TEMPLATE_NAME, amplitude=REFERENCE_FLUX,
                channel_masks=channel_masks)
            if len(tables) == len(names):
                break
    if missing := set(names) - tables.keys():
        raise ValueError(f'GBM response archive is missing {sorted(missing)}')
    return [tables[name] for name in names]


def direct_response(archive, directions):
    """Load the normal Band template for photons arriving directly from the source."""
    direct, = _load_templates(archive, directions, ['templates/GBM/direct/nai.npy'])
    return direct


def atmospheric_response(archive, directions, azimuth, zenith):
    """Interpolate the scattered component at the spacecraft-frame Earth direction."""
    from gdt.core.localization import SkyGridLocalLocTable

    bracket = atmospheric_bracket(azimuth, zenith)
    if bracket is None:
        raise ValueError('GBM atmospheric templates cover Earth zenith angles from 125° to 135°')
    lower, upper, weight = bracket
    names = [f'templates/GBM/atmo_nai/atmrates_az{az}_zen130.npy' for az in (lower, upper)]
    low, high = _load_templates(archive, directions, names)
    rates = {det: (1 - weight) * low.rates[det] + weight * high.rates[det]
             for det in DETECTORS}
    return SkyGridLocalLocTable.from_data(
        directions, rates, template_name=TEMPLATE_NAME,
        amplitude=REFERENCE_FLUX, channel_masks=low.channel_masks)


def response_tables(archive, directions, azimuth, zenith):
    """Return the direct and total tables, using direct alone outside atmospheric coverage."""
    from gdt.core.localization import SkyGridLocalLocTable

    direct = direct_response(archive, directions)
    if atmospheric_bracket(azimuth, zenith) is None:
        return direct, direct
    scattered = atmospheric_response(archive, directions, azimuth, zenith)
    rates = {det: direct.rates[det] + scattered.rates[det] for det in DETECTORS}
    total = SkyGridLocalLocTable.from_data(
        directions, rates, template_name=TEMPLATE_NAME,
        amplitude=REFERENCE_FLUX, channel_masks=direct.channel_masks)
    return direct, total
