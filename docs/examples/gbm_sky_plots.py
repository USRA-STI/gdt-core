"""Sky plots for the Fermi/GBM atmospheric scattering example."""
import astropy.units as u
from astropy.coordinates import SkyCoord, angular_separation
import healpy as hp
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np


# A small cross stays visible inside the larger ring when the peaks coincide.
_STYLES = {
    'Direct': dict(color='#254b83', dash=(0, (5, 3)), width=2.5, marker='o', size=12),
    'Direct + atmosphere': dict(color='#bf450d', dash=(2, (2, 2)), width=1.8, marker='+', size=8),
}
_WATER = '#8cdadf'
_LIMB = '#26747d'


def _map_xy(lon, lat, center_lon):
    """Mollweide coordinates in radians, with longitude increasing left."""
    x = ((center_lon - lon.to_value(u.deg) + 180) % 360) - 180
    return np.deg2rad(x), lat.to_value(u.rad)


def _sky_background(ax, earth_lon, earth_lat, radius, *, center_lon, xlabel, ylabel,
                    longitude_label_lat=0, fill_earth=True):
    """Draw the apparent Earth disk by angular distance, including across the seam."""
    x, y = np.meshgrid(np.linspace(-np.pi, np.pi, 721),
                       np.linspace(-np.pi/2, np.pi/2, 361))
    longitude = center_lon*u.deg - x*u.rad
    distance = angular_separation(longitude, y*u.rad, earth_lon, earth_lat).to_value(u.deg)
    if fill_earth:
        ax.contourf(x, y, distance, levels=[0, radius.to_value(u.deg)], colors=[_WATER],
                    alpha=0.60, zorder=0)
    ax.contour(x, y, distance, levels=[radius.to_value(u.deg)], colors=[_LIMB],
               linewidths=1, zorder=1)
    ax.plot(*_map_xy(earth_lon, earth_lat, center_lon), marker='D', markersize=5,
            color=_LIMB, zorder=3)

    ticks = np.arange(-150, 151, 30)
    ax.set_xticks(np.deg2rad(ticks), labels=[''] * len(ticks))
    for tick in ticks:
        label = f'{(center_lon - tick) % 360:.0f}°'
        ax.text(np.deg2rad(tick), np.deg2rad(longitude_label_lat), label, color='0.25',
                fontsize=8, ha='center', va='bottom')
    ax.tick_params(labelsize=8)
    ax.set(xlabel=xlabel, ylabel=ylabel)
    ax.grid(color='0.5', linewidth=0.5, alpha=0.5)
    return x, y, longitude, y*u.rad


def _detail_grid(regions, reference, nside):
    """Sample ICRS RING pixels in longitude/latitude offsets from Swift/XRT."""
    selected = np.flatnonzero(np.logical_or.reduce(list(regions.values())))
    lon, lat = hp.pix2ang(nside, selected, lonlat=True)
    farthest = SkyCoord(lon, lat, unit='deg').separation(reference).deg.max()
    extent = np.ceil(farthest) + 3
    dx, dy = np.meshgrid(np.linspace(-extent, extent, 400), np.linspace(-extent, extent, 400))
    coords = SkyCoord(lon=dx*u.deg, lat=dy*u.deg, frame=reference.skyoffset_frame()).icrs
    pixels = hp.ang2pix(nside, coords.ra.deg, coords.dec.deg, lonlat=True)
    return dx, dy, pixels, extent


def plot_localizations(regions, peaks, reference, earth, radius, *, nside):
    """Earth mask and localizations in ICRS, with a source-centered close-up."""
    fig = plt.figure(figsize=(12, 4.6), layout='constrained')
    grid = fig.add_gridspec(1, 2, width_ratios=[1.4, 1])
    sky = fig.add_subplot(grid[0], projection='mollweide')
    detail = fig.add_subplot(grid[1])

    center_ra = 180
    x, y, ra, dec = _sky_background(
        sky, earth.ra, earth.dec, radius, center_lon=center_ra,
        xlabel='Right ascension (ICRS)', ylabel='Declination')
    all_pixels = hp.ang2pix(nside, ra.to_value(u.deg), dec.to_value(u.deg), lonlat=True)
    sky.set_title('Earth occultation at signal midpoint', pad=13)

    origin = reference.skyoffset_frame()
    dx, dy, detail_pixels, extent = _detail_grid(regions, reference, nside)
    detail.set(xlim=[extent, -extent], ylim=[-extent, extent], aspect='equal',
               xlabel='Longitude offset from Swift/XRT (deg)',
               ylabel='Latitude offset (deg)', title='90% regions near GRB 160408A')

    handles = []
    for label, mask in regions.items():
        style = _STYLES[label]
        contour = dict(levels=[0.5], colors=[style['color']], linewidths=style['width'],
                       linestyles=[style['dash']])
        sky.contour(x, y, mask[all_pixels].astype(float), **contour)
        detail.contour(dx, dy, mask[detail_pixels].astype(float), **contour)

        mark = dict(marker=style['marker'], color=style['color'], markerfacecolor='none',
                    markersize=style['size'], markeredgewidth=1.8, linestyle='none', zorder=5)
        peak = peaks[label]
        sky.plot(*_map_xy(peak.ra, peak.dec, center_ra), **mark)
        local = peak.transform_to(origin)
        detail.plot(local.lon.deg, local.lat.deg, **mark)
        handles.append(Line2D([], [], color=style['color'], linestyle=style['dash'],
                              linewidth=style['width'], marker=style['marker'],
                              markersize=style['size'], markerfacecolor='none', label=label))

    detail.plot(0, 0, marker='*', ms=12, color='black', linestyle='none', label='Swift/XRT')
    detail.grid(alpha=0.25)
    detail.legend(handles=handles + detail.get_legend_handles_labels()[0], fontsize=9,
                  loc='lower left')
    sky.legend(handles=[Patch(facecolor=_WATER, edgecolor=_LIMB, label='Earth disk'),
                        Line2D([], [], linestyle='none', marker='D', ms=5,
                               color=_LIMB, label='Geocenter')],
               loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=2, frameon=False)
    return fig


def plot_statistic_maps(ts, density, regions, peaks, reference, earth, radius, *, nside):
    """Compare all-sky likelihood-ratio TS and local sky density in deg⁻²."""
    fig = plt.figure(figsize=(12, 7.8), layout='constrained')
    grid = fig.add_gridspec(2, 3, width_ratios=[1, 1, 0.035])
    dx, dy, detail_pixels, extent = _detail_grid(regions, reference, nside)
    max_ts = max(values.max() for values in ts.values())
    max_density = max(values.max() for values in density.values())
    for col, label in enumerate(ts):
        sky = fig.add_subplot(grid[0, col], projection='mollweide')
        x, y, ra, dec = _sky_background(
            sky, earth.ra, earth.dec, radius, center_lon=180,
            xlabel='Right ascension (ICRS)', ylabel='Declination', fill_earth=False)
        # Use the pixel at each display cell's center to retain the HEALPix values.
        lon = (ra[:-1, :-1] + ra[1:, 1:]) / 2
        lat = (dec[:-1, :-1] + dec[1:, 1:]) / 2
        pixels = hp.ang2pix(nside, lon.to_value(u.deg), lat.to_value(u.deg), lonlat=True)
        ts_image = sky.pcolormesh(x, y, ts[label][pixels], cmap='YlOrRd',
                                 vmin=0, vmax=max_ts, zorder=-1, rasterized=True)
        peak_ra, peak_dec = hp.pix2ang(nside, np.argmax(ts[label]), lonlat=True)
        sky.plot(*_map_xy(peak_ra*u.deg, peak_dec*u.deg, 180), '*',
                 ms=10, mfc='white', mec='black', zorder=4)
        sky.set_title(label, fontsize=13)

        detail = fig.add_subplot(grid[1, col])
        density_image = detail.pcolormesh(dx, dy, density[label][detail_pixels], shading='nearest',
                                          cmap='Blues', vmin=0, vmax=max_density, rasterized=True)
        detail.contour(dx, dy, regions[label][detail_pixels], levels=[0.5],
                       linewidths=1, colors='0.3', linestyles='--')
        detail.plot(0, 0, '*', ms=11, mfc='gold', mec='black', label='Swift/XRT')
        peak = peaks[label].transform_to(reference.skyoffset_frame())
        detail.plot(peak.lon.deg, peak.lat.deg, 'o', ms=7, mfc='none', mec='#c93f10',
                    mew=1.7, label='Native peak')
        detail.set(xlim=(extent, -extent), ylim=(-extent, extent), aspect='equal',
                   xlabel='Longitude offset from Swift/XRT (deg)', ylabel='Latitude offset (deg)')
        detail.legend(loc='lower left', fontsize=8)

    fig.colorbar(ts_image, cax=fig.add_subplot(grid[0, 2]), label='Likelihood-ratio TS')
    fig.colorbar(density_image, cax=fig.add_subplot(grid[1, 2]), label='Posterior density (deg⁻²)')
    return fig


def plot_detector_pointings(pointings, source, earth, radius, fitted_detectors):
    """GBM boresights in spacecraft azimuth/elevation against the occulted sky."""
    fig, ax = plt.subplots(figsize=(10.5, 5.8), subplot_kw={'projection': 'mollweide'},
                           layout='constrained')
    center_az = 210
    _sky_background(ax, earth.az, earth.el, radius, center_lon=center_az,
                    xlabel='Spacecraft azimuth', ylabel='Spacecraft elevation',
                    longitude_label_lat=-17)
    for name, pointing in pointings.items():
        xy = _map_xy(pointing.az, pointing.el, center_az)
        nai = name in fitted_detectors
        ax.plot(*xy, marker='o' if nai else 's', markersize=18 if nai else 6,
                markerfacecolor='#b4b9c9' if nai else 'none',
                markeredgecolor='#68738e' if nai else '#915127', alpha=0.85)
        if nai:
            ax.text(*xy, name, ha='center', va='center', fontsize=8, color='#172435')
        else:
            # The BGO normals are within four degrees of n5 and nb.
            ax.annotate(name, xy=xy, xytext=(5, -15), textcoords='offset points',
                        color='#83431b', fontsize=9, ha='left')

    ax.plot(*_map_xy(source.az, source.el, center_az), marker='*', color='#a32626',
            ms=11, linestyle='none', clip_on=False, label='Fitted source')
    ax.set_title('GBM detector pointings at the signal midpoint', pad=15)
    ax.annotate('+Z', (0, np.pi/2), xytext=(0, -5), textcoords='offset points',
                ha='center', va='top', fontsize=8)
    ax.annotate('−Z', (0, -np.pi/2), xytext=(0, 5), textcoords='offset points',
                ha='center', va='bottom', fontsize=8)
    handles = [
        Patch(facecolor=_WATER, edgecolor=_LIMB, label='Earth disk'),
        Line2D([], [], marker='D', color=_LIMB, ms=5, linestyle='none', label='Geocenter'),
        Line2D([], [], marker='o', color='#68738e', markerfacecolor='#b4b9c9',
               linestyle='none', label='NaI (in fit)'),
        Line2D([], [], marker='s', color='#915127', markerfacecolor='none',
               linestyle='none', label='BGO (context)'),
        *ax.get_legend_handles_labels()[0],
    ]
    ax.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, -0.14),
              frameon=False, ncol=5, fontsize=9)
    return fig
