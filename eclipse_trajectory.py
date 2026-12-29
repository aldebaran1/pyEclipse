#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Extract a maximum-occultation track and penumbra envelope from eclipse masks.

Adapted from the standalone eclipse_trajectory.py created on May 6, 2024.
Maxima are native-grid, image-weighted extrema, not a geometric centerline.

@author: Sebastijan Mrak <sebastijan.mrak@jhuapl.edu>
(c) [2026] The Johns Hopkins University Applied Physics Laboratory LLC
"""

from argparse import ArgumentParser
import csv
from datetime import datetime, timezone
from pathlib import Path

from dateutil import parser
import numpy as np
from scipy.interpolate import RegularGridInterpolator
import xarray as xr


def extract_trajectory(folder, wl='193', alt_km=150, eta=1, sunradii=1.1,
                       min_attenuation=0.01, tlim=None, pattern=None):
    """Stream masks into a daytime minimum-EOF envelope and per-time maxima.

    Pixels with nonfinite EOF/SZA or SZA > 90 are excluded. Coordinates are
    native-grid samples; interpolation does not determine trajectory maxima.
    Track positions are NaN when peak attenuation is below min_attenuation.
    Ties use the first native-grid cell in ascending latitude/longitude order.
    """
    if not 0 <= min_attenuation < 1:
        raise ValueError('min_attenuation must be in [0, 1)')
    folder = Path(folder).expanduser()
    wl = str(wl).lower()
    suffix = str(sunradii) if wl == 'geo' else str(int(eta))
    pattern = pattern or f'*_{alt_km:g}km_{wl}_{suffix}.nc'
    paths = sorted(folder.glob(pattern))
    if not paths:
        raise FileNotFoundError(f'No masks matching {pattern} in {folder}')
    times = np.array([np.datetime64(datetime.strptime(path.name[:14], '%Y%m%d%H%M%S'), 'ns')
                      for path in paths])
    if tlim is not None:
        limits = []
        for value in tlim:
            time = parser.parse(value)
            if time.tzinfo is not None:
                time = time.astimezone(timezone.utc).replace(tzinfo=None)
            limits.append(np.datetime64(time, 'ns'))
        selected = (times >= limits[0]) & (times <= limits[1])
        paths = [path for path, keep in zip(paths, selected) if keep]
        times = times[selected]
    if not paths or (np.diff(times) <= np.timedelta64(0, 's')).any():
        raise ValueError('Mask times must be nonempty, unique, and increasing')

    track_lon = np.full(len(paths), np.nan)
    track_lat = np.full(len(paths), np.nan)
    track_eof = np.full(len(paths), np.nan)
    image_times = set()
    for index, (path, time) in enumerate(zip(paths, times)):
        with xr.open_dataset(path) as source:
            source = source.sortby('glat').sortby('glon')
            lon, lat = source.glon.values.copy(), source.glat.values.copy()
            for coordinate in (lon, lat):
                if (coordinate.size < 2 or not np.isfinite(coordinate).all()
                        or not np.all(np.diff(coordinate) > 0)
                        or not np.allclose(np.diff(coordinate), np.diff(coordinate)[0])):
                    raise ValueError(f'Expected a regular latitude/longitude grid: {path}')
            if index == 0:
                glon, glat = lon, lat
                minimum = np.full((lat.size, lon.size), np.nan)
                maximum_time = np.full(minimum.shape, np.datetime64('NaT'), dtype='datetime64[ns]')
            elif not np.array_equal(lon, glon) or not np.array_equal(lat, glat):
                raise ValueError(f'Inconsistent mask grid: {path}')
            if 'alt_km' in source and not np.isclose(float(source.alt_km), alt_km):
                raise ValueError(f'Mask altitude mismatch: {path}')
            if wl != 'geo' and 'wl' in source and float(source.wl.item()) != float(wl):
                raise ValueError(f'Mask wavelength mismatch: {path}')
            if 'time' in source:
                recorded = np.asarray(source.time.values).reshape(-1).astype('datetime64[ns]')
                if recorded.size != 1 or recorded[0] != time:
                    raise ValueError(f'Mask time disagrees with filename: {path}')
            for key in ('time_image', 'time_sdo'):
                if key in source:
                    image_times.add(str(source[key].values))
                    break
            eof = np.asarray(source['of'].transpose('glat', 'glon').values, dtype=float)
            sza = np.asarray(source['sza'].transpose('glat', 'glon').values, dtype=float)

        valid = np.isfinite(eof) & np.isfinite(sza) & (sza <= 90)
        if np.any((eof[valid] < -1e-6) | (eof[valid] > 1.000001)):
            raise ValueError(f'Daytime EOF outside [0, 1]: {path}')
        current = np.where(valid, np.clip(eof, 0, 1), np.nan)
        updated = valid & (~np.isfinite(minimum) | (current < minimum))
        maximum_time[updated] = time
        minimum = np.fmin(minimum, current)
        if valid.any():
            row, col = np.unravel_index(np.nanargmin(current), current.shape)
            track_eof[index] = current[row, col]
            if 1 - track_eof[index] >= min_attenuation:
                track_lon[index], track_lat[index] = glon[col], glat[row]
        print(f'{index + 1}/{len(paths)}: {path.name}', flush=True)

    maximum = 1 - minimum
    maximum_time[~(maximum >= min_attenuation)] = np.datetime64('NaT')
    result = xr.Dataset({
        'minimum_eof': (('glat', 'glon'), minimum),
        'max_attenuation': (('glat', 'glon'), maximum),
        'time_of_maximum': (('glat', 'glon'), maximum_time),
        'day_observed': (('glat', 'glon'), np.isfinite(minimum).astype(np.int8)),
        'track_glon': ('time', track_lon), 'track_glat': ('time', track_lat),
        'track_eof': ('time', track_eof), 'track_attenuation': ('time', 1 - track_eof),
    }, coords={'glon': glon, 'glat': glat, 'time': times})
    result.attrs.update(wavelength=wl, alt_km=float(alt_km), source_count=len(paths),
                        source_directory=str(folder), source_pattern=pattern,
                        source_image_times=', '.join(sorted(image_times)),
                        minimum_track_attenuation=float(min_attenuation),
                        native_dlon=float(np.diff(glon)[0]), native_dlat=float(np.diff(glat)[0]),
                        description='Daytime native-grid extrema; penumbra is a maximum-over-time envelope, not an instantaneous shadow')
    for key in ('minimum_eof', 'max_attenuation', 'track_eof', 'track_attenuation'):
        result[key].attrs['units'] = '1'
    for key in ('glon', 'track_glon'):
        result[key].attrs['units'] = 'degrees_east'
    for key in ('glat', 'track_glat'):
        result[key].attrs['units'] = 'degrees_north'
    result.max_attenuation.attrs['description'] = 'Maximum of 1 - EOF over sunlit input samples'
    result.time_of_maximum.attrs['description'] = 'First UTC time attaining the envelope; missing below the plotting threshold'
    return result


def penumbra_plot_grid(result, resolution=0.25):
    """Interpolate only the envelope display, without extrapolation or seam errors."""
    if resolution <= 0:
        raise ValueError('Plot resolution must be positive')
    lon, lat = result.glon.values, result.glat.values
    values = result.max_attenuation.values
    if np.isclose(lon[-1] - lon[0] + np.diff(lon)[0], 360):
        lon = np.append(lon, lon[0] + 360)
        values = np.column_stack((values, values[:, 0]))
    plot_lon = np.linspace(lon[0], lon[-1], max(2, int(np.ceil(np.ptp(lon) / resolution)) + 1))
    plot_lat = np.linspace(lat[0], lat[-1], max(2, int(np.ceil(np.ptp(lat) / resolution)) + 1))
    x, y = np.meshgrid(plot_lon, plot_lat)
    interpolator = RegularGridInterpolator((lat, lon), values, bounds_error=False, fill_value=np.nan)
    interpolated = interpolator(np.column_stack((y.ravel(), x.ravel()))).reshape(y.shape)
    return plot_lon, plot_lat, interpolated


def plot_trajectory(result, output, lon0=None, lat0=None, resolution=0.25, coastlines=True):
    """Plot sampled trajectory and a filled-contour maximum-attenuation envelope."""
    import cartopy.crs as ccrs
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt
    from matplotlib import patheffects

    valid = np.isfinite(result.track_glon.values) & np.isfinite(result.track_glat.values)
    if not valid.any():
        raise ValueError('No eclipse above the requested track attenuation threshold')
    lon, lat = result.track_glon.values, result.track_glat.values
    if lon0 is None:
        lon0 = float(np.degrees(np.angle(np.mean(np.exp(1j * np.radians(lon[valid]))))))
    if lat0 is None:
        lat0 = float(np.mean(lat[valid]))
    peak = int(np.nanargmax(np.where(valid, result.track_attenuation.values, np.nan)))
    projection = ccrs.Orthographic(lon0, lat0)
    figure, axes = plt.subplots(1, 2, figsize=(14, 7), subplot_kw={'projection': projection})
    for axis in axes:
        axis.set_global()
        axis.set_facecolor('#edf1f4')
        if coastlines:
            axis.coastlines(resolution='110m', color='#444444', linewidth=0.6)
        axis.gridlines(linewidth=0.4, color='gray', linestyle='--', alpha=0.5)

    numeric_time = mdates.date2num(result.time.values)
    tmin, tmax = float(numeric_time[valid].min()), float(numeric_time[valid].max())
    if tmin == tmax:
        tmin, tmax = tmin - 1 / 1440, tmax + 1 / 1440
    track = axes[0].scatter(lon[valid], lat[valid], c=numeric_time[valid],
                            vmin=tmin, vmax=tmax, cmap='viridis', s=20,
                            edgecolors='black', linewidths=0.2,
                            transform=ccrs.PlateCarree(), zorder=4)
    time_colorbar = figure.colorbar(track, ax=axes[0], fraction=0.046, pad=0.04,
                                    format=mdates.DateFormatter('%H:%M'), label='UTC time of per-frame maximum')
    time_colorbar.locator = mdates.HourLocator()
    time_colorbar.update_ticks()
    plot_lon, plot_lat, envelope = penumbra_plot_grid(result, resolution)
    threshold = 100 * result.attrs['minimum_track_attenuation']
    levels = sorted(set([threshold, 100] + [value for value in range(10, 100, 10) if value > threshold]))
    shown = np.ma.masked_where(~np.isfinite(envelope) | (100 * envelope < threshold), 100 * envelope)
    shading = axes[1].contourf(plot_lon, plot_lat, shown, levels=levels, cmap='YlOrRd',
                               transform=ccrs.PlateCarree())
    figure.colorbar(shading, ax=axes[1], fraction=0.046, pad=0.04,
                    label='Maximum irradiance attenuation [%]')
    for axis in axes:
        line, = axis.plot(lon, lat, color='#1557a0', linewidth=1.3, transform=ccrs.Geodetic(),
                           label='Per-frame maximum (native grid)', zorder=3)
        line.set_path_effects([patheffects.Stroke(linewidth=2.5, foreground='white'),
                               patheffects.Normal()])
        axis.scatter(lon[peak], lat[peak], marker='*', s=150, color='#35d4ed',
                     edgecolors='black', transform=ccrs.PlateCarree(), zorder=5,
                     label='Largest sampled attenuation')
    axes[0].legend(loc='lower left', fontsize=8)
    axes[0].set_title('Maximum-occultation track\nSunlit samples only')
    axes[1].set_title(f'Penumbra envelope (attenuation >= {threshold:g}%)\nMaximum over all input times')
    start = np.datetime_as_string(result.time.values[0], unit='m').replace('T', ' ')
    stop = np.datetime_as_string(result.time.values[-1], unit='m')[11:]
    figure.suptitle(f'{start} - {stop} UTC | {result.attrs["wavelength"]} A | '
                     f'Altitude {result.attrs["alt_km"]:g} km', fontsize=13)
    figure.text(0.05, 0.05, f'Native grid: {result.attrs["native_dlon"]:g} x '
                f'{result.attrs["native_dlat"]:g} deg; display interpolation: {resolution:g} deg. '
                'Interpolation does not improve trajectory accuracy.', fontsize=9)
    figure.text(0.05, 0.025, 'Track follows image-weighted maxima, not a geometric centerline. '
                'Gray areas are below the plotted threshold or lack sunlit observations.', fontsize=9)
    figure.tight_layout(rect=(0, 0.09, 1, 0.92))
    figure.savefig(output, dpi=200)
    plt.close(figure)


def main():
    argument_parser = ArgumentParser(description=__doc__)
    argument_parser.add_argument('folder', type=Path, help='Folder containing per-time NetCDF masks')
    argument_parser.add_argument('--wl', default='193', help='Wavelength in Angstrom, or geo')
    argument_parser.add_argument('--altkm', type=int, default=150)
    argument_parser.add_argument('--eta', type=int, choices=(0, 1), default=1,
                                 help='Image-mask filename parallactic-angle flag (default: 1)')
    argument_parser.add_argument('--sunradii', type=float, default=1.1, help='Geometric-mask radius factor')
    argument_parser.add_argument('--tlim', nargs=2, help='Optional inclusive start/end UTC times')
    argument_parser.add_argument('--pattern', help='Override the filename glob for legacy mask names')
    argument_parser.add_argument('--min-attenuation', type=float, default=0.01,
                                 help='Minimum fraction for track/envelope plotting (default: 0.01)')
    argument_parser.add_argument('--plot-resolution', type=float, default=0.25,
                                 help='Envelope display spacing in degrees; extraction uses the native grid')
    argument_parser.add_argument('--lon0', type=float)
    argument_parser.add_argument('--lat0', type=float)
    argument_parser.add_argument('--no-coastlines', action='store_true', help='Avoid Natural Earth downloads')
    argument_parser.add_argument('--odir', type=Path, default=Path('test/trajectory'))
    args = argument_parser.parse_args()
    try:
        result = extract_trajectory(args.folder, args.wl, args.altkm, args.eta, args.sunradii,
                                     args.min_attenuation, args.tlim, args.pattern)
        valid = np.isfinite(result.track_glon.values)
        if not valid.any():
            raise ValueError('No measurable eclipse above the requested attenuation threshold')
        args.odir.mkdir(parents=True, exist_ok=True)
        date = np.datetime_as_string(result.time.values[0], unit='D').replace('-', '')
        stem = f'eclipse_trajectory_{date}_{args.wl}A_{args.altkm}km'
        nc_path, csv_path = args.odir / f'{stem}.nc', args.odir / f'{stem}.csv'
        png_path = args.odir / f'{stem}.png'
        result.to_netcdf(nc_path, encoding={name: {'zlib': True, 'complevel': 4}
                                           for name in ('minimum_eof', 'max_attenuation', 'time_of_maximum')})
        with csv_path.open('w', newline='', encoding='utf-8') as stream:
            writer = csv.writer(stream)
            writer.writerow(['time_utc', 'glon', 'glat', 'eof', 'attenuation'])
            for index in np.flatnonzero(valid):
                writer.writerow([np.datetime_as_string(result.time.values[index], unit='s') + 'Z',
                                 float(result.track_glon[index]), float(result.track_glat[index]),
                                 float(result.track_eof[index]), float(result.track_attenuation[index])])
        plot_trajectory(result, png_path, args.lon0, args.lat0, args.plot_resolution,
                         coastlines=not args.no_coastlines)
        peak = int(np.nanargmax(result.track_attenuation.values))
        print(f'Peak sampled attenuation: {100 * float(result.track_attenuation[peak]):.3f}% '
              f'at {result.time.values[peak]}, lon={float(result.track_glon[peak]):g}, '
              f'lat={float(result.track_glat[peak]):g}')
        print(f'PASS: {int(valid.sum())}/{result.sizes["time"]} track points\n'
              f'NetCDF: {nc_path}\nCSV: {csv_path}\nFigure: {png_path}')
    except (OSError, ValueError) as error:
        argument_parser.error(str(error))


if __name__ == '__main__':
    main()
