#!/usr/bin/env python3
"""Compare AIA/SUVI 304 A input images and eclipse attenuation using mask_time_cli.py."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
import numpy as np
import xarray as xr

from eclipse import eio


ROOT = Path(__file__).resolve().parent.parent
SDO_DIR = ROOT / 'test' / 'sdo'
SUVI_DIR = ROOT / 'test' / 'suvi'
OUT_DIR = ROOT / 'test' / 'output' / 'aia_suvi_time'
START, STOP = '2024-04-08T16:30', '2024-04-08T20:00'
IMAGE_TIME = '2024-04-08T18:01'
GLON, GLAT, ALT_KM = -104.138333, 25.286667, 0
WL, CADENCE = 304, 30


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jsoc-email', default=os.environ.get('JSOC_EMAIL', ''),
                        help='registered JSOC email, needed only if the AIA image is missing')
    parser.add_argument('--suvi-percentile', type=float, default=10)
    parser.add_argument('--figure', type=Path,
                        help='also save the combined comparison figure at this path')
    args = parser.parse_args()
    try:
        aia_file = SDO_DIR / 'aia.lev1_euv_12s.2024-04-08T180107Z.304.image_lev1.fits'
        if not aia_file.is_file():
            if not args.jsoc_email:
                raise ValueError('Missing AIA image: provide --jsoc-email or JSOC_EMAIL')
            subprocess.run([
                sys.executable, str(ROOT / 'download_solar_images_cli.py'),
                IMAGE_TIME, IMAGE_TIME, '--wl', str(WL), '--odir', str(SDO_DIR),
                '--jsoc-email', args.jsoc_email,
            ], check=True)
        try:
            suvi_files = eio.get_suvi_filenames(str(SUVI_DIR), WL, IMAGE_TIME, sn=16)
        except FileNotFoundError:
            suvi_files = []
        if len(suvi_files) < 10:
            subprocess.run([
                sys.executable, str(ROOT / 'download_solar_images_cli.py'), IMAGE_TIME,
                '--instrument', 'suvi16', '--wl', str(WL), '--odir', str(SUVI_DIR),
            ], check=True)

        traces = {}
        image_times = {}
        for instrument, folder in (('AIA', SDO_DIR), ('SUVI', SUVI_DIR)):
            directory = OUT_DIR / instrument.lower()
            subprocess.run([
                sys.executable, str(ROOT / 'mask_time_cli.py'), START, STOP,
                str(GLON), str(GLAT), str(directory), '--altkm', str(ALT_KM),
                '--tres', str(CADENCE), '--wl', str(WL), '--instrument', instrument,
                '--imdir', str(folder), '--imtime', IMAGE_TIME,
                *(['--sn', '16', '--suvi-percentile', str(args.suvi_percentile)]
                  if instrument == 'SUVI' else []),
            ], check=True)
            path = directory / (f'{GLAT}lat_{GLON}lon_'
                                '20240408163000_20240408200000.nc')
            with xr.open_dataset(path) as dataset:
                for coordinate, expected in (('glon', GLON), ('glat', GLAT), ('alt_km', ALT_KM)):
                    if float(dataset[coordinate]) != expected:
                        raise ValueError(f'{instrument}: mismatched {coordinate}')
                traces[instrument] = dataset[str(WL)].load()
                image_times[instrument] = dataset[str(WL)].attrs['time_image']

        aia, suvi = xr.align(traces['AIA'], traces['SUVI'], join='exact')
        if suvi.attrs.get('suvi_percentile') != args.suvi_percentile:
            raise ValueError('SUVI percentile was not forwarded to the image loader')
        if suvi.attrs.get('suvi_reduction') != 'nanmedian' or suvi.attrs.get('suvi_image_count') != 10:
            raise ValueError('SUVI must use a ten-image temporal median')
        for name, values in (('AIA', aia), ('SUVI', suvi)):
            if values.size != 421 or not np.isfinite(values).all():
                raise ValueError(f'{name}: invalid sample count or nonfinite EOF')
            if float(values.min()) < -1e-6 or float(values.max()) > 1.000001:
                raise ValueError(f'{name}: EOF outside [0, 1]')
            if float(values.min()) >= 0.9:
                raise ValueError(f'{name}: no significant eclipse captured')

        aia_attenuation, suvi_attenuation = 1 - aia, 1 - suvi
        difference = aia_attenuation - suvi_attenuation
        combined = xr.Dataset({
            'aia_eof': aia, 'suvi_eof': suvi,
            'aia_attenuation': aia_attenuation, 'suvi_attenuation': suvi_attenuation,
            'attenuation_difference': difference,
        })
        combined.attrs.update(glon=GLON, glat=GLAT, alt_km=ALT_KM, wavelength_angstrom=WL,
                              aia_image_time=image_times['AIA'], suvi_image_time=image_times['SUVI'])
        combined.attrs.update({key: value for key, value in suvi.attrs.items()
                               if key.startswith('suvi_')})
        for variable in combined.data_vars.values():
            variable.attrs['units'] = '1'
        combined['attenuation_difference'].attrs['description'] = 'AIA minus SUVI attenuation'
        nc_out = OUT_DIR / 'aia_suvi_304_time_comparison.nc'
        png_out = OUT_DIR / 'aia_suvi_304_time_comparison.png'
        combined.to_netcdf(nc_out)

        aia_image = eio.load(str(SDO_DIR), wl=WL, time=IMAGE_TIME, instrument='aia')
        suvi_image = eio.load(str(SUVI_DIR), wl=WL, time=IMAGE_TIME, instrument='suvi',
                              sn=16, bottom_percentile=args.suvi_percentile)
        with plt.rc_context({'font.style': 'normal', 'font.family': 'DejaVu Sans'}):
            figure = plt.figure(figsize=(12, 12))
            grid = figure.add_gridspec(3, 2, height_ratios=[1.7, 1.1, 0.65])
            image_axes = (figure.add_subplot(grid[0, 0]), figure.add_subplot(grid[0, 1]))
            attenuation_axis = figure.add_subplot(grid[1, :])
            difference_axis = figure.add_subplot(grid[2, :], sharex=attenuation_axis)
            image_panels = (
                (image_axes[0], aia_image, '(A) SDO AIA 304 A', 'AIA'),
                (image_axes[1], suvi_image, '(B) GOES-16 SUVI 304 A', 'SUVI'),
            )
            for axis, image, label, instrument in image_panels:
                key = next(name for name in image.data_vars if name.startswith(f'{instrument}{WL}'))
                values = image[key].values
                positive = values[np.isfinite(values) & (values > 0)]
                upper = float(np.percentile(positive, 99.5))
                scale = float(image.pxarcsec)
                extent = ((0.5 - image.x0) * scale,
                          (values.shape[1] + 0.5 - image.x0) * scale,
                          (0.5 - image.y0) * scale,
                          (values.shape[0] + 0.5 - image.y0) * scale)
                plot = axis.imshow(values, origin='lower', extent=extent, cmap='gist_stern',
                                   norm=PowerNorm(0.5, vmin=0, vmax=upper))
                axis.set_xlim(-1600, 1600)
                axis.set_ylim(-1600, 1600)
                axis.set_facecolor('#eeeeee')
                observed = image_times[instrument].split('.')[0].replace('T', ' ')
                axis.set_title(f'{label}\nReference image: {observed} UTC', fontsize=11)
                axis.set_xlabel('Solar X [arcsec]')
                axis.set_ylabel('Solar Y [arcsec]')
                units = image[key].attrs.get('units') or 'image units'
                figure.colorbar(plot, ax=axis, fraction=0.046, pad=0.04, label=units)

            times = combined.time.values
            for name, attenuation, color in (('SDO AIA', aia_attenuation, '#1765ac'),
                                              ('GOES-16 SUVI', suvi_attenuation, '#d95f02')):
                attenuation_axis.plot(times, 100 * attenuation.values, color=color, linewidth=1.8,
                             label=f'{name}: peak {100 * float(attenuation.max()):.2f}%')
            attenuation_axis.set_title(f'(C) Eclipse attenuation at {GLAT:.3f} N, '
                                        f'{abs(GLON):.3f} W | Altitude {ALT_KM} km', fontsize=11)
            attenuation_axis.set_ylabel('Irradiance attenuation [%]')
            attenuation_axis.set_ylim(-2, 102)
            attenuation_axis.legend(loc='upper right')
            difference_axis.plot(times, 100 * difference.values, color='#444444')
            difference_axis.axhline(0, color='gray', linestyle='--', linewidth=0.8)
            difference_axis.set_title('(D) Effect of the input-image choice', fontsize=11)
            difference_axis.set_ylabel('AIA - SUVI\n[percentage points]')
            difference_axis.set_xlabel('Time [UTC]')
            difference_axis.xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'))
            for axis in (attenuation_axis, difference_axis):
                axis.grid(alpha=0.3)
            figure.suptitle('SDO AIA vs GOES SUVI: 2024-04-08 Eclipse at 304 A', fontsize=14)
            figure.text(0.08, 0.04, 'SUVI: ten-frame temporal median, one 3x3 median pass, '
                         f'positive p{args.suvi_percentile:g}; no radius mask. '
                         'Attenuation = 1 - EOF.', fontsize=8)
            figure.text(0.08, 0.02, 'Images: independent square-root display scales capped at positive p99.5; '
                        'curves use the unscaled full images.', fontsize=8)
            figure.tight_layout(rect=(0, 0.07, 1, 0.96))
            figure.savefig(png_out, dpi=200)
            if args.figure is not None:
                args.figure.parent.mkdir(parents=True, exist_ok=True)
                figure.savefig(args.figure, dpi=200)
            plt.close(figure)

        for name, eof in (('AIA', aia), ('SUVI', suvi)):
            index = int(eof.argmin())
            print(f'{name}: minimum EOF={float(eof[index]):.6f}, '
                  f'peak attenuation={100 * (1 - float(eof[index])):.3f}%, '
                  f'time={np.datetime_as_string(eof.time.values[index], unit="s")} UTC')
        active = (aia.values < 0.999) | (suvi.values < 0.999)
        print(f'Maximum absolute attenuation difference: {100 * float(abs(difference).max()):.3f} pp')
        print(f'RMS difference during attenuation: '
              f'{100 * float(np.sqrt(np.mean(difference.values[active] ** 2))):.3f} pp')
        print(f'PASS: {png_out}\nNetCDF: {nc_out}')
        if args.figure is not None:
            print(f'Publication figure: {args.figure}')
    except Exception as error:
        print(f'FAIL: {error}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
