#!/usr/bin/env python3
"""Test mask_lonlat_cli.py with an AIA 193 A image and geometric mode on a coarse lat/lon grid."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import xarray


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SDO_DIR = HERE / 'sdo'
OUT_DIR = HERE / 'output' / 'sdomask_193_coarse'
TIMESTAMP = '2024-04-08T18:01'
WL = 193
ALT_KM = 150
DLON = 5.0
DLAT = 2.5


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jsoc-email', default=os.environ.get('JSOC_EMAIL', ''),
                        help='registered JSOC email (only required if 193A FITS is missing)')
    parser.add_argument('-j', '--proc', type=int, default=min(4, os.cpu_count() or 1),
                        help='number of parallel worker processes')
    args = parser.parse_args()

    try:
        aia_files = sorted(SDO_DIR.glob(f'*{WL}*.fits'))
        if not aia_files:
            if not args.jsoc_email:
                raise ValueError('provide --jsoc-email or set JSOC_EMAIL to download AIA 193A')
            subprocess.run([
                sys.executable, str(ROOT / 'download_solar_images_cli.py'), TIMESTAMP, TIMESTAMP,
                '--wl', str(WL), '--odir', str(SDO_DIR),
                '--jsoc-email', args.jsoc_email,
            ], check=True)
            aia_files = sorted(SDO_DIR.glob(f'*{WL}*.fits'))
        if not aia_files:
            raise FileNotFoundError(f'no AIA {WL}A FITS found in {SDO_DIR}')

        OUT_DIR.mkdir(parents=True, exist_ok=True)
        expected_nc = OUT_DIR / f'20240408180100_{ALT_KM}km_{WL}_1.nc'
        if expected_nc.exists():
            expected_nc.unlink()

        subprocess.run([
            sys.executable, str(ROOT / 'mask_lonlat_cli.py'),
            TIMESTAMP, TIMESTAMP, str(OUT_DIR),
            '--imdir', str(SDO_DIR),
            '--imtime', TIMESTAMP,
            '--wl', str(WL),
            '--instrument', 'aia',
            '--altkm', str(ALT_KM),
            '--dlon', str(DLON),
            '--dlat', str(DLAT),
            '--proc', str(args.proc),
        ], check=True)

        if not expected_nc.is_file():
            raise FileNotFoundError(f'expected NetCDF output not created: {expected_nc}')

        with xarray.open_dataset(expected_nc) as ds:
            of = ds['of'].values
            sza = ds['sza'].values
            expected_shape = (int(180 / DLAT), int(360 / DLON))
            if of.shape != expected_shape:
                raise ValueError(f'unexpected of shape: {of.shape}, expected {expected_shape}')
            if sza.shape != expected_shape:
                raise ValueError(f'unexpected sza shape: {sza.shape}, expected {expected_shape}')
            if not np.all(np.isfinite(of)):
                raise ValueError('of contains NaN or infinite values')
            if of.min() < -1e-6 or of.max() > 1.0 + 1e-6:
                raise ValueError(f'of values out of [0, 1] range: [{of.min()}, {of.max()}]')
            eclipsed = int(np.count_nonzero((of > 0.0) & (of < 0.999)))
            if eclipsed == 0:
                raise ValueError('no partially eclipsed bins detected on the coarse grid')

        geo_nc = OUT_DIR / f'20240408180100_{ALT_KM}km_geo_1.0.nc'
        if geo_nc.exists():
            geo_nc.unlink()
        subprocess.run([
            sys.executable, str(ROOT / 'mask_lonlat_cli.py'),
            TIMESTAMP, TIMESTAMP, str(OUT_DIR),
            '--wl', 'geo',
            '--altkm', str(ALT_KM),
            '--dlon', str(DLON),
            '--dlat', str(DLAT),
            '--sunradii', '1.0',
            '--proc', str(args.proc),
        ], check=True)
        if not geo_nc.is_file():
            raise FileNotFoundError(f'expected geometric NetCDF output not created: {geo_nc}')
        with xarray.open_dataset(geo_nc) as ds_geo:
            of_geo = ds_geo['of'].values
            if of_geo.shape != expected_shape:
                raise ValueError(f'unexpected geo of shape: {of_geo.shape}')
            if not np.all(np.isfinite(of_geo)):
                raise ValueError('geo of contains NaN or infinite values')
            geo_eclipsed = int(np.count_nonzero((of_geo > 0.0) & (of_geo < 0.999)))
            if geo_eclipsed == 0:
                raise ValueError('no partially eclipsed bins detected in geometric mode')
    except Exception as error:
        print(f'FAIL: {error}', file=sys.stderr)
        return 1

    print(f'PASS: {expected_nc} (shape={expected_shape}, aia_eclipsed={eclipsed}, geo_eclipsed={geo_eclipsed})')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
