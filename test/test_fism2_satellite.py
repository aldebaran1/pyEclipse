#!/usr/bin/env python3
"""Test fism2_satellite_demo.py and fism.utils.estimate_fism2_eclipse_irradiance."""

import argparse
from datetime import datetime
import os
from pathlib import Path
import subprocess
import sys

import netCDF4
import numpy as np
from scipy.io import readsav
import yaml

from fism import fism2
from fism.utils import estimate_fism2_eclipse_irradiance


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT_DIR = HERE / 'output'
DEFAULT_BOX_AIA = Path('/Users/mraks1/Library/CloudStorage/Box-Box/Projects/eclipse/Eclipse_20240408/sdoaia')
DEFAULT_BOX_XRT = Path('/Users/mraks1/Library/CloudStorage/Box-Box/Projects/eclipse/Eclipse_20240408/xrt/Composite_XRT20240408_200335.7.fits')
REQUIRED_CHANNELS = ('94', '171', '304', '335')
T0_STR = '2024-04-08T17:55:00'
IMG_TIME = '2024-04-08T18:01'


def ensure_aia_dir(aia_dir: Path, jsoc_email: str) -> Path:
    """Use ``aia_dir`` if it exists; otherwise populate ``test/sdo`` if email is given."""
    if aia_dir.is_dir() and any(aia_dir.glob('*.fits')):
        return aia_dir
    sdo_dir = HERE / 'sdo'
    sdo_dir.mkdir(parents=True, exist_ok=True)
    for wl in REQUIRED_CHANNELS:
        if not list(sdo_dir.glob(f'*{wl}*.fits')):
            if not jsoc_email:
                raise FileNotFoundError(
                    f'AIA directory {aia_dir} not found and missing *{wl}*.fits in {sdo_dir}; '
                    'pass --aia-dir or --jsoc-email'
                )
            subprocess.run([
                sys.executable, str(ROOT / 'download_solar_images_cli.py'),
                IMG_TIME, IMG_TIME,
                '--wl', wl, '--odir', str(sdo_dir),
                '--jsoc-email', jsoc_email,
            ], check=True)
    return sdo_dir


def verify_point_matches_gridded():
    """Verify estimate_fism2_eclipse_irradiance matches gridded fism.fism2 at (20N, 105W)."""
    mask_nc = HERE / '20240408180000_150km_alleof.nc'
    sav_path = HERE / '2024' / 'FISM_60sec_2024099_v02_01.sav'
    if not mask_nc.is_file() or not sav_path.is_file():
        raise FileNotFoundError(f'Missing offline fixtures: {mask_nc} or {sav_path}')

    lat, lon, _, masks = fism2.read_masks(mask_nc)
    ilat = int(np.argmin(np.abs(lat - 20.0)))
    ilon = int(np.argmin(np.abs(lon - (-105.0))))
    pt_eof = {k: float(v[ilat, ilon]) for k, v in masks.items()}
    ts = datetime(2024, 4, 8, 18, 0, 0)

    res = estimate_fism2_eclipse_irradiance(
        eof=pt_eof, times=ts, glon=float(lon[ilon]), glat=float(lat[ilat]),
        alt_km=150.0, archive=str(HERE), include_bins=True,
    )

    cfg_path = ROOT / 'src' / 'fism' / 'cfg' / 'fism_for_eclipse.yml'
    with cfg_path.open('r', encoding='utf-8') as fh:
        cfg = yaml.safe_load(fh)['defaults']
    tags = readsav(str(ROOT / 'src' / 'fism' / 'cfg' / 'best_primary_proxy.sav'),
                   python_dict=True)['best_primary_tag']
    data = fism2.load_fism2(sav_path)
    mapping = fism2.proxy_channels(tags, masks)
    factors = fism2.map_occultation(masks, mapping)
    spec, _ = fism2.select_spectrum(data, ts)
    ref_spec = factors[ilat, ilon] * spec

    spec_diff = float(np.max(np.abs(res['msk_irradiance'][0] - ref_spec)))
    if spec_diff > 1e-12:
        raise ValueError(f'Point vs gridded FISM2 spectral mismatch: max diff = {spec_diff}')

    for group, (_, starts, ends) in fism2.configured_bins(cfg).items():
        ref_bin = fism2.integrate_bins(data['wavelength'], ref_spec, starts, ends)
        bin_diff = float(np.max(np.abs(res['bins'][group]['msk_irradiance'][0] - ref_bin)))
        if bin_diff > 1e-12:
            raise ValueError(f'Point vs gridded {group} bin mismatch: max diff = {bin_diff}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--aia-dir', type=Path, default=DEFAULT_BOX_AIA,
                        help='Directory with SDO AIA FITS images')
    parser.add_argument('--xrt', type=Path, default=DEFAULT_BOX_XRT,
                        help='Optional Hinode XRT FITS file')
    parser.add_argument('--jsoc-email', default=os.environ.get('JSOC_EMAIL', ''),
                        help='JSOC email for downloading missing AIA FITS if --aia-dir is unavailable')
    args = parser.parse_args()

    try:
        # 1. Exact offline cross-check against gridded FISM2 pipeline
        verify_point_matches_gridded()

        # 2. Run fism2_satellite_demo.py end-to-end and write outputs to test/output/
        aia_dir = ensure_aia_dir(args.aia_dir, args.jsoc_email)
        OUT_DIR.mkdir(parents=True, exist_ok=True)
        nc_out = OUT_DIR / 'fism2_satellite_20240408_175500.nc4'
        png_out = OUT_DIR / 'fism2_satellite_20240408_175500.png'
        for artifact in (nc_out, png_out):
            if artifact.exists():
                artifact.unlink()

        cmd = [
            sys.executable, str(ROOT / 'fism2_satellite_demo.py'),
            '--aia-dir', str(aia_dir),
            '--archive', str(HERE),
            '--outdir', str(OUT_DIR),
            '--t0', T0_STR,
            '--npts', '31',
            '--dt', '30',
        ]
        if args.xrt is not None and args.xrt.exists():
            cmd.extend(['--xrt', str(args.xrt)])
        subprocess.run(cmd, check=True)

        if not nc_out.is_file():
            raise FileNotFoundError(f'Expected NetCDF4 output missing: {nc_out}')
        if not png_out.is_file() or png_out.stat().st_size == 0:
            raise FileNotFoundError(f'Expected PNG figure missing or empty: {png_out}')

        with netCDF4.Dataset(nc_out) as ds:
            if len(ds.dimensions['nTime']) != 31 or len(ds.dimensions['nWave']) != 1900:
                raise ValueError(f'Unexpected NetCDF dimensions: {ds.dimensions}')
            for grp in ('channel_eof', 'euvac', 'sb_waccm', 'sb_tgcm'):
                if grp not in ds.groups:
                    raise ValueError(f'Missing expected NetCDF group: {grp}')
            base = np.asarray(ds['fism2'][:])
            masked = np.asarray(ds['msk_irradiance'][:])
            eof_spec = np.asarray(ds['eof_spectrum'][:])
            if not (np.all(np.isfinite(masked)) and np.all(masked >= 0)):
                raise ValueError('msk_irradiance contains NaN or negative values')
            if np.any(masked > base + 1e-10):
                raise ValueError('msk_irradiance exceeds unmasked FISM2 baseline')
            min_eof = float(np.min(eof_spec))
            if not (0.0 < min_eof < 0.5):
                raise ValueError(f'Unexpected minimum EOF along eclipse pass: {min_eof}')
    except Exception as error:
        print(f'FAIL: {error}', file=sys.stderr)
        return 1

    print(f'PASS: {nc_out.name}, {png_out.name} (min_eof={min_eof:.4f})')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
