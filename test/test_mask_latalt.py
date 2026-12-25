#!/usr/bin/env python3
"""Test mask_latalt_cli.py for both SDO AIA 193 A and geometric ('geo') latitude-altitude profiles."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

import matplotlib.pyplot as plt
import numpy as np
import xarray


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SDO_DIR = HERE / 'sdo'
OUT_DIR = HERE / 'output' / 'latalt'
TIMESTAMP = '2024-04-08T18:01'
GLON = -105.0
GLAT_RANGE = (10.0, 32.0)
DLAT = 0.5
ALT_RANGE = (0.0, 400.0)
DALT = 20.0
WL = 193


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
                sys.executable, str(ROOT / 'download_solar_images_cli.py'),
                TIMESTAMP, TIMESTAMP,
                '--wl', str(WL), '--odir', str(SDO_DIR),
                '--jsoc-email', args.jsoc_email,
            ], check=True)
            aia_files = sorted(SDO_DIR.glob(f'*{WL}*.fits'))
        if not aia_files:
            raise FileNotFoundError(f'no AIA {WL}A FITS found in {SDO_DIR}')

        OUT_DIR.mkdir(parents=True, exist_ok=True)
        sdo_nc = OUT_DIR / f'20240408180100_{GLON}lon_{WL}_1.nc'
        sdo_png = OUT_DIR / f'20240408180100_{GLON}lon_{WL}_1.png'
        geo_nc = OUT_DIR / f'20240408180100_{GLON}lon_geo_1.0.nc'
        geo_png = OUT_DIR / f'20240408180100_{GLON}lon_geo_1.0.png'
        for p in (sdo_nc, sdo_png, geo_nc, geo_png):
            if p.exists():
                p.unlink()

        # Run mask_latalt_cli.py for SDO AIA 193 A
        subprocess.run([
            sys.executable, str(ROOT / 'mask_latalt_cli.py'),
            TIMESTAMP, TIMESTAMP, str(GLON), str(OUT_DIR),
            '--imdir', str(SDO_DIR),
            '--wl', str(WL),
            '--instrument', 'aia',
            '--glat', str(GLAT_RANGE[0]), str(GLAT_RANGE[1]),
            '--dlat', str(DLAT),
            '--altkm', str(ALT_RANGE[0]), str(ALT_RANGE[1]),
            '--dalt', str(DALT),
            '--proc', str(args.proc),
            '--plot',
        ], check=True)

        # Run mask_latalt_cli.py for Geometric mode
        subprocess.run([
            sys.executable, str(ROOT / 'mask_latalt_cli.py'),
            TIMESTAMP, TIMESTAMP, str(GLON), str(OUT_DIR),
            '--wl', 'geo',
            '--sunradii', '1.0',
            '--glat', str(GLAT_RANGE[0]), str(GLAT_RANGE[1]),
            '--dlat', str(DLAT),
            '--altkm', str(ALT_RANGE[0]), str(ALT_RANGE[1]),
            '--dalt', str(DALT),
            '--proc', str(args.proc),
            '--plot',
        ], check=True)

        for artifact in (sdo_nc, sdo_png, geo_nc, geo_png):
            if not artifact.is_file():
                raise FileNotFoundError(f'expected output not created: {artifact}')

        expected_shape = (
            int(round((GLAT_RANGE[1] - GLAT_RANGE[0]) / DLAT)) + 1,
            int(round((ALT_RANGE[1] - ALT_RANGE[0]) / DALT)) + 1,
        )
        with xarray.open_dataset(sdo_nc) as ds_sdo, xarray.open_dataset(geo_nc) as ds_geo:
            glat = ds_sdo['glat'].values
            alt_km = ds_sdo['alt_km'].values
            of_sdo = ds_sdo['of'].values
            of_geo = ds_geo['of'].values

        for label, arr in (('SDO 193A', of_sdo), ('geo', of_geo)):
            if arr.shape != expected_shape:
                raise ValueError(f'{label} shape {arr.shape} != expected {expected_shape}')
            if not np.all(np.isfinite(arr)):
                raise ValueError(f'{label} profile contains NaN or infinite values')
            if arr.min() < -1e-6 or arr.max() > 1.0 + 1e-6:
                raise ValueError(f'{label} values out of [0, 1] bounds: [{arr.min()}, {arr.max()}]')
            if not np.any((arr > 0.0) & (arr < 0.9)):
                raise ValueError(f'{label} profile did not capture eclipse shadow')

        # Save side-by-side comparison plot (SDO 193 A vs Geometric vs Difference)
        comp_png = OUT_DIR / 'latalt_193_vs_geo_comparison.png'
        diff = of_sdo - of_geo
        dmax = max(float(np.max(np.abs(diff))), 1e-3)

        fig, axes = plt.subplots(1, 3, figsize=(18, 5), sharex=True, sharey=True)
        panels = [
            (axes[0], of_sdo.T, f'SDO AIA {WL} A', 'nipy_spectral', 0.0, 1.0, 'EOF'),
            (axes[1], of_geo.T, 'Geometric (srad=1.0)', 'nipy_spectral', 0.0, 1.0, 'EOF'),
            (axes[2], diff.T, f'Difference (AIA {WL} A - Geo)', 'RdBu_r', -dmax, dmax, 'Delta EOF'),
        ]
        for ax, data, title, cmap, vmin, vmax, clabel in panels:
            mesh = ax.pcolormesh(glat, alt_km, data, cmap=cmap, vmin=vmin, vmax=vmax, shading='gouraud')
            if cmap == 'nipy_spectral':
                levels = np.linspace(max(0.05, float(np.min(data))), 0.99, 20)
                ax.contour(glat, alt_km, data, levels=levels, colors='w', linewidths=0.5)
            ax.set_title(f'{title}\n{TIMESTAMP} UTC, lon={GLON} deg')
            ax.set_xlabel('Geographic latitude [deg]')
            fig.colorbar(mesh, ax=ax, label=clabel)
        axes[0].set_ylabel('Altitude [km]')
        fig.tight_layout()
        fig.savefig(comp_png, dpi=200)
        plt.close(fig)
    except Exception as error:
        print(f'FAIL: {error}', file=sys.stderr)
        return 1

    print(
        f'PASS: {sdo_nc.name}, {geo_nc.name} '
        f'(shape={expected_shape}, sdo_min={of_sdo.min():.4f}, geo_min={of_geo.min():.4f}, '
        f'max_abs_diff={np.max(np.abs(of_sdo - of_geo)):.4f})'
    )
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
