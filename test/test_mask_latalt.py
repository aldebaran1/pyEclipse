#!/usr/bin/env python3
"""Test mask_latalt.py for both SDO AIA 193 A and geometric ('geo') latitude-altitude profiles."""

import argparse
from datetime import datetime
import os
from pathlib import Path
import subprocess
import sys

import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import mask_latalt  # noqa: E402


SDO_DIR = HERE / 'sdo'
OUT_DIR = HERE / 'output' / 'latalt'
TIMESTAMP = '2024-04-08T18:01'
T_DT = datetime(2024, 4, 8, 18, 1)
GLON = -105.0
GLAT_RANGE = (10.0, 32.0)
DLAT = 0.5
ALT_MAX_KM = 400.0
DALT_KM = 20.0
WL = 193


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jsoc-email', default=os.environ.get('JSOC_EMAIL', ''),
                        help='registered JSOC email (only required if 193A FITS is missing)')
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
        glat = np.arange(GLAT_RANGE[0], GLAT_RANGE[1] + 1e-9, DLAT)
        ghgt = np.arange(0.0, ALT_MAX_KM * 1e3 + 1.0, DALT_KM * 1e3)

        # 1. Compute and validate SDO 193 A and Geometric profiles
        xglat_sdo, ghgt_sdo, of_sdo = mask_latalt.compute_latalt(
            T=T_DT, glon_center=GLON, glat_segments=[glat], ghgt=ghgt,
            wl=WL, instrument='aia', aiafolder=str(SDO_DIR),
        )
        xglat_geo, ghgt_geo, of_geo = mask_latalt.compute_latalt(
            T=T_DT, glon_center=GLON, glat_segments=[glat], ghgt=ghgt,
            wl='geo', srad_fact=1.0,
        )

        expected_shape = (glat.size, ghgt.size)
        for label, arr in (('SDO 193A', of_sdo), ('geo', of_geo)):
            if arr.shape != expected_shape:
                raise ValueError(f'{label} shape {arr.shape} != expected {expected_shape}')
            if not np.all(np.isfinite(arr)):
                raise ValueError(f'{label} profile contains NaN or infinite values')
            if arr.min() < -1e-6 or arr.max() > 1.0 + 1e-6:
                raise ValueError(f'{label} values out of [0, 1] bounds: [{arr.min()}, {arr.max()}]')
            if not np.any((arr > 0.0) & (arr < 0.9)):
                raise ValueError(f'{label} profile did not capture eclipse shadow')

        # 2. Exercise the CLI entrypoint for both modes
        sdo_png = OUT_DIR / 'latalt_sdo_193.png'
        geo_png = OUT_DIR / 'latalt_geo.png'
        for mode_wl, png_path in ((str(WL), sdo_png), ('geo', geo_png)):
            subprocess.run([
                sys.executable, str(ROOT / 'mask_latalt.py'), TIMESTAMP,
                '--glon', str(GLON),
                '--glat', str(GLAT_RANGE[0]), str(GLAT_RANGE[1]),
                '--dlat', str(DLAT),
                '--altmax', str(ALT_MAX_KM),
                '--dalt', str(DALT_KM),
                '--wl', mode_wl,
                '--imdir', str(SDO_DIR),
                '--save', str(png_path),
            ], check=True)
            if not png_path.is_file():
                raise FileNotFoundError(f'CLI did not create plot: {png_path}')

        # 3. Save a side-by-side comparison plot (SDO 193 A vs Geometric vs Difference)
        comp_png = OUT_DIR / 'latalt_193_vs_geo_comparison.png'
        alt_km = ghgt / 1e3
        diff = of_sdo - of_geo
        dmax = max(float(np.max(np.abs(diff))), 1e-3)

        fig, axes = plt.subplots(1, 3, figsize=(18, 5), sharex=True, sharey=True)
        panels = [
            (axes[0], of_sdo.T, f'SDO AIA {WL} A', 'nipy_spectral', 0.0, 1.0, 'EOF'),
            (axes[1], of_geo.T, 'Geometric (srad=1.0)', 'nipy_spectral', 0.0, 1.0, 'EOF'),
            (axes[2], diff.T, f'Difference (AIA {WL} A - Geo)', 'RdBu_r', -dmax, dmax, 'Delta EOF'),
        ]
        for ax, data, title, cmap, vmin, vmax, clabel in panels:
            mesh = ax.pcolormesh(xglat_sdo, alt_km, data, cmap=cmap, vmin=vmin, vmax=vmax, shading='gouraud')
            if cmap == 'nipy_spectral':
                levels = np.linspace(max(0.05, float(np.min(data))), 0.99, 20)
                ax.contour(xglat_sdo, alt_km, data, levels=levels, colors='w', linewidths=0.5)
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
        f'PASS: {comp_png} '
        f'(shape={expected_shape}, sdo_min={of_sdo.min():.4f}, geo_min={of_geo.min():.4f}, '
        f'max_abs_diff={np.max(np.abs(of_sdo - of_geo)):.4f})'
    )
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
