#!/usr/bin/env python3
"""Download, process, and plot co-temporal SDO AIA and GOES SUVI images."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

from eclipse import eio


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SDO_DIR = HERE / 'sdo'
SUVI_DIR = HERE / 'suvi'
TIMESTAMP = '2024-04-08T18:01'
PLOT_FILE = HERE / 'output' / 'sdo_suvi_comparison.png'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jsoc-email', default=os.environ.get('JSOC_EMAIL', ''),
                        help='registered JSOC email (or set JSOC_EMAIL)')
    args = parser.parse_args()

    try:
        aia_files = sorted(SDO_DIR.glob('*304*.fits'))
        if not aia_files:
            if not args.jsoc_email:
                raise ValueError('provide --jsoc-email or set JSOC_EMAIL to download AIA')
            subprocess.run([
                sys.executable, str(ROOT / 'download_solar_images_cli.py'), TIMESTAMP, TIMESTAMP,
                '--wl', '304', '--odir', str(SDO_DIR),
                '--jsoc-email', args.jsoc_email,
            ], check=True)
            aia_files = sorted(SDO_DIR.glob('*304*.fits'))
        if not aia_files:
            raise FileNotFoundError(f'no AIA 304A FITS found in {SDO_DIR}')

        try:
            suvi_files = eio.get_suvi_filenames(str(SUVI_DIR), 304, TIMESTAMP)
        except FileNotFoundError:
            suvi_files = []
        if len(suvi_files) < 10:
            subprocess.run([
                sys.executable, str(ROOT / 'download_solar_images_cli.py'), TIMESTAMP,
                '--instrument', 'suvi', '--wl', '304', '--odir', str(SUVI_DIR),
            ], check=True)

        aia = eio.load(folder=str(aia_files[-1]), wl=304, instrument='aia')
        # SUVI takes the pixelwise median of ten nearest observations, filters
        # once, and applies a positive-pixel p10 cutoff without a radius mask.
        suvi = eio.load(folder=str(SUVI_DIR), wl=304, time=TIMESTAMP, instrument='suvi')
        aia_key = next(name for name in aia.data_vars if name.startswith('AIA304'))
        suvi_key = next(name for name in suvi.data_vars if name.startswith('SUVI304'))

        import matplotlib.pyplot as plt

        figure, axes = plt.subplots(1, 2, figsize=(16, 8))
        panels = (
            (axes[0], aia[aia_key].values, 'SDO AIA 304 A', aia.attrs['time'], 1000,
             aia[aia_key].attrs.get('units') or 'counts'),
            (axes[1], suvi[suvi_key].values, 'GOES SUVI 304 A', suvi.attrs['time'], 200,
             suvi[suvi_key].attrs.get('units') or 'image units'),
        )
        for axis, data, label, time, maximum, units in panels:
            plot = axis.imshow(data, origin='lower', aspect='equal', vmin=0, vmax=maximum,
                               cmap='gist_stern')
            axis.set_title(f'{label}\n{time}')
            axis.set_axis_off()
            colorbar = figure.colorbar(plot, ax=axis, fraction=0.046, pad=0.04)
            colorbar.set_label(units)
        PLOT_FILE.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(PLOT_FILE, dpi=200)
        plt.close(figure)
    except Exception as error:
        print(f'FAIL: {error}', file=sys.stderr)
        return 1

    print(f'PASS: {PLOT_FILE}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
