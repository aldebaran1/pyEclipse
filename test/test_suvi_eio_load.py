#!/usr/bin/env python3
"""Verify that eclipse.eio.load parses the downloaded SUVI Level-1b FITS."""

from pathlib import Path
import subprocess
import sys

from eclipse import eio


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SUVI_DIR = HERE / 'suvi'
SUVI_TIME = '2024-04-08T18:01'
SUVI_FILE = SUVI_DIR / 'OR_SUVI-L1b-He303_G16_s20240991800434_e20240991800434_c20240991801044.fits'
PLOT_FILE = HERE / 'suvi' / 'suvi_l1b_304.png'


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot', action='store_true',
                        help=f'save an imshow plot to {PLOT_FILE}')
    args = parser.parse_args()

    try:
        try:
            available = eio.get_suvi_filenames(str(SUVI_DIR), 304, SUVI_TIME)
        except FileNotFoundError:
            available = []
        if len(available) < 10:
            subprocess.run([
                sys.executable, str(ROOT / 'download_solar_images_cli.py'), SUVI_TIME,
                '--instrument', 'suvi', '--wl', '304', '--odir', str(SUVI_DIR),
            ], check=True)
        if not SUVI_FILE.is_file():
            raise FileNotFoundError(f'missing SUVI FITS: {SUVI_FILE}')
        raw = eio.load(folder=str(SUVI_DIR), wl=304, time=SUVI_TIME, instrument='suvi',
                       suvi_filter=False, bottom_percentile=0)
        filtered = eio.load(folder=str(SUVI_DIR), wl=304, time=SUVI_TIME, instrument='suvi',
                            suvi_filter=True, bottom_percentile=0)
        thresholded = eio.load(folder=str(SUVI_DIR), wl=304, time=SUVI_TIME, instrument='suvi',
                               suvi_filter=True, bottom_percentile=10)
        if 'SUVI304.0' not in raw.data_vars:
            raise ValueError(f'unexpected image variable: {list(raw.data_vars)}')
        if raw['SUVI304.0'].size == 0:
            raise ValueError('SUVI image contains no pixels')
        for attribute in ('time', 'x0', 'y0', 'pxarcsec', 'pixscale'):
            if attribute not in raw.attrs:
                raise ValueError(f'missing dataset attribute: {attribute}')
        if args.plot:
            import matplotlib.pyplot as plt

            figure, axes = plt.subplots(1, 3, figsize=(24, 8), sharex=True, sharey=True)
            images = (raw['SUVI304.0'].values, filtered['SUVI304.0'].values,
                      thresholded['SUVI304.0'].values)
            titles = ('Ten-frame temporal median', 'Temporal median + one 3x3 median pass',
                      'Temporal median + one median pass + positive p10')
            for axis, data, title in zip(axes, images, titles):
                plot = axis.imshow(data, origin='lower', aspect='equal', vmin=0, vmax=200,
                                   cmap='gist_stern')
                axis.set_title(f'{title}\nGOES SUVI 304 A, {raw.attrs["time"]}')
                axis.set_axis_off()
            colorbar = figure.colorbar(plot, ax=axes, fraction=0.046, pad=0.04)
            units = raw['SUVI304.0'].attrs.get('units') or 'image units'
            colorbar.set_label(f'Intensity [{units}]')
            figure.savefig(PLOT_FILE, dpi=200)
            plt.close(figure)
    except Exception as error:
        print(f'FAIL: {error}', file=sys.stderr)
        return 1

    print(f'PASS: parsed {SUVI_FILE.name}')
    if args.plot:
        print(f'Plot: {PLOT_FILE}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
