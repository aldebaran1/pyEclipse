#!/usr/bin/env python3
"""Download and validate a known AIA image."""

import argparse
import os
from pathlib import Path
import subprocess
import sys
from astropy.io import fits


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SDO_DIR = HERE / 'sdo'
TIMESTAMP = '2024-04-08T18:01'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jsoc-email', default=os.environ.get('JSOC_EMAIL', ''),
                        help='registered JSOC email (or set JSOC_EMAIL)')
    args = parser.parse_args()

    if not args.jsoc_email:
        print('FAIL: provide --jsoc-email or set JSOC_EMAIL', file=sys.stderr)
        return 1
    try:
        command = [
            sys.executable, str(ROOT / 'download_solar_images_cli.py'), TIMESTAMP, TIMESTAMP,
            '--wl', '193', '--odir', str(SDO_DIR),
            '--jsoc-email', args.jsoc_email,
        ]
        subprocess.run(command, check=True)
        downloaded = list(SDO_DIR.glob('aia.lev1_euv_12s.2024-04-08T180106Z.193.image_lev1.fits'))
        if not downloaded:
            raise ValueError('no AIA FITS was downloaded')
        wavelength = fits.getheader(downloaded[-1], 1)['WAVELNTH']
        if wavelength != 193:
            raise ValueError(f'unexpected wavelength: {wavelength}')
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        print(f'FAIL: {error}', file=sys.stderr)
        return 1

    print(f'PASS: downloaded {downloaded[-1].name}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
