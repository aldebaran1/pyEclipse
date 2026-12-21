#!/usr/bin/env python3
"""Download a known AIA image and compare it to the local reference FITS."""

import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
REFERENCE = HERE / 'sdo' / 'aia.lev1_euv_12s.2024-04-08T180106Z.193.image_lev1.fits'
TIMESTAMP = '2024-04-08T18:01'


def sha256(path):
    """Return a file's digest without loading the complete FITS into memory."""
    digest = hashlib.sha256()
    with path.open('rb') as file:
        for chunk in iter(lambda: file.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jsoc-email', default=os.environ.get('JSOC_EMAIL', ''),
                        help='registered JSOC email (or set JSOC_EMAIL)')
    args = parser.parse_args()

    if not args.jsoc_email:
        print('FAIL: provide --jsoc-email or set JSOC_EMAIL', file=sys.stderr)
        return 1
    if not REFERENCE.is_file():
        print(f'FAIL: missing reference FITS: {REFERENCE}', file=sys.stderr)
        return 1

    try:
        with tempfile.TemporaryDirectory(prefix='pyeclipse-sdo-') as directory:
            output_dir = Path(directory)
            command = [
                sys.executable, str(ROOT / 'dlSunImage.py'), TIMESTAMP, TIMESTAMP,
                '--wl', '193', '--odir', str(output_dir),
                '--jsoc-email', args.jsoc_email,
            ]
            subprocess.run(command, check=True)
            downloaded = list(output_dir.glob('*.fits'))
            if len(downloaded) != 1:
                raise ValueError(f'expected one downloaded FITS, found {len(downloaded)}')
            if downloaded[0].name != REFERENCE.name:
                raise ValueError(f'unexpected filename: {downloaded[0].name}')
            if sha256(downloaded[0]) != sha256(REFERENCE):
                raise ValueError('downloaded FITS checksum does not match the reference')
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        print(f'FAIL: {error}', file=sys.stderr)
        return 1

    print(f'PASS: {REFERENCE.name}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
