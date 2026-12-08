#!/usr/bin/env python3
"""Run the offline 2024-04-08 18:00 UTC FISM2 eclipse example."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT_NAME = 'FISM_MASKED_20240408_180000.nc4'


def verify_inputs():
    """Check the copied Box fixtures before invoking the cache-aware CLI."""
    with (HERE / 'inputs.json').open() as file:
        manifest = json.load(file)
    for name, metadata in manifest.items():
        path = HERE / name
        if not path.is_file():
            raise FileNotFoundError(f'Missing example input: {path}')
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if digest != metadata['sha256']:
            raise ValueError(f'Example input checksum mismatch: {path}')


def verify_output(path):
    import netCDF4
    import numpy as np

    with netCDF4.Dataset(path) as ds:
        if ds.Year_DOY != '2024099' or float(ds.SecondOfDay) != 64800:
            raise ValueError('Output has an unexpected date or FISM2 sample time')
        if ds['msk_irradiance'].shape != (180, 360, 1900):
            raise ValueError('Expected a 180 x 360 x 1900 full-spectrum output')
        baseline = ds['fism2'][:]
        for start in range(0, 180, 10):
            block = ds['msk_irradiance'][start:start + 10, :, :]
            if (not np.all(np.isfinite(block)) or np.any(block < 0)
                    or np.any(block > baseline * 1.000001)):
                raise ValueError('Masked spectra must be finite and bounded by the unmasked spectrum')
        for name, label, count in [('euvac', 'gitm', 59), ('sb_tgcm', 'tlsm', 37),
                                   ('sb_waccm', 'waccmx', 24)]:
            group = ds[name]
            irradiance = group[f'msk_irradiance_{label}'][:]
            eof = group['EOF'][:]
            if irradiance.shape != (180, 360, count):
                raise ValueError(f'Unexpected bin dimensions in {name}')
            if not np.all(np.isfinite(irradiance)) or np.any(irradiance < 0):
                raise ValueError(f'Invalid integrated irradiance in {name}')
            if (not np.all(np.isfinite(eof)) or np.any(eof < 0)
                    or np.any(eof > 1.000001) or not np.any((eof > 0) & (eof < 1))):
                raise ValueError(f'Invalid or missing eclipse attenuation in {name}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=HERE / 'output',
                        help='Output directory (default: test/output)')
    parser.add_argument('--overwrite', action='store_true', help='Replace an existing example output')
    args = parser.parse_args()
    try:
        verify_inputs()
        output_dir = args.output_dir.expanduser().resolve()
        command = [sys.executable, str(ROOT / 'fism_for_eclipse.py'),
                   '--yd', '20240408', '--archive', str(HERE),
                   '--msk_fl', str(HERE / '20240408180000_150km_alleof.nc'),
                   '--config', str(ROOT / 'src/pyFISM/cfg/fism_for_eclipse.yml'),
                   '--outdir', str(output_dir), '-V', '1']
        if args.overwrite:
            command.append('--overwrite')
        subprocess.run(command, check=True)
        output = output_dir / OUTPUT_NAME
        verify_output(output)
        print(f'PASS: {output}', flush=True)
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        parser.exit(1, f'FISM2 example: {error}\n')


if __name__ == '__main__':
    main()
