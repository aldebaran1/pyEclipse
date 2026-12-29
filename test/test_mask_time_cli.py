"""Offline checks for time-series masks and AIA/SUVI CLI support."""

from datetime import datetime, timedelta
from pathlib import Path
import subprocess
import sys

from astropy.io import fits
import numpy as np
import pytest
import xarray as xr

from eclipse import utils
import mask_time_cli


SCRIPT = Path(mask_time_cli.__file__).resolve()


@pytest.mark.parametrize('key', ['AIA304', 'SUVI304.0'])
def test_time_series_fast_path_matches_dense_masks(key):
    image = np.arange(1, 1025, dtype=float).reshape(32, 32)
    sun = xr.Dataset({key: (('x', 'y'), image)})
    sun.attrs.update(x0=16.0, y0=16.0, pixscale=5000.0)
    times, values = utils.eof_time_sdo(
        sun, datetime(2024, 4, 8, 17, 50), datetime(2024, 4, 8, 18, 1),
        glon=-105.0, glat=20.0, ghgt=0, wl=304, dm=0, ds=60,
    )
    expected = [utils.mask_sdo_ephem(time, -105.0, 20.0, 0, 16.0, 16.0, image, 5000.0)
                for time in times]
    np.testing.assert_allclose(values, expected, atol=1e-12)


def test_default_geo_cli_needs_no_image_config(tmp_path):
    output = tmp_path / 'output'
    result = subprocess.run([
        sys.executable, str(SCRIPT), '2024-04-08T18:00', '2024-04-08T18:02',
        '-105', '20', str(output),
    ], cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    with xr.open_dataset(next(output.glob('*.nc'))) as ds:
        assert ds['geo'].dims == ('time',)
        assert ds.sizes['time'] == 3
        assert ds['geo'].attrs['instrument'] == 'GEO'
        assert np.isfinite(ds['geo']).all()


@pytest.mark.parametrize('percentile', [None, 70])
def test_suvi_cli_forwards_image_directory_and_time(tmp_path, percentile):
    image_dir = tmp_path / 'solar images'
    image_dir.mkdir()
    for index in range(10):
        observed = datetime(2024, 4, 8, 17, 40) + timedelta(minutes=2 * index)
        image = fits.PrimaryHDU(np.arange(64, dtype=float).reshape(8, 8) + 10 + index)
        image.header.update({
            'DATE-OBS': observed.isoformat(), 'WAVELNTH': 304.0,
            'CRPIX1': 4.5, 'CRPIX2': 4.5, 'CDELT1': 2.5,
        })
        image.writeto(image_dir / f'OR_SUVI_G16_{index}.fits')
    output = tmp_path / 'output'
    result = subprocess.run([
        sys.executable, str(SCRIPT), '2024-04-08T18:01', '2024-04-08T18:02',
        '-105', '20', str(output), '--wl', '304', '--instrument', 'suvi',
        '--imdir', str(image_dir), '--imtime', '2024-04-08T18:00', '--tres', '30', '--sn', '16',
        *(['--suvi-percentile', str(percentile)] if percentile is not None else []),
    ], cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    with xr.open_dataset(next(output.glob('*.nc'))) as ds:
        assert ds['304'].dims == ('time',)
        assert ds.sizes['time'] == 3
        assert ds['304'].attrs['instrument'] == 'SUVI'
        assert ds['304'].attrs['time_image'] == '2024-04-08T17:58:00'
        assert ds['304'].attrs['suvi_percentile'] == (10 if percentile is None else percentile)
        assert ds['304'].attrs['suvi_reduction'] == 'nanmedian'
        assert ds['304'].attrs['suvi_image_count'] == 10
        assert np.isfinite(ds['304']).all()


def test_missing_image_is_not_silently_skipped(tmp_path):
    output = tmp_path / 'output'
    with pytest.raises(FileNotFoundError, match='Solar image path'):
        mask_time_cli.main(
            ['2024-04-08T18:00', '2024-04-08T18:01'], glon=-105, glat=20,
            odir=output, aiafolder=tmp_path / 'missing', wll=['304'], instrument='suvi',
        )
    assert not list(output.glob('*.nc'))
