"""Offline tests for nearest-ten SUVI selection and median compositing."""

from datetime import datetime, timedelta
from astropy.io import fits
import numpy as np
import pytest

from eclipse import eio


TARGET = datetime(2024, 4, 8, 18)


def write_suvi(folder, minutes, value=1, wavelength=304, satellite=16, utc_suffix=False):
    observed = TARGET + timedelta(minutes=minutes)
    path = folder / (f'OR_SUVI-L1b-test_G{satellite}_s{observed:%Y%j%H%M%S}'
                     f'_{wavelength}.fits')
    hdu = fits.PrimaryHDU(np.full((8, 8), value, dtype=np.float64))
    hdu.header.update({
        'DATE-OBS': observed.isoformat() + ('Z' if utc_suffix else ''),
        'INSTRUME': 'SUVI', 'WAVELNTH': float(wavelength),
        'CRPIX1': 4.5, 'CRPIX2': 4.5, 'CDELT1': 2.5,
    })
    hdu.writeto(path)
    return str(path)


def test_selects_ten_closest_without_ten_minute_cutoff(tmp_path):
    offsets = [-65, -50, -35, -25, -15, -5, 5, 15, 25, 35, 50, 65]
    paths = {offset: write_suvi(tmp_path, offset, value=index ** 2)
             for index, offset in enumerate(offsets)}
    selected = eio.get_suvi_filenames(str(tmp_path), '304', TARGET)
    expected = [-5, 5, -15, 15, -25, 25, -35, 35, -50, 50]
    assert selected == [paths[offset] for offset in expected]

    dataset = eio.load(str(tmp_path), wl='304', time=TARGET, instrument='suvi',
                       suvi_filter=False, bottom_percentile=0)
    np.testing.assert_allclose(dataset['SUVI304.0'].values, np.median(np.arange(1, 11) ** 2))
    assert dataset.attrs['suvi_reduction'] == 'nanmedian'
    assert dataset.attrs['suvi_image_count'] == 10
    assert dataset.attrs['time'] == TARGET - timedelta(minutes=5)


def test_filters_wavelength_and_satellite_before_ranking(tmp_path):
    expected = [write_suvi(tmp_path, 20 * index, satellite=18) for index in range(1, 11)]
    write_suvi(tmp_path, 0, satellite=16)
    write_suvi(tmp_path, 0, satellite=18, wavelength=195)
    assert eio.get_suvi_filenames(str(tmp_path), 304, TARGET, sn=18) == expected


def test_normalizes_requested_and_header_times_to_utc(tmp_path):
    paths = [write_suvi(tmp_path, offset, utc_suffix=offset % 2 == 0)
             for offset in range(11)]
    selected = eio.get_suvi_filenames(str(tmp_path), 304, '2024-04-08T20:00:00+02:00')
    assert selected == paths[:10]


def test_uses_all_available_when_fewer_than_ten(tmp_path):
    paths = [write_suvi(tmp_path, minutes) for minutes in (30, 60, 90)]
    assert eio.get_suvi_filenames(str(tmp_path), 304, TARGET) == paths


def test_skips_invalid_fits_and_reports_no_matches(tmp_path):
    (tmp_path / 'invalid.fits').write_text('not a FITS file')
    write_suvi(tmp_path, 0, wavelength=195)
    with pytest.raises(FileNotFoundError, match='No matching SUVI 304A images'):
        eio.get_suvi_filenames(str(tmp_path), 304, TARGET)


def test_explicit_single_fits_still_loads_directly(tmp_path):
    path = write_suvi(tmp_path, 120, value=17)
    image = eio.load(path, wl=304, instrument='suvi',
                     suvi_filter=False, bottom_percentile=0)
    np.testing.assert_array_equal(image['SUVI304.0'].values, np.full((8, 8), 17))
