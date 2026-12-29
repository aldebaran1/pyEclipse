"""Tests for temporal-median SUVI compositing, single median filtering, and p10."""

from datetime import datetime, timedelta

from astropy.io import fits
import numpy as np
import pytest
from scipy import ndimage

from eclipse import eio


def test_percentile_ignores_zero_padding():
    image = np.zeros((10, 10))
    image[0, :4] = [1, 2, 3, 4]
    cleaned, metadata = eio._threshold_suvi_image(image, percentile=25)
    assert metadata['suvi_percentile_threshold'] == 1.75
    np.testing.assert_array_equal(cleaned[0, :4], [0, 2, 3, 4])
    np.testing.assert_array_equal(image[0, :4], [1, 2, 3, 4])


def test_threshold_does_not_depend_on_pixel_position():
    image = np.arange(100, dtype=float).reshape(10, 10)
    cleaned, metadata = eio._threshold_suvi_image(image)
    reversed_image = image[::-1, ::-1]
    reversed_cleaned, reversed_metadata = eio._threshold_suvi_image(reversed_image)
    np.testing.assert_array_equal(reversed_cleaned, cleaned[::-1, ::-1])
    assert metadata['suvi_percentile_threshold'] == reversed_metadata['suvi_percentile_threshold']


def test_zero_percentile_preserves_faint_signal_everywhere():
    image = np.ones((72, 72))
    cleaned, metadata = eio._threshold_suvi_image(image, percentile=0)
    np.testing.assert_array_equal(cleaned, image)
    assert metadata['suvi_removed_flux_fraction'] == 0


def test_empty_image_does_not_compute_an_invalid_percentile():
    cleaned, metadata = eio._threshold_suvi_image(np.zeros((8, 8)))
    assert not cleaned.any()
    assert metadata['suvi_percentile_threshold'] == 0
    assert metadata['suvi_removed_flux_fraction'] == 0


@pytest.mark.parametrize('percentile', [-1, 101, np.nan])
def test_invalid_percentile_rejected(percentile):
    with pytest.raises(ValueError, match='bottom_percentile'):
        eio._threshold_suvi_image(np.ones((8, 8)), percentile=percentile)


def test_loader_temporal_median_then_single_spatial_median_then_percentile(tmp_path):
    rng = np.random.default_rng(42)
    base = rng.uniform(1, 10, (32, 32))
    stack = np.stack([base + index for index in range(10)])
    stack[:, 2:7, 2:7] = 80
    stack[0, 0, 0] = np.nan
    stack[0, 10, 10] = 10000
    for index, values in enumerate(stack):
        hdu = fits.PrimaryHDU(values)
        hdu.header.update({
            'DATE-OBS': (datetime(2024, 4, 8, 18) + timedelta(minutes=index)).isoformat(),
            'WAVELNTH': 304.0, 'CRPIX1': 16.5, 'CRPIX2': 16.5,
            'CDELT1': 2.5, 'CROTA2': 0.0, 'RSUN': 5.0, 'BUNIT': 'W m-2 sr-1',
        })
        hdu.writeto(tmp_path / f'OR_SUVI_G16_{index}.fits')

    raw = eio.load(str(tmp_path), wl=304, time='2024-04-08T18:00', instrument='suvi',
                   suvi_filter=False, bottom_percentile=0)
    median = np.nanmedian(stack, axis=0)
    np.testing.assert_array_equal(raw['SUVI304.0'].values, median)
    assert not np.allclose(median, np.nanmean(stack, axis=0))
    assert not np.allclose(median, np.nanmin(stack, axis=0))

    result = eio.load(str(tmp_path), wl=304, time='2024-04-08T18:00', instrument='suvi')
    expected = ndimage.median_filter(median, 3)
    cutoff = np.percentile(expected[np.isfinite(expected) & (expected > 0)], 10)
    expected[expected <= cutoff] = 0
    np.testing.assert_array_equal(result['SUVI304.0'].values, expected)
    assert result['SUVI304.0'].values[4, 4] == 80
    assert result.attrs['suvi_reduction'] == 'nanmedian'
    assert result.attrs['suvi_image_count'] == 10
    assert result.attrs['suvi_percentile'] == 10
    assert result['SUVI304.0'].attrs['units'] == 'W m-2 sr-1'
    assert not any('background' in key or 'radius' in key for key in result.attrs)
