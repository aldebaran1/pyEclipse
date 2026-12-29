"""Check that AIA validity is based on FITS content, not compressed file size."""

import warnings
from types import SimpleNamespace
from unittest.mock import Mock

from astropy.io import fits
from astropy.utils.exceptions import AstropyUserWarning
import numpy as np
import pytest

import download_solar_images_cli as downloader


def write_aia(path, wavelength=94, compressed=False, values=None, quality=0):
    if values is None:
        values = np.arange(1, 1025, dtype=np.int16).reshape(32, 32)
    image = fits.CompImageHDU(values) if compressed else fits.ImageHDU(values)
    image.header.update({'WAVELNTH': wavelength, 'QUALITY': quality,
                         'DATE-OBS': '2026-08-12T18:00:00'})
    fits.HDUList([fits.PrimaryHDU(), image]).writeto(path, checksum=True, overwrite=True)
    return path


@pytest.mark.parametrize('compressed', [False, True])
def test_small_valid_images_are_accepted(tmp_path, compressed):
    path = write_aia(tmp_path / 'aia94.fits', compressed=compressed)
    assert path.stat().st_size < 1_000_000
    info = downloader.validate_aia_fits(path, 94)
    assert info['shape'] == (32, 32)
    assert info['size_bytes'] == path.stat().st_size
    assert info['quality'] == 0
    assert info['compression'] == ('RICE_1' if compressed else 'none')


def test_quality_flags_do_not_imply_file_corruption(tmp_path):
    path = write_aia(tmp_path / 'aia94.fits', compressed=True, quality=1073741824)
    assert downloader.validate_aia_fits(path, 94)['quality'] == 1073741824


def test_html_portal_page_is_not_a_successful_fits(tmp_path):
    path = tmp_path / 'aia94.fits'
    path.write_text('<html>Service temporarily unavailable</html>')
    with pytest.raises(ValueError, match='Unusable AIA FITS'):
        downloader.validate_aia_fits(path, 94)


def test_wrong_channel_is_rejected(tmp_path):
    path = write_aia(tmp_path / 'aia94.fits', wavelength=193)
    with pytest.raises(ValueError, match='expected 94 A'):
        downloader.validate_aia_fits(path, 94)


def test_truncated_image_is_rejected(tmp_path):
    path = write_aia(tmp_path / 'aia94.fits', values=np.ones((128, 128)))
    content = path.read_bytes()
    path.write_bytes(content[:len(content) // 2])
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', AstropyUserWarning)
        with pytest.raises(ValueError, match='Unusable AIA FITS'):
            downloader.validate_aia_fits(path, 94)


def test_checksum_damage_is_rejected(tmp_path):
    path = write_aia(tmp_path / 'aia94.fits')
    with fits.open(path) as hdul:
        position = hdul[1].fileinfo()['datLoc']
    content = bytearray(path.read_bytes())
    content[position + 1] ^= 1
    path.write_bytes(content)
    with pytest.raises(ValueError, match='CHECKSUM|DATASUM'):
        downloader.validate_aia_fits(path, 94)


@pytest.mark.parametrize('values', [np.zeros((8, 8)), np.full((8, 8), np.nan)])
def test_image_without_usable_solar_pixels_is_rejected(tmp_path, values):
    path = write_aia(tmp_path / 'aia94.fits', values=values)
    with pytest.raises(ValueError, match='no positive finite'):
        downloader.validate_aia_fits(path, 94)


def test_header_only_file_is_rejected(tmp_path):
    path = tmp_path / 'aia94.fits'
    fits.PrimaryHDU().writeto(path)
    with pytest.raises(ValueError, match='no two-dimensional FITS image'):
        downloader.validate_aia_fits(path, 94)


class DownloadResults(list):
    def __init__(self, paths=(), errors=()):
        super().__init__(paths)
        self.errors = list(errors)


@pytest.mark.parametrize('results', [DownloadResults(), DownloadResults(errors=['HTTP 504'])])
def test_failed_fetch_never_prints_success(monkeypatch, tmp_path, results, capsys):
    monkeypatch.setattr(downloader.Fido, 'search', Mock(return_value=SimpleNamespace(file_num=1)))
    monkeypatch.setattr(downloader.Fido, 'fetch', Mock(return_value=results))
    with pytest.raises(RuntimeError):
        downloader.dlSun(['2026-08-12T18:00'] * 2, wl=94, odir=str(tmp_path))
    assert 'Download successful' not in capsys.readouterr().out


def test_empty_search_never_fetches(monkeypatch, tmp_path):
    monkeypatch.setattr(downloader.Fido, 'search', Mock(return_value=SimpleNamespace(file_num=0)))
    fetch = Mock()
    monkeypatch.setattr(downloader.Fido, 'fetch', fetch)
    with pytest.raises(ValueError, match='No aia 94A observations'):
        downloader.dlSun(['2026-08-12T18:00'] * 2, wl=94, odir=str(tmp_path))
    fetch.assert_not_called()


def test_invalid_cache_can_be_replaced_explicitly(monkeypatch, tmp_path, capsys):
    path = tmp_path / 'aia94.fits'
    path.write_text('<html>Old failed download</html>')
    monkeypatch.setattr(downloader.Fido, 'search', Mock(return_value=SimpleNamespace(file_num=1)))

    def fetch(result, **kwargs):
        if kwargs['overwrite']:
            write_aia(path)
        return DownloadResults([str(path)])

    monkeypatch.setattr(downloader.Fido, 'fetch', fetch)
    arguments = dict(tlim=['2026-08-12T18:00'] * 2, wl=94, odir=str(tmp_path))
    with pytest.raises(ValueError, match='--overwrite'):
        downloader.dlSun(**arguments)
    assert 'Download successful' not in capsys.readouterr().out
    downloader.dlSun(**arguments, overwrite=True)
    output = capsys.readouterr().out
    assert 'Validated AIA 94A' in output
    assert '32x32' in output
    assert 'Download successful' in output
