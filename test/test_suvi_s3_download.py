"""Offline regression tests for AWS CLI and native public-S3 SUVI downloads."""

from datetime import datetime, timedelta
from html import escape
from io import BytesIO
from pathlib import Path
import ssl
from types import SimpleNamespace
from unittest.mock import Mock
from urllib.error import HTTPError
from urllib.parse import parse_qs, unquote, urlsplit

import pytest
from astropy.io import fits
import numpy as np

import download_solar_images_cli as downloader


def response(body, **headers):
    stream = BytesIO(body)
    stream.headers = headers
    return stream


def listing_page(keys, truncated=False, token=None):
    contents = ''.join(f'<Contents><Key>{escape(key)}</Key></Contents>' for key in keys)
    next_token = (f'<NextContinuationToken>{escape(token)}</NextContinuationToken>'
                  if token is not None else '')
    return (f'<ListBucketResult xmlns="http://s3.amazonaws.com/doc/2006-03-01/">'
            f'{contents}<IsTruncated>{str(truncated).lower()}</IsTruncated>'
            f'{next_token}</ListBucketResult>').encode()


def object_keys(satellite=16, start=datetime(2024, 4, 8, 17, 59), count=12):
    return [f'SUVI-L1b-He303/2024/099/18/OR_SUVI-L1b-He303_G{satellite}_s'
            f'{start + timedelta(minutes=index):%Y%j%H%M%S}0_image.fits'
            for index in range(count)]


def test_native_listing_pagination_and_verified_https(monkeypatch):
    token = 'page +/=2&next'
    pages = iter([listing_page(['first.fits'], True, token),
                  listing_page(['folder/second & third.fits'])])
    calls = []

    def open_url(url, **kwargs):
        calls.append(url)
        assert kwargs['timeout'] == 60
        assert kwargs['context'].verify_mode == ssl.CERT_REQUIRED
        assert kwargs['context'].check_hostname
        return response(next(pages))

    monkeypatch.setattr(downloader, 'urlopen', open_url)
    assert list(downloader.list_s3_keys('noaa-goes16', 'channel/day/')) == [
        'first.fits', 'folder/second & third.fits',
    ]
    query = parse_qs(urlsplit(calls[0]).query)
    assert query == {'list-type': ['2'], 'prefix': ['channel/day/'], 'max-keys': ['1000']}
    assert parse_qs(urlsplit(calls[1]).query)['continuation-token'] == [token]


@pytest.mark.parametrize('pages', [
    [listing_page([], True)],
    [listing_page([], True, 'repeat'), listing_page([], True, 'repeat')],
])
def test_invalid_pagination_fails_instead_of_looping(monkeypatch, pages):
    pages = iter(pages)
    monkeypatch.setattr(downloader, 'urlopen', lambda *a, **k: response(next(pages)))
    with pytest.raises(ValueError, match='pagination token'):
        list(downloader.list_s3_keys('noaa-goes16', 'prefix/'))


def test_native_download_streams_and_replaces_atomically(monkeypatch, tmp_path):
    payload = b'FITS test bytes' * 100
    destination = tmp_path / 'image.fits'
    destination.write_bytes(b'previous contents')
    urls = []

    def open_url(url, **kwargs):
        urls.append(url)
        assert destination.read_bytes() == b'previous contents'
        assert kwargs['context'].verify_mode == ssl.CERT_REQUIRED
        return response(payload, **{'Content-Length': str(len(payload)),
                                    'Content-Type': 'application/octet-stream'})

    monkeypatch.setattr(downloader, 'urlopen', open_url)
    result = downloader.download_s3_file('noaa-goes16', 'folder/image +name.fits', destination)
    assert result == destination
    assert destination.read_bytes() == payload
    assert unquote(urlsplit(urls[0]).path) == '/folder/image +name.fits'
    assert list(tmp_path.iterdir()) == [destination]


@pytest.mark.parametrize('failure', ['interrupted', 'short', 'html'])
def test_failed_download_keeps_cache_and_removes_partial(monkeypatch, tmp_path, failure):
    class InterruptedResponse(BytesIO):
        def read(self, size=-1):
            if self.tell():
                raise OSError('connection lost')
            return super().read(4)

    destination = tmp_path / 'image.fits'
    destination.write_bytes(b'valid cached data')
    if failure == 'interrupted':
        stream = InterruptedResponse(b'partial contents')
        stream.headers = {}
    elif failure == 'short':
        stream = response(b'short', **{'Content-Length': '100'})
    else:
        stream = response(b'<html>error</html>', **{'Content-Type': 'text/html; charset=utf-8'})
    monkeypatch.setattr(downloader, 'urlopen', lambda *a, **k: stream)
    with pytest.raises((OSError, ValueError)):
        downloader.download_s3_file('noaa-goes16', 'image.fits', destination)
    assert destination.read_bytes() == b'valid cached data'
    assert list(tmp_path.iterdir()) == [destination]


@pytest.mark.parametrize('backend', ['aws', 'native'])
@pytest.mark.parametrize('overwrite', [False, True])
def test_backend_selection_ten_images_and_cache(monkeypatch, tmp_path, backend, overwrite, capsys):
    keys = object_keys()
    expected = keys[1:11]
    (tmp_path / Path(expected[0]).name).write_bytes(b'cached image')
    monkeypatch.setattr(downloader, 'which', lambda name: '/tools/aws' if backend == 'aws' else None)
    listing = Mock(return_value=iter(reversed(keys + ['readme.txt'])))
    native_download = Mock()
    monkeypatch.setattr(downloader, 'list_s3_keys', listing)
    monkeypatch.setattr(downloader, 'download_s3_file', native_download)
    copies = []

    def run(command, **kwargs):
        assert command[0] == '/tools/aws'
        assert '--no-sign-request' in command
        if command[2] == 'ls':
            text = '\n'.join(f'2024-04-08 18:00:00 123 {key}' for key in reversed(keys))
            return SimpleNamespace(returncode=0, stdout=text)
        assert kwargs['check']
        copies.append(command[-2])

    run_mock = Mock(side_effect=run)
    monkeypatch.setattr(downloader, 'run', run_mock)
    downloader.dlSun(['2024-04-08T18:00'], instrument='suvi16', wl=304,
                     odir=str(tmp_path), overwrite=overwrite)
    required = expected if overwrite else expected[1:]
    if backend == 'aws':
        listing.assert_not_called()
        native_download.assert_not_called()
        assert copies == [f's3://noaa-goes16/{key}' for key in required]
        assert 'AWS CLI' in capsys.readouterr().out
    else:
        run_mock.assert_not_called()
        listing.assert_called_once_with('noaa-goes16', 'SUVI-L1b-He303/2024/099/')
        assert [call.args for call in native_download.call_args_list] == [
            ('noaa-goes16', key, tmp_path / Path(key).name) for key in required
        ]
        assert 'Python HTTPS' in capsys.readouterr().out


def test_native_auto_selects_satellite_and_skips_unavailable_bucket(monkeypatch, tmp_path):
    monkeypatch.setattr(downloader, 'which', lambda name: None)
    monkeypatch.setattr(downloader, 'run', Mock(side_effect=AssertionError('AWS must not run')))
    searched = []

    def keys(bucket, prefix):
        searched.append(bucket)
        if bucket == 'noaa-goes17':
            raise HTTPError('https://example.invalid', 403, 'Unavailable', None, None)
        if bucket == 'noaa-goes16':
            yield from object_keys(start=datetime(2024, 4, 8, 17, 40))
        elif bucket == 'noaa-goes18':
            yield from object_keys(satellite=18, start=datetime(2024, 4, 8, 18), count=10)

    monkeypatch.setattr(downloader, 'list_s3_keys', keys)
    download = Mock()
    monkeypatch.setattr(downloader, 'download_s3_file', download)
    downloader.dlSun(['2024-04-08T18:00'], instrument='suvi', wl=304, odir=str(tmp_path))
    assert searched == ['noaa-goes16', 'noaa-goes17', 'noaa-goes18', 'noaa-goes19']
    assert download.call_count == 10
    assert all(call.args[0] == 'noaa-goes18' for call in download.call_args_list)


def test_native_requires_ten_consecutive_images(monkeypatch, tmp_path):
    monkeypatch.setattr(downloader, 'which', lambda name: None)
    monkeypatch.setattr(downloader, 'list_s3_keys', lambda *a: iter(object_keys(count=3)))
    download = Mock()
    monkeypatch.setattr(downloader, 'download_s3_file', download)
    with pytest.raises(ValueError, match='Only found 2 consecutive'):
        downloader.dlSun(['2024-04-08T18:00'], instrument='suvi16', wl=304, odir=str(tmp_path))
    download.assert_not_called()


@pytest.mark.parametrize('wavelength,series', [
    (193, 'aia.lev1_euv_12s'), (1600, 'aia.lev1_uv_24s'), (4500, 'aia.lev1_vis_1h'),
])
def test_aia_jsoc_unaffected(monkeypatch, tmp_path, wavelength, series):
    path = tmp_path / 'aia.fits'
    image = fits.ImageHDU(np.ones((8, 8)))
    image.header['WAVELNTH'] = wavelength
    fits.HDUList([fits.PrimaryHDU(), image]).writeto(path)
    search = Mock(return_value=SimpleNamespace(file_num=1))
    fetch = Mock(return_value=[str(path)])
    monkeypatch.setattr(downloader.Fido, 'search', search)
    monkeypatch.setattr(downloader.Fido, 'fetch', fetch)
    detect_aws = Mock(side_effect=AssertionError('AIA does not use AWS'))
    monkeypatch.setattr(downloader, 'which', detect_aws)
    downloader.dlSun(['2024-04-08T18:00'] * 2, instrument='aia', wl=wavelength,
                     odir=str(tmp_path), jsoc_email='registered@example.com')
    assert next(attr.value for attr in search.call_args.args
                if isinstance(attr, downloader.a.jsoc.Series)) == series
    fetch.assert_called_once()
    detect_aws.assert_not_called()
