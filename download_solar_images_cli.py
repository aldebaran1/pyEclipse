#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Feb  7 14:21:05 2019

@author: Sebastijan Mrak <sebastijan.mrak@jhuapl.edu>
(c) [2026] The Johns Hopkins University Applied Physics Laboratory LLC
"""

from sunpy.net import Fido, attrs as a
import astropy.units as u
from astropy.io import fits
from numpy import ndarray, array
from typing import Union
import numpy as np
import os
import re
from argparse import ArgumentParser
from subprocess import run
from pathlib import Path
from shutil import copyfileobj, which
from tempfile import NamedTemporaryFile
from urllib.error import HTTPError
from urllib.parse import quote, urlencode
from urllib.request import urlopen
from xml.etree import ElementTree
from dateutil import parser
from datetime import datetime, timedelta

import ssl
ssl._create_default_https_context = ssl._create_unverified_context


def list_s3_keys(bucket, prefix):
    """Yield public S3 object keys using unsigned, paginated HTTPS requests."""
    continuation = None
    context = ssl.create_default_context()
    while True:
        params = {'list-type': '2', 'prefix': prefix, 'max-keys': '1000'}
        if continuation:
            params['continuation-token'] = continuation
        url = f'https://{bucket}.s3.amazonaws.com/?{urlencode(params)}'
        with urlopen(url, timeout=60, context=context) as response:
            page = ElementTree.parse(response).getroot()
        for key in page.findall('{*}Contents/{*}Key'):
            if key.text:
                yield key.text
        if page.findtext('{*}IsTruncated', 'false').strip().lower() != 'true':
            return
        token = page.findtext('{*}NextContinuationToken')
        if not token or token == continuation:
            raise ValueError(f'Invalid S3 pagination token for {bucket}/{prefix}')
        continuation = token


def download_s3_file(bucket, key, destination):
    """Stream a public S3 object to disk, replacing the destination only on success."""
    destination = Path(destination)
    url = f'https://{bucket}.s3.amazonaws.com/{quote(key, safe="/")}'
    partial = None
    try:
        with urlopen(url, timeout=60, context=ssl.create_default_context()) as response:
            content_type = response.headers.get('Content-Type', '').split(';')[0].lower()
            if content_type in ('text/html', 'text/xml', 'application/xml'):
                raise ValueError(f'S3 returned {content_type}, not a FITS image: {url}')
            expected_size = response.headers.get('Content-Length')
            with NamedTemporaryFile(dir=destination.parent, prefix=f'.{destination.name}.',
                                    suffix='.part', delete=False) as output:
                partial = Path(output.name)
                copyfileobj(response, output, length=1024 * 1024)
        if expected_size is not None and partial.stat().st_size != int(expected_size):
            raise OSError(f'Incomplete S3 download: {key}')
        partial.replace(destination)
    finally:
        if partial is not None:
            partial.unlink(missing_ok=True)
    return destination


def validate_aia_fits(filename, wavelength):
    """Validate stored checksums and decoded AIA pixels, without a file-size cutoff."""
    path = Path(filename)
    try:
        # CompImageHDU checksum methods can operate on decoded image arrays;
        # validate checksums against the actual stored compressed binary table.
        with fits.open(path, memmap=False, disable_image_compression=True) as stored:
            stored.verify('exception')
            for hdu in stored:
                if 'CHECKSUM' in hdu.header and hdu.verify_checksum() != 1:
                    raise ValueError('FITS CHECKSUM verification failed')
                if 'DATASUM' in hdu.header and hdu.verify_datasum() != 1:
                    raise ValueError('FITS DATASUM verification failed')
        with fits.open(path, memmap=False) as hdul:
            image = next((hdu for hdu in hdul
                          if isinstance(hdu, (fits.PrimaryHDU, fits.ImageHDU, fits.CompImageHDU))
                          and hdu.data is not None and hdu.data.ndim == 2), None)
            if image is None:
                raise ValueError('no two-dimensional FITS image found')
            actual = image.header.get('WAVELNTH')
            if actual is None or float(actual) != float(wavelength):
                raise ValueError(f'expected {wavelength} A, found WAVELNTH={actual}')
            if not np.any(np.isfinite(image.data) & (image.data > 0)):
                raise ValueError('image contains no positive finite solar-image pixels')
            return {'shape': image.data.shape, 'size_bytes': path.stat().st_size,
                    'compression': getattr(image, 'compression_type', 'none'),
                    'quality': image.header.get('QUALITY')}
    except (OSError, ValueError, EOFError, TypeError, IndexError, fits.verify.VerifyError) as error:
        raise ValueError(f'Unusable AIA FITS {path}: {error}. '
                         'Use --overwrite to replace an invalid cached download.') from error


def dlSun(tlim: Union[str, list, ndarray] = [],
          instrument: str = 'aia',
          wl: int = 193,
          odir: str = '',
          first: bool = False,
          jsoc_email: str = '',
          overwrite: bool = False):
    
    if 'suvi' in instrument:
        satellite = instrument[4:]
        sn = int(satellite) if satellite else None
        instrument = 'suvi'
    
    if len(tlim) == 1:
        if instrument in ('aia', 'suvi'):
            tlim_dt = [parser.parse(tlim[0]), parser.parse(tlim[0])+timedelta(minutes=1)]
        else:
            tlim_dt = [parser.parse(tlim[0])-timedelta(hours=parser.parse(tlim[0]).hour), parser.parse(tlim[0])+timedelta(hours=24-parser.parse(tlim[0]).hour)]
        
        first = True
    else:
        tlim_dt = [parser.parse(tlim[0]), parser.parse(tlim[1])]
        
    tlim = array([tlim_dt[0].strftime('%Y/%m/%d %H:%M'), tlim_dt[1].strftime('%Y/%m/%d %H:%M')])
    tlim = array(tlim) if isinstance(tlim, list) else tlim
    assert tlim.shape[0] == 2, 'tlim must have length of 2 (start, stop) (yyyy/mm/dd hh:mm)'
    
    if odir == "":
        odir = os.path.join('C:\\Users\\smrak\\Google Drive\\BU\\Projects\\Eclipse-Nsf\\data\\', instrument, "")
    os.makedirs(odir, exist_ok=True)
    
    attrs_time = a.Time(tlim[0], tlim[1])
    
    
    if instrument == 'suvi':
        channels = {94: 'Fe093', 131: 'Fe131', 171: 'Fe171', 195: 'Fe195',
                    284: 'Fe284', 304: 'He303'}
        if wl not in channels:
            raise ValueError(f'Unsupported SUVI wavelength: {wl}A')
        satellites = [sn] if sn is not None else [16, 17, 18, 19]
        prefix = f'SUVI-L1b-{channels[wl]}/{tlim_dt[0]:%Y/%j}/'
        aws_cli = which('aws')
        matches = []
        for satellite_number in satellites:
            bucket = f'noaa-goes{satellite_number}'
            if aws_cli:
                listing = run([aws_cli, 's3', 'ls', '--recursive', '--no-sign-request',
                               f's3://{bucket}/{prefix}'], capture_output=True, text=True)
                if listing.returncode != 0:
                    continue
                keys = (line.split(maxsplit=3)[-1] for line in listing.stdout.splitlines()
                        if line.strip())
            else:
                keys = list_s3_keys(bucket, prefix)
            try:
                for filename in keys:
                    timestamp = re.search(r'_s(\d{13})\d*_', filename)
                    if filename.endswith('.fits') and timestamp:
                        start = datetime.strptime(timestamp.group(1), '%Y%j%H%M%S')
                        matches.append((start, satellite_number, filename))
            except HTTPError as error:
                if error.code not in (403, 404) or sn is not None:
                    raise
        if not matches:
            source = f'GOES{sn}' if sn is not None else 'GOES16-GOES19'
            raise ValueError(f'No {source} SUVI {wl}A image found near {tlim_dt[0]}')
        start, satellite_number, _ = min(matches, key=lambda match: abs(match[0] - tlim_dt[0]))
        files = sorted(match for match in matches
                       if match[1] == satellite_number and match[0] >= start)[:10]
        if len(files) < 10:
            raise ValueError(f'Only found {len(files)} consecutive GOES{satellite_number} SUVI {wl}A images')
        source = f'GOES{satellite_number}'
        backend = 'AWS CLI' if aws_cli else 'Python HTTPS'
        print(f'Downloading 10 {source} SUVI {wl}A images to {odir} using {backend}:')
        for _, _, filename in files:
            if not overwrite and os.path.isfile(os.path.join(odir, os.path.basename(filename))):
                continue
            if aws_cli:
                run([aws_cli, 's3', 'cp', '--no-sign-request',
                     f's3://noaa-goes{satellite_number}/{filename}', odir], check=True)
            else:
                download_s3_file(f'noaa-goes{satellite_number}', filename,
                                 Path(odir) / os.path.basename(filename))
        print(f'Download successful: 10 {source} SUVI {wl}A images available in {odir}')
    else:
        if instrument == 'aia' and jsoc_email:
            if wl == 4500:
                series = 'aia.lev1_vis_1h'
            elif wl in (1600, 1700):
                series = 'aia.lev1_uv_24s'
            else:
                series = 'aia.lev1_euv_12s'
            result = Fido.search(attrs_time,
                                 a.jsoc.Series(series),
                                 a.jsoc.Segment('image'),
                                 a.Wavelength(wl * u.angstrom),
                                 a.jsoc.Notify(jsoc_email))
        else:
            result = Fido.search(attrs_time,
                                 a.Instrument(instrument),
                                 a.Wavelength(wl * u.angstrom))

    
        if result.file_num == 0:
            raise ValueError(f'No {instrument} {wl}A observations found for the requested time')
        if first:
            print ('Downloading to {}:'.format(odir))
            downloaded = Fido.fetch(result[0,0], path=odir, overwrite=overwrite)
        else:
            print ('Downloading {} elements.... to {}:'.format(result.file_num, odir))
            downloaded = Fido.fetch(result, path=odir, overwrite=overwrite)
        errors = getattr(downloaded, 'errors', [])
        if errors:
            raise RuntimeError(f'{len(errors)} solar-image download(s) failed: {errors[0]}')
        if not downloaded:
            raise RuntimeError('No solar-image files were downloaded')
        if instrument.lower() == 'aia':
            for filename in downloaded:
                info = validate_aia_fits(filename, wl)
                height, width = info['shape']
                print(f'Validated AIA {wl}A: {filename} | {width}x{height} | '
                      f'{info["size_bytes"] / 1e6:.2f} MB | compression={info["compression"]}')
                if info['quality'] not in (None, 0):
                    print(f'Observation quality flags: QUALITY={info["quality"]}; '
                          'structurally valid FITS, but inspect data quality before scientific use.')
        print(f'Download successful: {len(downloaded)} {instrument.upper()} {wl}A file(s) in {odir}')


def main():
    p = ArgumentParser()
    p.add_argument('startend', help='start/end times UTC e.g. "yyyy-mm-ddThh:mm"', nargs='+')
    p.add_argument('-o', '--odir', help='directory to write downloaded FITS to', default='')
    p.add_argument('-i', '--instrument', help='aia, eit, or suvi (optional GOES number), default is SDO-AIA', default='aia')
    p.add_argument('-w', '--wl', help='Choose the wavelength. Default is 193A for the SDO', default = 193)
    p.add_argument('--jsoc-email', help='registered JSOC email; use direct JSOC export for AIA downloads', default='')
    p.add_argument('--first', help="download only the first image from the result list!", action='store_true')
    p.add_argument('--overwrite', help='replace existing cached files', action='store_true')
    
    P = p.parse_args()
    
    dlSun(tlim = P.startend, instrument = P.instrument, wl=int(P.wl), odir = P.odir,
          first = P.first, jsoc_email = P.jsoc_email, overwrite=P.overwrite)


if __name__ == '__main__':
    main()

