#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Feb  7 14:21:05 2019

@author: Sebastijan Mrak <sebastijan.mrak@jhuapl.edu>
(c) [2026] The Johns Hopkins University Applied Physics Laboratory LLC
"""

from sunpy.net import Fido, attrs as a
#from sunpy.net.vso import attrs as vso_attrs
import astropy.units as u
from numpy import ndarray, array
from typing import Union
#from pathlib import Path
import numpy as np
import os
import re
from argparse import ArgumentParser
from subprocess import call, run
#odir = os.getcwd() + '/aia/'
from dateutil import parser
from datetime import datetime, timedelta

import ssl
ssl._create_default_https_context = ssl._create_unverified_context

def dlSun(tlim: Union[str, list, ndarray] = [],
          instrument: str = 'aia',
          wl: int = 193,
          odir: str = '',
          first: bool = False,
          jsoc_email: str = ''):
    
    if 'suvi' in instrument:
        satellite = instrument[4:]
        sn = int(satellite) if satellite else None
        instrument = 'suvi'
    
    if len(tlim) == 1:
        if instrument in ('aia', 'suvi'):
            tlim_dt = [parser.parse(tlim[0]), parser.parse(tlim[0])+timedelta(hours=1)]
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
    if not os.path.exists(odir):
        call('mkdir "{}"'.format(odir), shell=True)
    
    attrs_time = a.Time(tlim[0], tlim[1])
    
    
    if instrument == 'suvi':
        channels = {94: 'Fe093', 131: 'Fe131', 171: 'Fe171', 195: 'Fe195',
                    284: 'Fe284', 304: 'He303'}
        if wl not in channels:
            raise ValueError(f'Unsupported SUVI wavelength: {wl}A')
        satellites = [sn] if sn is not None else [16, 17, 18, 19]
        prefix = f'SUVI-L1b-{channels[wl]}/{tlim_dt[0]:%Y/%j}/'
        matches = []
        for satellite_number in satellites:
            bucket = f'noaa-goes{satellite_number}'
            listing = run(['aws', 's3', 'ls', '--recursive', '--no-sign-request',
                           f's3://{bucket}/{prefix}'], capture_output=True, text=True)
            if listing.returncode != 0:
                continue
            for line in listing.stdout.splitlines():
                filename = line.split()[-1]
                timestamp = re.search(r'_s(\d{13})\d*_', filename)
                if filename.endswith('.fits') and timestamp:
                    start = datetime.strptime(timestamp.group(1), '%Y%j%H%M%S')
                    matches.append((start, satellite_number, filename))
        if not matches:
            source = f'GOES{sn}' if sn is not None else 'GOES16-GOES19'
            raise ValueError(f'No {source} SUVI {wl}A image found near {tlim_dt[0]}')
        start, satellite_number, _ = min(matches, key=lambda match: abs(match[0] - tlim_dt[0]))
        files = sorted(match for match in matches
                       if match[1] == satellite_number and match[0] >= start)[:10]
        if len(files) < 10:
            raise ValueError(f'Only found {len(files)} consecutive GOES{satellite_number} SUVI {wl}A images')
        source = f'GOES{satellite_number}'
        print(f'Downloading 10 {source} SUVI {wl}A images to {odir}:')
        for _, _, filename in files:
            if os.path.isfile(os.path.join(odir, os.path.basename(filename))):
                continue
            run(['aws', 's3', 'cp', '--no-sign-request',
                 f's3://noaa-goes{satellite_number}/{filename}', odir], check=True)
    else:
        if instrument == 'aia' and jsoc_email:
            result = Fido.search(attrs_time,
                                 a.jsoc.Series('aia.lev1_euv_12s'),
                                 a.jsoc.Segment('image'),
                                 a.Wavelength(wl * u.angstrom),
                                 a.jsoc.Notify(jsoc_email))
        else:
            result = Fido.search(attrs_time,
                                 a.Instrument(instrument),
                                 a.Wavelength(wl * u.angstrom))

    
        if first:
            print ('Downloading to {}:'.format(odir))
            print (result[0,0])
            Fido.fetch(result[0,0], path=odir)
        else:
            print ('Downloading {} elements.... to {}:'.format(result.file_num, odir))
            print (result)
            Fido.fetch(result, path=odir)
        print ('Downloading complete.')


def main():
    p = ArgumentParser()
    p.add_argument('startend', help='start/end times UTC e.g. "yyyy-mm-ddThh:mm"', nargs='+')
    p.add_argument('-o', '--odir', help='directory to write downloaded FITS to', default='')
    p.add_argument('-i', '--instrument', help='aia, eit, or suvi (optional GOES number), default is SDO-AIA', default='aia')
    p.add_argument('-w', '--wl', help='Choose the wavelength. Default is 193A for the SDO', default = 193)
    p.add_argument('--jsoc-email', help='registered JSOC email; use direct JSOC export for AIA downloads', default='')
    p.add_argument('--first', help="download only the first image from the result list!", action='store_true')
    
    P = p.parse_args()
    
    dlSun(tlim = P.startend, instrument = P.instrument, wl=int(P.wl), odir = P.odir,
          first = P.first, jsoc_email = P.jsoc_email)


if __name__ == '__main__':
    main()

#
#tlim = ['2017/08/21 17:00', '2017/08/21 17:01']
#instrument = 'aia'
#wl = 193
#odir = os.path.join(os.getcwd(),'aia', "")
#dlSun(tlim = tlim, instrument=instrument, wl=wl, odir=odir)
