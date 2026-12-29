# -*- coding: utf-8 -*-
"""
Created on Fri Apr 23 14:00:33 2021

@author: Sebastijan Mrak <sebastijan.mrak@jhuapl.edu>
(c) [2026] The Johns Hopkins University Applied Physics Laboratory LLC
"""

import os
import xarray, datetime
from importlib.resources import files
import numpy as np
from eclipse import utils, eio
from dateutil import parser
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from argparse import ArgumentParser

def main(startend=None, glon=None, glat=None, alt_km=100, odir=None,
         wll=None, dt=10, aiafolder=None, tsdo=None, srad=1.0,save=1, plot=0,
         instrument='aia', sn=None, suvi_percentile=10,
         ):
    """
    dt is the sampling interval in seconds.
    glon and glat are the observer longitude and latitude in degrees.
    alt_km is altitude in kilometers.
    """
    os.makedirs(odir, exist_ok=True)
    
    instrument = instrument.upper()
    assert instrument in ('AIA', 'EIT', 'SUVI')
    
    if wll is None:
        wll = ['geo']
    elif isinstance(wll, (str, int)):
        wll = [wll]
    wll = [str(wl).lower() for wl in wll]
    if any(wl != 'geo' for wl in wll):
        if aiafolder is None:
            import yaml
            cfg_path = files('fism').joinpath('cfg', 'fism_for_eclipse.yml')
            with cfg_path.open('r', encoding='utf-8') as stream:
                config = yaml.safe_load(stream) or {}
            aiafolder = config.get('defaults', {}).get('sdofolder')
        if not aiafolder:
            raise ValueError('Image mode requires --imdir or configured defaults.sdofolder')
        aiafolder = os.path.expanduser(os.fspath(aiafolder))
        if not os.path.exists(aiafolder):
            raise FileNotFoundError(f'Solar image path does not exist: {aiafolder}')
    
    if tsdo is None:
        tsdo = startend[0]
    assert isinstance(parser.parse(tsdo), datetime.datetime), "Time format wrong"
    
    tlim = [parser.parse(startend[0]), parser.parse(startend[1])]
    ghgt = alt_km * 1000
    save_fn = os.path.join(odir, 
                           '{}lat_{}lon_{}_{}.nc'.format(glat,glon,
                                tlim[0].strftime("%Y%m%d%H%M%S"), 
                                tlim[1].strftime("%Y%m%d%H%M%S")), 
                           )
    
    if plot:
        plt.figure()
    
    D = {}
    metadata = {}
    for wl in wll:
        if wl == 'geo':
            times, of = utils.eof_time(tlim[0], tlim[1], glon, glat, ghgt, dm=0, ds=dt, srad_fact=srad)
            metadata['geo'] = {'instrument': 'GEO', 'sunradii': srad}
        else:
            wl = int(wl)
            SDO = eio.load(folder=aiafolder, wl=wl, time=parser.parse(tsdo), instrument=instrument, sn=sn,
                           bottom_percentile=suvi_percentile)
            times, of = utils.eof_time_sdo(SDO=SDO, t0=tlim[0], t1=tlim[1], glon=glon, glat=glat, ghgt=ghgt, wl=wl, dm=0, ds=dt)
            metadata[str(wl)] = {'instrument': instrument, 'time_image': SDO.time.isoformat()}
            metadata[str(wl)].update({key: value for key, value in SDO.attrs.items()
                                     if key.startswith('suvi_')})
    
        if plot:
            if wl == 'geo':
                plt.plot(times, of, label = f'{wl} - {srad}')
            else:
                plt.plot(times, of, label = wl)
            
        D[str(wl)] = ('time', np.atleast_1d(of))
        
    
    if plot:
        plt.grid(axis='y')
        plt.legend()
        ax = plt.gca()
        ax.xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'))
        plt.show()
    if save:
        X = xarray.Dataset(D, coords={'time': times})
        for name, attrs in metadata.items():
            X[name].attrs.update(attrs, units='1', description='Remaining irradiance fraction (EOF)')
        X['glon'] = glon
        X['glat'] = glat
        X['alt_km'] = alt_km
        X.to_netcdf(save_fn)
        
        X.close()


if __name__ == '__main__':
    p = ArgumentParser()
    p.add_argument('startend', help='start and end times UTC e.g. "yyyy-mm-ddThh:mm"', nargs=2)
    p.add_argument('glon', help='Geodetic longitude', type=float)
    p.add_argument('glat', help='Geodetic latitude', type=float)
    p.add_argument('odir', help='directory to write netcdf file', type=str)
    p.add_argument('--altkm', help='Altitude in km. Defult=0', default = 0, type=int)
    p.add_argument('--tres', help='Time resolution in seconds. Default=60sec', default=60, type=int)
    p.add_argument('--imtime', '--tsdo', dest='imtime', help='Time for the solar image', default=None)
    p.add_argument('--imdir', '--sdodir', dest='imdir', help='Solar FITS directory or file', default=None)
    p.add_argument('--instrument', help='Instrument, AIA,EIT, or SUVI. Default=AIA', default='AIA')
    p.add_argument('--sn', help='Optional GOES satellite number for SUVI selection', type=int, default=None)
    p.add_argument('--suvi-percentile', type=float, default=10,
                   help='SUVI positive-pixel percentile cutoff after filtering (default: 10)')
    p.add_argument('-w', '--wl', help='Space-separated wavelengths, or "geo" for geometric eclipse. Geo is default', type=str, default=['geo'], nargs='+')
    p.add_argument('--plot', help='Plot the lines?', action='store_true')
    p.add_argument('--save', help='Do not save the result', action='store_false')
    p.add_argument('--srad', help='Altitude in km. Defult=0', default = 1.0, type=float)
    P = p.parse_args()
    
    main(startend=P.startend, glon=P.glon, glat=P.glat, alt_km=P.altkm, odir=P.odir,
         wll=P.wl, dt=P.tres, aiafolder=P.imdir, tsdo=P.imtime, srad=P.srad,
         save=P.save, plot=P.plot,instrument=P.instrument, sn=P.sn,
         suvi_percentile=P.suvi_percentile
         )
