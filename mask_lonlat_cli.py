# -*- coding: utf-8 -*-
"""
Created on Fri Apr 23 14:00:33 2021

@author: Sebastijan Mrak <sebastijan.mrak@jhuapl.edu>
(c) [2026] The Johns Hopkins University Applied Physics Laboratory LLC
"""

import os
import xarray, yaml
from eclipse import utils, eio
from dateutil import parser
from datetime import datetime
import numpy as np
import concurrent.futures
from argparse import ArgumentParser
from importlib.resources import files
from pathlib import Path

_WORKER_ROW_CUMSUM = None
_WORKER_TOTAL = 0.0
_WORKER_X0 = 0.0
_WORKER_Y0 = 0.0
_WORKER_IMRES = 0
_WORKER_RAD2PIX = 0.0


def _init_eof_worker(row_cumsum, total, x0_val, y0_val, imres_val, rad2pix_val):
    global _WORKER_ROW_CUMSUM, _WORKER_TOTAL, _WORKER_X0, _WORKER_Y0, _WORKER_IMRES, _WORKER_RAD2PIX
    _WORKER_ROW_CUMSUM = row_cumsum
    _WORKER_TOTAL = total
    _WORKER_X0 = x0_val
    _WORKER_Y0 = y0_val
    _WORKER_IMRES = imres_val
    _WORKER_RAD2PIX = rad2pix_val


def _eof_chunk(args):
    seps, azms, etas, mrads = args
    results = np.empty(seps.size, dtype=np.float64)
    cs = _WORKER_ROW_CUMSUM
    total = _WORKER_TOTAL
    x0_val = _WORKER_X0
    y0_val = _WORKER_Y0
    imres_val = _WORKER_IMRES
    pixscale = _WORKER_RAD2PIX
    for i in range(seps.size):
        mx0, my0 = utils.rotate(seps[i], azms[i] - etas[i], 0.0, 0.0)
        mx = mx0 * pixscale + x0_val
        my = my0 * pixscale + y0_val
        r = np.round(mrads[i], 8) * pixscale
        r2 = r * r
        y_min = max(0, int(np.floor(my - r)))
        y_max = min(imres_val, int(np.ceil(my + r)) + 1)
        if y_min >= y_max:
            results[i] = 1.0
            continue
        ys = np.arange(y_min, y_max)
        rem = r2 - (ys - my) ** 2
        valid = rem > 0
        if not np.any(valid):
            results[i] = 1.0
            continue
        ys = ys[valid]
        dx = np.sqrt(rem[valid])
        x_starts = np.maximum(0, np.floor(mx - dx).astype(np.intp) + 1)
        x_ends = np.minimum(imres_val, np.ceil(mx + dx).astype(np.intp))
        keep = x_ends > x_starts
        occulted = np.sum(cs[ys[keep], x_ends[keep]] - cs[ys[keep], x_starts[keep]])
        results[i] = (total - occulted) / total
    return results


def _eof_geo_chunk(args):
    T, glons, glats, ghgt, srad_fact = args
    results = np.empty(glons.size, dtype=np.float64)
    for i in range(glons.size):
        results[i] = utils.mask_geo_ephem(
            T=T, glon=float(glons[i]), glat=float(glats[i]), ghgt=ghgt, srad_fact=srad_fact
        )
    return results


def _eof(sep, azm, eta, mrad, instrument, wl):
    key = next(name for name in SUN.data_vars if name.startswith(f'{instrument.upper()}{wl}'))
    return utils.get_eof_mask_from_angles(SUN[key].values, sep, azm, eta, mrad, x0, y0, imres=imres, pixscale=rad2pix)


def _run_geo(times, odir, glon, glat, glon_grid, glat_grid, alt_km, ghgt, srad_fact, j):
    for it, T in enumerate(times):
        save_fn = os.path.join(
            odir, "{}_{}km_{}_{}.nc".format(T.strftime("%Y%m%d%H%M%S"), int(alt_km), 'geo', srad_fact)
        )
        if not os.path.exists(save_fn):
            print("Processing {} // {}/{}".format(T, it + 1, times.size))
            tt = datetime.now()
            sza = utils.get_sza(T, glon=glon_grid, glat=glat_grid, alt_km=alt_km)
            of = np.full(glon_grid.shape, np.nan, dtype=np.float64)
            of[sza > 90] = 0.0
            ix = np.where(np.isnan(of))
            n_bins = ix[0].size
            if n_bins > 0:
                workers = max(1, min(int(j), n_bins))
                glons = glon_grid[ix]
                glats = glat_grid[ix]
                if workers == 1:
                    of[ix] = _eof_geo_chunk((T, glons, glats, ghgt, srad_fact))
                else:
                    splits = np.array_split(np.arange(n_bins), workers)
                    chunks = [(T, glons[s], glats[s], ghgt, srad_fact) for s in splits if s.size > 0]
                    with concurrent.futures.ProcessPoolExecutor(max_workers=len(chunks)) as ex:
                        chunk_results = list(ex.map(_eof_geo_chunk, chunks))
                    of[ix] = np.concatenate(chunk_results)
            print("Total {}".format(datetime.now() - tt))
            X = xarray.Dataset(
                {
                    "of": (("glat", "glon"), of),
                    "sza": (("glat", "glon"), sza),
                },
                {"glon": glon, "glat": glat},
            )
            X['time'] = T
            X['alt_km'] = alt_km
            X['srad_fact'] = srad_fact
            X.to_netcdf(save_fn)
            X.close()


def main(startend, odir, tsdo=None, glonlim=[-180,180], glatlim=[-90,90], alt_km=0, 
         wl=193, dlon=1, dlat=1, dt=10, j=1,
         aiafolder=None, instrument='aia', parallactic_angle=False, sn=None,
         srad_fact=1.0, config_path=None, suvi_percentile=10
         ):
    """
    Compute 2-D longitude/latitude eclipse occultation factor masks.

    Supports both solar-image inputs (SDO AIA, GOES SUVI, SOHO EIT, Hinode XRT)
    and geometric uniform-disk approximation (`--wl geo` or `--instrument geo`).

    dt = delta_t between t0 and t1 [minutes]
    glonlim, glatlim is a list with [glon_min, glon_max]
    dlon, dlat is a spacing in lon and lat
    alt_km is altitude in kilometers
    """
    
    global SUN, x0, y0, imres, rad2pix
    
    os.makedirs(odir, exist_ok=True)

    times = utils.get_times(parser.parse(startend[0]), parser.parse(startend[1]), dm=dt)
    glon = np.arange(glonlim[0], glonlim[1], dlon)
    glat = np.arange(glatlim[0], glatlim[1], dlat)
    ghgt = alt_km * 1000
    glon_grid, glat_grid = np.meshgrid(glon, glat)

    is_geo = (str(wl).lower() == 'geo') or (instrument is not None and str(instrument).lower() == 'geo')
    if is_geo:
        _run_geo(times, odir, glon, glat, glon_grid, glat_grid, alt_km, ghgt, srad_fact, j)
        return

    if aiafolder is None:
        cfg_path = (Path(config_path).expanduser() if config_path is not None else
                    files('fism').joinpath('cfg', 'fism_for_eclipse.yml'))
        with cfg_path.open('r', encoding='utf-8') as stream:
            config = yaml.safe_load(stream) or {}
        aiafolder = config.get('defaults', {}).get('sdofolder')
        if not aiafolder:
            raise ValueError(f'Solar-image mode requires --imdir or '
                             f'defaults.sdofolder in {cfg_path}. '
                             'For geometric masks, use --wl geo.')
    aiafolder = os.path.expanduser(os.fspath(aiafolder))
    if not os.path.exists(aiafolder):
        raise FileNotFoundError(f'Solar image path does not exist: {aiafolder}')

    if tsdo is None:
        tsdo = startend[0]
    SUN = eio.load(folder=aiafolder, wl=wl, time=parser.parse(tsdo), 
                   instrument=instrument, sn=sn, bottom_percentile=suvi_percentile)
    x0, y0 = SUN.x0, SUN.y0
    
    rad2pix = SUN.pixscale
    data_key = next(name for name in SUN.data_vars if name.startswith(f'{instrument.upper()}{wl}'))
    image = SUN[data_key].values
    imres = int(image.shape[0])
    total_flux = float(np.nansum(image))
    row_cumsum = np.empty((image.shape[0], image.shape[1] + 1), dtype=np.float64)
    row_cumsum[:, 0] = 0.0
    np.cumsum(np.nan_to_num(image, nan=0.0), axis=1, out=row_cumsum[:, 1:])
    critical_distance = imres/2 + imres*1.414
    # print (SUN)
    for it,T in enumerate(times):
        save_fn = os.path.join(odir, "{}_{}km_{}_{}.nc".format(T.strftime("%Y%m%d%H%M%S"), int(alt_km), wl, int(parallactic_angle)))
        if not os.path.exists(save_fn):
            print ("Processing {} // {}/{}".format(T, it+1, times.size))
            tt = datetime.now()
            of = np.nan * np.ones((glat.size, glon.size))
            sza = utils.get_sza(T,glon=glon_grid,glat=glat_grid,alt_km=alt_km)
            sep, azm, mrad = utils.get_angles(T, glon=glon_grid, glat=glat_grid, ghgt=ghgt)
            if parallactic_angle:
                eta = utils.get_parallactic_angle(T, glon=glon_grid, glat=glat_grid, ghgt=ghgt)
            else:
                eta = np.zeros(glon_grid.shape)
            mask = (sep*rad2pix > critical_distance)
            of[mask] = 1.0
            mask = (sza > 90)
            of[mask] = 0.0

            ix = np.where(np.isnan(of))
            print ("Loading for one iteration {}".format(datetime.now()-tt))
            n_bins = ix[0].size
            if n_bins > 0:
                workers = max(1, min(int(j), n_bins))
                seps = sep[ix]
                azms = azm[ix]
                etas = eta[ix]
                mrads = mrad[ix]
                if workers == 1:
                    _init_eof_worker(row_cumsum, total_flux, x0, y0, imres, rad2pix)
                    of[ix] = _eof_chunk((seps, azms, etas, mrads))
                else:
                    splits = np.array_split(np.arange(n_bins), workers)
                    chunks = [(seps[s], azms[s], etas[s], mrads[s]) for s in splits if s.size > 0]
                    with concurrent.futures.ProcessPoolExecutor(
                        max_workers=len(chunks),
                        initializer=_init_eof_worker,
                        initargs=(row_cumsum, total_flux, x0, y0, imres, rad2pix),
                    ) as ex:
                        chunk_results = list(ex.map(_eof_chunk, chunks))
                    of[ix] = np.concatenate(chunk_results)
            print ("Total {}".format(datetime.now()-tt))
            # TO XARRAY
            X = xarray.Dataset(
                {
                    "of": (("glat", "glon"), of),
                    "sza": (("glat", "glon"), sza),
                },
                {"glon": glon, "glat": glat}
            )
            X['time'] = T
            X['alt_km'] = alt_km
            X['wl'] = wl
            X['time_image'] = SUN.time
            X['instrument'] = instrument
            X.to_netcdf(save_fn)
            X.close()

if __name__ == '__main__':
    p = ArgumentParser(description='Compute 2-D lon/lat eclipse masks from solar images or geometric disk approximation.')
    p.add_argument('startend', help='start and end times UTC e.g. "yyyy-mm-ddThh:mm"', nargs=2)
    p.add_argument('odir', help='directory to write output NetCDF masks to', default='')
    p.add_argument('--tres', help='Time resolution in minutes. Default=15min', default=15, type=int)
    p.add_argument('--glon', help='start and end GLON, Default=-180 180', nargs=2, default=[-180, 180], type=float)
    p.add_argument('--glat', help='start and end GLAT, Default=-90 90', nargs=2, default=[-90, 90], type=float)
    p.add_argument('--dlon', help='GLON spacing, Default=1', type=float, default=1)
    p.add_argument('--dlat', help='GLAT spacing, Default=1', type=float, default=1)
    p.add_argument('--imtime', help='Timestamp for the solar image', default=None)
    p.add_argument('--imdir', help='Folder containing solar FITS images (not needed for geo mode)', default=None)
    p.add_argument('-C', '--config', help='YAML with defaults.sdofolder; defaults to the installed fism/cfg/fism_for_eclipse.yml', default=None)
    p.add_argument('-w', '--wl', help='Wavelength in Angstrom (e.g. 193, 304) or "geo" for geometric approximation. Default=193', default='193', type=str)
    p.add_argument('--altkm', help='altitude in km', default=350, type=int)
    p.add_argument('--sn', help='GOES satellite number (optional for SUVI)', default=None, type=int)
    p.add_argument('--suvi-percentile', type=float, default=10,
                   help='SUVI positive-pixel percentile cutoff after filtering (default: 10)')
    p.add_argument('-i', '--instrument', help='aia, suvi, eit, xrt, or geo. Default=aia', default='aia', type=str)
    p.add_argument('-s', '--sunradii', help='Solar radii inflation factor for geometric mode (default=1.0)', default=1.0, type=float)
    p.add_argument('-j', '--proc', help='Number of parallel worker processes', default=10, type=int)
    p.add_argument('--eta', help='Turn off parallactic angle?', action='store_false')
    
    P = p.parse_args()
    
    try:
        main(P.startend, odir=P.odir, dt=P.tres, tsdo=P.imtime,
             glonlim=P.glon, glatlim=P.glat, dlon=P.dlon, dlat=P.dlat,
             wl=P.wl, alt_km=P.altkm, aiafolder=P.imdir, j=P.proc,
             instrument=P.instrument, sn=P.sn, parallactic_angle=P.eta,
             srad_fact=P.sunradii, config_path=P.config,
             suvi_percentile=P.suvi_percentile)
    except (OSError, ValueError) as error:
        p.error(str(error))
