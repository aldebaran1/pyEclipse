#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Apr 21 13:01:16 2021

@author: Sebastijan Mrak <sebastijan.mrak@jhuapl.edu>
(c) [2026] The Johns Hopkins University Applied Physics Laboratory LLC
"""

from argparse import ArgumentParser
import concurrent.futures
from datetime import datetime
import os
from pathlib import Path
from typing import Union

from dateutil import parser
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1 import make_axes_locatable
import numpy as np
import xarray
import yaml

from eclipse import eio, utils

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


def _latalt_img_chunk(args):
    T, glon, glats, ghgts, use_eta = args
    results = np.empty(glats.size, dtype=np.float64)
    cs = _WORKER_ROW_CUMSUM
    total = _WORKER_TOTAL
    x0_val = _WORKER_X0
    y0_val = _WORKER_Y0
    imres = _WORKER_IMRES
    pixscale = _WORKER_RAD2PIX
    for i in range(glats.size):
        lat = float(glats[i])
        alt_m = float(ghgts[i])
        sun, moon = utils.objects(T, glon, lat, alt_m)
        sazm, selv = sun.az, sun.alt
        mazm, melv = moon.az, moon.alt
        if sazm > np.pi:
            sazm -= 2 * np.pi
        if mazm > np.pi:
            mazm -= 2 * np.pi
        horizon = (-np.arccos(utils.RE / (utils.RE + alt_m / 1e3)) - selv - sun.radius)
        if horizon * pixscale >= (imres / 2 - imres):
            h_cutoff = max(0, min(imres, int(np.ceil(y0_val + horizon * pixscale))))
        else:
            h_cutoff = 0
        visible_flux = float(np.sum(cs[h_cutoff:, -1]))
        sep = utils.separation(sazm, selv, mazm, melv)
        r = np.round(moon.radius, 8) * pixscale
        if (sep * pixscale) < (imres + r):
            eta = utils.parallactic_angle(sazm, sun.dec, selv, lat) if use_eta else 0.0
            azm = utils.azimuth(sazm, selv, mazm, melv)
            mx0, my0 = utils.rotate(sep, azm - eta, 0.0, 0.0)
            mx = mx0 * pixscale + x0_val
            my = my0 * pixscale + y0_val
            r2 = r * r
            y_min = max(h_cutoff, int(np.floor(my - r)))
            y_max = min(imres, int(np.ceil(my + r)) + 1)
            if y_min < y_max:
                ys = np.arange(y_min, y_max)
                rem = r2 - (ys - my) ** 2
                valid = rem > 0
                if np.any(valid):
                    ys = ys[valid]
                    dx = np.sqrt(rem[valid])
                    x_starts = np.maximum(0, np.floor(mx - dx).astype(np.intp) + 1)
                    x_ends = np.minimum(imres, np.ceil(mx + dx).astype(np.intp))
                    keep = x_ends > x_starts
                    visible_flux -= float(np.sum(cs[ys[keep], x_ends[keep]] - cs[ys[keep], x_starts[keep]]))
        results[i] = visible_flux / total
    return results


def _latalt_geo_chunk(args):
    T, glon, glats, ghgts, srad_fact = args
    results = np.empty(glats.size, dtype=np.float64)
    for i in range(glats.size):
        results[i] = utils.mask_geo_ephem(
            T=T, glon=glon, glat=float(glats[i]), ghgt=float(ghgts[i]), srad_fact=srad_fact
        )
    return results


def plot_latalt(glat: np.ndarray, alt_km: np.ndarray, of: np.ndarray,
                T: datetime, glon: float, wl='193',
                save_fn: Union[str, Path] = None, show: bool = False):
    """Plot a latitude-altitude EOF cut and optionally save it to ``save_fn``."""
    fig, ax = plt.subplots(figsize=[8, 5])
    mode_label = 'Geometric' if str(wl).lower() == 'geo' else f'{wl} A'
    ax.set_title(f'Time: {T}, glon: {glon} ({mode_label})')

    im = ax.pcolormesh(glat, alt_km, of.T, cmap='nipy_spectral', vmin=0.0, vmax=1.0, shading='gouraud')
    if np.nanmin(of) < 0.999:
        levels = np.linspace(max(0.05, float(np.nanmin(of))), 0.99, 25)
        if np.all(np.diff(levels) > 0):
            ax.contour(glat, alt_km, of.T, levels=levels, colors='w', linewidths=0.5)

    ax.set_ylabel('Altitude [km]')
    ax.set_xlabel('Geographic latitude [deg]')

    divider = make_axes_locatable(ax)
    cax = divider.append_axes('right', size='5%', pad=0.05)
    cbar = fig.colorbar(mappable=im, cax=cax)
    cbar.set_label('EOF')
    fig.tight_layout()

    if save_fn is not None:
        save_path = Path(save_fn)
        save_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(save_path, dpi=200)
    if show:
        plt.show()
    plt.close(fig)


def main(startend, glon, odir, tsdo=None, glatlim=[-90, 90], altlim=[0, 400],
         dlat=1.0, dalt=20.0, wl='193', dt=15, j=1, aiafolder=None,
         instrument='aia', parallactic_angle=True, sn=None, srad_fact=1.0,
         plot=False, save=True):
    """
    Compute 2-D latitude/altitude eclipse occultation factor cuts along a fixed longitude.

    Supports both solar-image inputs (SDO AIA, GOES SUVI, SOHO EIT, Hinode XRT)
    and geometric uniform-disk approximation (`--wl geo` or `--instrument geo`).
    """
    os.makedirs(odir, exist_ok=True)

    times = utils.get_times(parser.parse(startend[0]), parser.parse(startend[1]), dm=dt)
    glat = np.arange(glatlim[0], glatlim[1] + 1e-9, dlat)
    alt_km = np.arange(altlim[0], altlim[1] + 1e-9, dalt)
    ghgt = alt_km * 1e3
    glat_grid, ghgt_grid = np.meshgrid(glat, ghgt, indexing='ij')

    is_geo = (str(wl).lower() == 'geo') or (instrument is not None and str(instrument).lower() == 'geo')

    SUN = None
    row_cumsum = None
    total_flux = 0.0
    x0 = y0 = rad2pix = 0.0
    imres = 0

    if not is_geo:
        if aiafolder is None:
            cfg_path = os.path.join(os.getcwd(), 'cfg', 'cfg.yaml')
            with open(cfg_path, 'r') as fh:
                stream = yaml.load(fh, Loader=yaml.SafeLoader)
            aiafolder = stream.get('sdofolder')
            if aiafolder is None or not os.path.exists(aiafolder):
                aiafolder = input("Type valid path to the solar image folder:\n")
        assert os.path.exists(aiafolder), "Solar image folder doesn't exist"

        if tsdo is None:
            tsdo = startend[0]
        SUN = eio.load(folder=aiafolder, wl=int(wl), time=parser.parse(tsdo),
                       instrument=instrument, sn=sn)
        x0, y0 = float(SUN.x0), float(SUN.y0)
        rad2pix = float(SUN.pixscale)
        data_key = next(name for name in SUN.data_vars if name.startswith(f'{instrument.upper()}{wl}'))
        image = SUN[data_key].values
        imres = int(image.shape[0])
        total_flux = float(np.nansum(image))
        row_cumsum = np.empty((image.shape[0], image.shape[1] + 1), dtype=np.float64)
        row_cumsum[:, 0] = 0.0
        np.cumsum(np.nan_to_num(image, nan=0.0), axis=1, out=row_cumsum[:, 1:])

    written = []
    for it, T in enumerate(times):
        if is_geo:
            stem = f"{T.strftime('%Y%m%d%H%M%S')}_{glon}lon_geo_{srad_fact}"
        else:
            stem = f"{T.strftime('%Y%m%d%H%M%S')}_{glon}lon_{wl}_{int(parallactic_angle)}"
        save_nc = os.path.join(odir, f"{stem}.nc")
        save_png = os.path.join(odir, f"{stem}.png")
        if save and os.path.exists(save_nc):
            written.append(save_nc)
            continue

        print(f"Processing {T} // {it + 1}/{times.size}")
        tt = datetime.now()
        n_pts = glat_grid.size
        glats_flat = glat_grid.ravel()
        ghgts_flat = ghgt_grid.ravel()
        workers = max(1, min(int(j), n_pts))

        if is_geo:
            if workers == 1:
                of_flat = _latalt_geo_chunk((T, float(glon), glats_flat, ghgts_flat, float(srad_fact)))
            else:
                splits = np.array_split(np.arange(n_pts), workers)
                chunks = [(T, float(glon), glats_flat[s], ghgts_flat[s], float(srad_fact)) for s in splits if s.size > 0]
                with concurrent.futures.ProcessPoolExecutor(max_workers=len(chunks)) as ex:
                    of_flat = np.concatenate(list(ex.map(_latalt_geo_chunk, chunks)))
        else:
            if workers == 1:
                _init_eof_worker(row_cumsum, total_flux, x0, y0, imres, rad2pix)
                of_flat = _latalt_img_chunk((T, float(glon), glats_flat, ghgts_flat, bool(parallactic_angle)))
            else:
                splits = np.array_split(np.arange(n_pts), workers)
                chunks = [(T, float(glon), glats_flat[s], ghgts_flat[s], bool(parallactic_angle)) for s in splits if s.size > 0]
                with concurrent.futures.ProcessPoolExecutor(
                    max_workers=len(chunks),
                    initializer=_init_eof_worker,
                    initargs=(row_cumsum, total_flux, x0, y0, imres, rad2pix),
                ) as ex:
                    of_flat = np.concatenate(list(ex.map(_latalt_img_chunk, chunks)))

        of = of_flat.reshape(glat_grid.shape)
        sza = np.column_stack([
            utils.get_sza(T, glon=np.full(glat.shape, float(glon)), glat=glat, alt_km=float(a))
            for a in alt_km
        ])
        print(f"Total {datetime.now() - tt}")

        if save:
            X = xarray.Dataset(
                {
                    "of": (("glat", "alt_km"), of),
                    "sza": (("glat", "alt_km"), sza),
                },
                {"glat": glat, "alt_km": alt_km},
            )
            X['time'] = T
            X['glon'] = float(glon)
            if is_geo:
                X['srad_fact'] = float(srad_fact)
                X['wl'] = 'geo'
            else:
                X['wl'] = str(wl)
                X['time_image'] = SUN.time
                X['instrument'] = instrument
            X.to_netcdf(save_nc)
            X.close()
            written.append(save_nc)

        if plot:
            plot_latalt(glat, alt_km, of, T=T, glon=glon, wl='geo' if is_geo else wl,
                        save_fn=save_png, show=False)

    return written


if __name__ == '__main__':
    p = ArgumentParser(description='Compute 2-D lat/alt eclipse masks from solar images or geometric disk approximation.')
    p.add_argument('startend', help='start and end times UTC e.g. "yyyy-mm-ddThh:mm"', nargs=2)
    p.add_argument('glon', help='Geographic longitude of the vertical cut [deg]', type=float)
    p.add_argument('odir', help='directory to write output NetCDF masks (and PNGs with --plot)', type=str)
    p.add_argument('--tres', help='Time resolution in minutes. Default=15min', default=15, type=int)
    p.add_argument('--glat', help='start and end GLAT, Default=-90 90', nargs=2, default=[-90, 90], type=float)
    p.add_argument('--dlat', help='GLAT spacing [deg], Default=1', type=float, default=1.0)
    p.add_argument('--altkm', help='start and end altitude [km], Default=0 400', nargs=2, default=[0, 400], type=float)
    p.add_argument('--dalt', help='Altitude spacing [km], Default=20', type=float, default=20.0)
    p.add_argument('--tsdo', '--timg', dest='tsdo', help='Timestamp for the solar image', default=None)
    p.add_argument('--sdodir', '--imdir', dest='sdodir', help='Folder containing solar FITS images (not needed for geo mode)', default=None)
    p.add_argument('-w', '--wl', help='Wavelength in Angstrom (e.g. 193, 304) or "geo" for geometric approximation. Default=193', default='193', type=str)
    p.add_argument('--sn', help='GOES satellite number (optional for SUVI)', default=None, type=int)
    p.add_argument('-i', '--instrument', help='aia, suvi, eit, xrt, or geo. Default=aia', default='aia', type=str)
    p.add_argument('-s', '--sunradii', '--srad', dest='sunradii', help='Solar radii inflation factor for geometric mode (default=1.0)', default=1.0, type=float)
    p.add_argument('-j', '--proc', help='Number of parallel worker processes', default=10, type=int)
    p.add_argument('--eta', help='Turn off parallactic angle?', action='store_false')
    p.add_argument('--plot', help='Save PNG plot(s) alongside NetCDF output', action='store_true')
    p.add_argument('--save', help='Do not save NetCDF output', action='store_false')

    P = p.parse_args()

    main(P.startend, glon=P.glon, odir=P.odir, dt=P.tres, tsdo=P.tsdo,
         glatlim=P.glat, dlat=P.dlat, altlim=P.altkm, dalt=P.dalt,
         wl=P.wl, aiafolder=P.sdodir, j=P.proc, instrument=P.instrument,
         sn=P.sn, parallactic_angle=P.eta, srad_fact=P.sunradii,
         plot=P.plot, save=P.save)
