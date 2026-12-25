# -*- coding: utf-8 -*-
"""
Created on Thu Jun  3 12:19:16 2021

@author: Sebastijan Mrak <sebastijan.mrak@jhuapl.edu>
(c) [2026] The Johns Hopkins University Applied Physics Laboratory LLC
"""

from eclipse import utils
from datetime import datetime
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib import dates
import numpy as np

save = 1
OUT_DIR = Path(__file__).resolve().parent.parent / 'test' / 'output' / 'parallactic_angle'
OUT_DIR.mkdir(parents=True, exist_ok=True)

formatter = dates.DateFormatter("%H:%M")

tlim = [datetime(2021,1,1,0), datetime(2021,12,31,23,59)]
glon = 0
glat = 89
alt_km = 0
ghgt = alt_km*1e3

times = utils.get_times(t0=tlim[0], t1=tlim[1], dm=5)
eta = utils.get_parallactic_angle(times, glon, glat, ghgt)
sza = utils.get_sza(times, glon, glat, alt_km=150)

doy = utils.get_times(tlim[0], tlim[1], dm=24*60)
mind = 24*60 / 5
T = utils.get_times(t0=datetime(2021,1,1,0), t1=datetime(2021,1,1,23,59), dm=5)

eta_sq = np.degrees(eta.reshape(365, int(mind)))
sza_square = sza.reshape(365, int(mind))
inv = sza_square > 90
eta_sq[inv] = np.nan

fig, ax = plt.subplots(figsize=[8, 5])
vmax = float(np.nanmax(np.abs(eta_sq)))
mesh = ax.pcolormesh(T, doy, eta_sq, cmap='RdBu_r', vmin=-vmax, vmax=vmax, shading='auto')
levels = np.linspace(-vmax, vmax, 11)
cs = ax.contour(T, doy, eta_sq, levels=levels, colors='k', linewidths=0.6)
ax.clabel(cs, cs.levels, inline=True, fmt='%.1f', fontsize=7)
ax.contour(T, doy, sza_square, levels=[90], colors='k', linestyles='--')
ax.set_xlim(datetime(2021,1,1,0), datetime(2021,1,1,23,59))
ax.xaxis.set_major_formatter(formatter)
ax.yaxis.set_major_formatter(dates.DateFormatter("%b"))
ax.set_xlabel('Time in day [UTC]')
ax.set_ylabel('Month')
ax.set_title(f"Parallactic Angle (atan2), LAT={glat}, LON={glon}")
fig.colorbar(mesh, ax=ax, label='eta [deg]')
fig.tight_layout()

if save:
    fig.savefig(OUT_DIR / f'parallactic_angle_year_glon-{glon}-glat{glat}-altkm-{alt_km}.png', dpi=200)
plt.close(fig)