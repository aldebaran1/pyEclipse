# -*- coding: utf-8 -*-
"""
Created on Thu Jun  3 12:19:16 2021

@author: Sebastijan Mrak <sebastijan.mrak@jhuapl.edu>
(c) [2026] The Johns Hopkins University Applied Physics Laboratory LLC
"""

from eclipse import utils
from datetime import datetime, timedelta
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib import dates
import numpy as np

formatter = dates.DateFormatter("%H:%M")
OUT_DIR = Path(__file__).resolve().parent.parent / 'test' / 'output' / 'parallactic_angle'
OUT_DIR.mkdir(parents=True, exist_ok=True)

tlim = [datetime(2021,12,4,6), datetime(2021,12,4,20)]
t = []
t0 = tlim[0]
while t0 <= tlim[1]:
    t.append(t0)
    t0 += timedelta(hours = 1)
t = np.array(t)
glon = 0
glat = -40
alt_km = 0
ghgt = alt_km*1e3

eta = np.nan * np.ones(t.size)
sza = np.nan * np.ones(t.size)
for i in range(t.size):
    eta[i] = utils.get_parallactic_angle(t[i], glon, glat, ghgt)
    sza[i] = utils.get_sza(t[i], glon, glat, alt_km=alt_km)

fig, ax = plt.subplots(figsize=[8, 5])
ax.set_title(f"{tlim[0].date()}, LAT={glat}, LON={glon}")
ax.plot(t, np.degrees(eta), 'g-o', label='parallactic_angle (atan2)')
ax.plot(t, sza, 'b:', label='SZA [deg]')
ax.axhline(90, color='b', linestyle='-.', alpha=0.4, label='SZA=90')
ax.xaxis.set_major_formatter(formatter)
ax.set_xlabel('Time [UTC]')
ax.set_ylabel('Angle [deg]')
ax.grid(True, alpha=0.4)
ax.legend(loc='best')
fig.tight_layout()
fig.savefig(OUT_DIR / 'parallactic_angle_time.png', dpi=200)
plt.close(fig)