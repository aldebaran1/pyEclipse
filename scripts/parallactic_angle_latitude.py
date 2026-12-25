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

formatter = dates.DateFormatter("%H:%M")
OUT_DIR = Path(__file__).resolve().parent.parent / 'test' / 'output' / 'parallactic_angle'
OUT_DIR.mkdir(parents=True, exist_ok=True)

t = datetime(2021,12,4,8,30)
glon = 0
glat = np.arange(-90, 90.1, 1)
#glat = np.array([40])
alt_km = 0
ghgt = alt_km*1e3

#times = t
eta = np.nan * np.ones(glat.size)
sza = np.nan * np.ones(glat.size)
for i,lat in enumerate(glat):
    eta[i] = utils.get_parallactic_angle(t, glon, lat, ghgt)
    sza[i] = utils.get_sza(t, glon, lat, alt_km=alt_km)

fig, ax = plt.subplots(figsize=[8, 5])
ax.set_title("Time={}, LON={}".format(t, glon))
ax.plot(np.degrees(eta), glat, 'g', linewidth=2, label='parallactic_angle (atan2)')
ax.plot(sza, glat, 'b:', label='SZA [deg]')
ax.axvline(90, color='b', linestyle='-.', alpha=0.4, label='SZA=90')
ax.set_xlabel('Angle [deg]')
ax.set_ylabel('Geographic Latitude [deg]')
ax.grid(True, alpha=0.4)
ax.legend(loc='best')
fig.tight_layout()
fig.savefig(OUT_DIR / 'parallactic_angle_latitude.png', dpi=200)
plt.close(fig)