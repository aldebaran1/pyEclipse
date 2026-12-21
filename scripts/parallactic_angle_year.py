# -*- coding: utf-8 -*-
"""
Created on Thu Jun  3 12:19:16 2021

@author: smrak@bu.edu
"""

from eclipse import utils
from datetime import datetime
import matplotlib.pyplot as plt
from matplotlib import dates
import numpy as np

save = 1
odir = 'G:\\My Drive\\eclipse\\pyeclipse_paper\\plots\\'

formatter = dates.DateFormatter("%H:%M")

tlim = [datetime(2021,1,1,0), datetime(2021,12,31,23,59)]
glon = 0
glat = 89
alt_km = 0
ghgt = alt_km*1e3

times = utils.get_times(t0=tlim[0], t1=tlim[1],dm=5)
eta = utils.get_parallactic_angle(times, glon, glat, ghgt)
sza = utils.get_sza(times, glon, glat, alt_km=150)

#doy = np.arange(0,365)
doy = utils.get_times(tlim[0], tlim[1], dm=24*60)
mind = 24*60 / 5
T = utils.get_times(t0=datetime(2021,1,1,0), t1=datetime(2021,1,1,23,59), dm=5)

eta_square = eta.reshape(365,int(mind))
sza_square = sza.reshape(365,int(mind))
inv = sza_square > 90
eta_square[inv] = np.nan

fig = plt.figure(figsize=[6,4])
plt.title("LAT={}, LON={}".format(glat, glon))
#I = plt.contour(T, doy, np.degrees(eta_square), levels=np.arange(0,360.1,10,dtype=int), colors='k')
I = plt.contour(T, doy, np.degrees(eta_square), levels=np.arange(0,2,0.1), colors='k')
plt.contour(T,doy, sza_square, levels=[90], colors='k', linestyles='--')
plt.xlim(datetime(2021,1,1,0), datetime(2021,1,1,23,59))
ax = plt.gca()
ax.clabel(I, I.levels, inline=True, fmt='%i')
ax.xaxis.set_major_formatter(formatter)
ax.yaxis.set_major_formatter(dates.DateFormatter("%b"))
ax.set_xlabel('Time in day')
#plt.plot(times, np.degrees(eta))
#plt.plot(times, sza)

if save:
    fig.savefig(odir+f'glon-{glon}-glat{glat}-altkm-{alt_km}.png', dpi=300)