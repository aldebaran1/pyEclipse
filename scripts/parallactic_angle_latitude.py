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

formatter = dates.DateFormatter("%H:%M")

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

print (np.degrees(eta))
#doy = np.arange(0,366)
#doy = utils.get_times(tlim[0], tlim[1], dm=24*60)
#mind = 24*60 / 5
#T = utils.get_times(t0=datetime(2016,1,1,0), t1=datetime(2016,1,1,23,59), dm=5)

#eta_square = eta.reshape(366,int(mind))
#sza_square = sza.reshape(366,int(mind))
#inv = sza_square > 90
#eta_square[inv] = np.nan

plt.figure(figsize=[6,4])
plt.title("Time={}, LON={}".format(t, glon))
plt.plot(np.degrees(eta), glat)
plt.plot(sza, glat)
#I = plt.contour(T, doy, np.degrees(eta_square), levels=np.arange(-90,90.1,10,dtype=int), colors='k')
#plt.contour(T,doy, sza_square, levels=[90], colors='b')
#plt.xlim(datetime(2016,1,1,0), datetime(2016,1,1,23,59))
#ax = plt.gca()
#ax.clabel(I, I.levels, inline=True, fmt='%i')
#ax.xaxis.set_major_formatter(formatter)
#ax.yaxis.set_major_formatter(dates.DateFormatter("%b"))
#ax.set_xlabel('Time in day')
#plt.plot(times, np.degrees(eta))
#plt.plot(times, sza)