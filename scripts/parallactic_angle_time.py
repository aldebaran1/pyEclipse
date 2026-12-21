# -*- coding: utf-8 -*-
"""
Created on Thu Jun  3 12:19:16 2021

@author: smrak@bu.edu
"""

from eclipse import utils
from datetime import datetime, timedelta
import matplotlib.pyplot as plt
from matplotlib import dates
import numpy as np

formatter = dates.DateFormatter("%H:%M")
tlim = [datetime(2021,12,4,6), datetime(2021,12,4,20)]
t = []
t0 = tlim[0]
while t0 <= tlim[1]:
    t.append(t0)
    t0 += timedelta(hours = 1)
t = np.array(t)
glon = 0
glat = np.arange(-90, 90.1, 1)
glat = -40
alt_km = 0
ghgt = alt_km*1e3

#times = t
eta = np.nan * np.ones(t.size)
sza = np.nan * np.ones(t.size)
for i in range(t.size):
    eta[i] = utils.get_parallactic_angle(t[i], glon, glat, ghgt)
    sza[i] = utils.get_sza(t[i], glon, glat, alt_km=alt_km)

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
plt.plot(t, np.degrees(eta))
plt.plot(t, np.degrees(eta), '.')
plt.plot(t, sza)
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