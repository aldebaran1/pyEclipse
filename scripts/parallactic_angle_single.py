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
import ephem

RE = 6371 #km
formatter = dates.DateFormatter("%H:%M")
OUT_DIR = Path(__file__).resolve().parent.parent / 'test' / 'output' / 'parallactic_angle'
OUT_DIR.mkdir(parents=True, exist_ok=True)

def objects(T, glon, glat, ghgt):
    assert isinstance(T, datetime)
    observer = ephem.Observer()
    observer.lon = str(glon)
    observer.lat = str(glat)
    observer.elevation = ghgt
    observer.date = T
    observer.pressure = 0
    observer.horizon = -np.arccos(RE / (RE + ghgt/1e3))
    
    sun = ephem.Sun(observer)
    moon = ephem.Moon(observer)
    
    return sun, moon

def parallactic_angle(sazm, sdec, glat):
    sineta = np.sin(sazm) * np.cos(np.radians(glat)) / np.cos(sdec)
    return sineta, -np.arcsin(sineta)

def parallactic_angle_2(sazm, sdec, salt, glat):
    zd = np.pi/2 - salt
    numerator = np.sin(np.radians(glat)) - (np.sin(sdec)*np.cos(zd))
    denominator = np.cos(sdec) * np.sin(zd)
    coseta = numerator / denominator
    if sazm < np.pi:
        return numerator, denominator, -np.arccos(coseta)
    else:
        return numerator, denominator, np.arccos(coseta)
    
    


t = [datetime(2021,12,4,0), datetime(2021,12,5,0)]
times = utils.get_times(t[0], t[1], dm=5)
glon = 0
glat = -10
alt_km = 0
ghgt = alt_km*1e3

dec = np.ones(times.size)
azm = np.ones(times.size)
eta = np.ones(times.size)
sineta = np.ones(times.size)
eta2 = np.ones(times.size)
eta_utils = np.ones(times.size)
num = np.ones(times.size)
den = np.ones(times.size)
sza = np.ones(times.size)


for i,T in enumerate(times):
    sun, moon = objects(T,glon,glat,ghgt)
    dec[i], azm[i] = np.degrees(sun.dec), np.degrees(sun.az)
    sineta[i], eta[i] = parallactic_angle(sun.az, sun.dec, glat)
    num[i], den[i], eta2[i] = parallactic_angle_2(sun.az, sun.dec, sun.alt, glat)
    eta_utils[i] = utils.parallactic_angle(sun.az, sun.dec, sun.alt, glat)
    sza[i] = utils.get_sza(T, glon, glat, alt_km=alt_km)
    
iday = sza <= 90

fig = plt.figure(figsize=[8,8])
ax1 = fig.add_subplot(411)
ax2 = fig.add_subplot(412, sharex=ax1)
ax3 = fig.add_subplot(413, sharex=ax1)
ax4 = fig.add_subplot(414, sharex=ax1)

ax1.set_title(f'LAT: {glat}, LON: {glon}, ALT: {alt_km} km ({t[0].date()})')

ax1.plot(times, dec, 'b')
ax1.plot(times[iday], dec[iday], 'r', label='SZA<=90')
ax1.grid(axis='y')
ax1.set_ylabel('Declination [deg]')
ax1.legend()
plt.setp(ax1.get_xticklabels(), visible=False)

ax2.plot(times, azm, 'b')
ax2.plot(times[iday], azm[iday], 'r')
ax2.grid(axis='y')
ax2.set_ylabel('Azimuth [deg]')
plt.setp(ax2.get_xticklabels(), visible=False)

ax3.plot(times, sza, 'b')
ax3.plot(times[iday], sza[iday], 'r')
ax3.grid(axis='y')
ax3.set_ylabel('SZA [deg]')
plt.setp(ax3.get_xticklabels(), visible=False)

ax4.plot(times, np.degrees(eta_utils), '--k', alpha=0.7, label='parallactic_angle (all)')
ax4.plot(times[iday], np.degrees(eta_utils[iday]), 'g', linewidth=2, label='parallactic_angle (day)')
ax4.set_ylabel('Parallactic Angle [deg]')
ax4.set_xlabel('Time [UTC]')
ax4.grid(axis='y')
ax4.set_ylim(-180,180)
ax4.legend(loc='best', fontsize=8)

ax4.xaxis.set_major_formatter(dates.DateFormatter("%H:%M"))
fig.tight_layout()
fig.savefig(OUT_DIR / 'parallactic_angle_single.png', dpi=200)
plt.close(fig)