# -*- coding: utf-8 -*-
"""
Created on Wed Apr 21 13:01:16 2021

@author: Sebastijan Mrak <sebastijan.mrak@jhuapl.edu>
(c) [2026] The Johns Hopkins University Applied Physics Laboratory LLC
"""
import numpy as np
from datetime import datetime, timedelta
import matplotlib.pyplot as plt
import os, subprocess
from eclipse import utils
from cartomap import geogmap as gm
import cartopy.crs as ccrs
from apexpy import Apex
from skimage import measure
A = Apex()

conjugate = 1

t0 = datetime(2021,12,4,5,0,0)
t1 = datetime(2021,12,4,10,30,0)
T = datetime(2021,12,4,7,30,0)
dm = 5
ds = 0
srad_fact=1

animation = 0
save = 0
folder = 'C:\\Users\\smrak\\Google Drive\\BU\\Projects\\Eclipse-Nsf\\data\\{}\\aia\\'.format(T.strftime("%Y%m%d"))

glat = np.arange(-90,90.1, 1)
glon = np.arange(-180,180.1, 1)
ghgt = 150e3#150e3


projection = 'ortographic'
lon0 = 0
lat0 = -66
mlat_levels = [-75, -65]
if animation:
    times = []
    while t0 <= t1:
        times.append(t0)
        t0 += timedelta(minutes = dm, seconds = ds)
    times = np.array(times)
else:
    times = np.array([T])
for tt, T in enumerate(times):
    print ("Processing {} {}/{}".format(T, tt+1, times.size))
    OF = utils.mask_lonlat_geo(T,glon=glon, glat=glat, ghgt=ghgt, srad_fact=srad_fact, mode='ephem')
    if not conjugate:
        fig, ax  = gm.plotCartoMap(figsize=[8,6], latlim=[-90,90], lon0=lon0,lat0=lat0,
                                   lonlim=[-180, 180], projection=projection, 
                                   meridians=np.arange(-180,180.1,20),parallels=np.arange(-90,90.1,30),
                                   background_color='gray',date=T,
                                   apex=1, mlat_levels=mlat_levels, mlat_labels=0, mlat_colors='r',
                                   )
        
        IM = ax.pcolormesh(glon, glat, OF[:,:].T, cmap='terrain', vmin=0, vmax=1,
                           transform=ccrs.PlateCarree())
        try:
            CS = ax.contour(glon, glat, OF[:,:].T, levels=np.linspace(0,1,11), colors='k', linewidths=0.5,
                   transform=ccrs.PlateCarree())
            ax.clabel(CS, inline=True, fontsize=10)
        except:
            pass
        ax.set_title("{} at {} km alt".format(T.strftime("%Y/%m/%d/ %H:%M"), ghgt/1e3))
        posn0 = ax.get_position()
        cax = fig.add_axes([posn0.x0+posn0.width+0.01, posn0.y0, 0.02, posn0.height])
        fig.colorbar(IM, cax=cax, label='EOF')
    else:
        cont = np.squeeze(np.array(measure.find_contours(OF.T, 0.1)))
        try:
            if len(cont.shape) == 2:
                x = cont[:,1] - 180
                y = cont[:,0] - 90
            elif (len(cont.shape) == 1) and (cont.shape[0] > 1): 
                x = []
                y = []
                for i, t in enumerate(cont):
                    x.append(t[:,1] - 180)
                    y.append(t[:,0] - 90)
        except:
            x = None
            y = None
        
        fig = plt.subplots(1,2,projection=ccrs.PlateCarree())
        ax1 = fig.gca()
        fig, ax  = gm.plotCartoMap(figsize=[8,6], latlim=[-90,90], lon0=lon0,lat0=lat0,
                                   lonlim=[-180, 180], projection=projection, 
                                   meridians=np.arange(-180,180.1,20),parallels=np.arange(-90,90.1,30),
                                   background_color='gray',date=T,
                                   apex=1, mlat_levels=mlat_levels, mlat_labels=0, mlat_colors='r',
                                   )
        
        IM = ax.pcolormesh(glon, glat, OF[:,:].T, cmap='terrain', vmin=0, vmax=1,
                           transform=ccrs.PlateCarree())
        if len(x) < 2:
            continue
        elif len(x) > 1 and len(x) < 5:
            sizes = np.array([len(j) for j in x])
            small = sizes.argmin()
            ax.plot(np.unwrap(x[small], 180), np.unwrap(y[small], 90), 'r', transform=ccrs.PlateCarree())
        else:
            ax.plot(np.unwrap(x, 180), np.unwrap(y, 90), 'r', transform=ccrs.PlateCarree())
    if save:
        if not os.path.exists(folder):
            subprocess.call('mkdir "{}"'.format(folder), shell=True)
        fig.savefig(folder+'{}_{}_{}.png'.format(projection, int(ghgt/1e3), T.strftime("%Y%m%d_%H%M%S")), dpi=200)
        plt.close(fig)