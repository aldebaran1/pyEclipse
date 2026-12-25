# -*- coding: utf-8 -*-
"""
Created on Mon Oct 17 13:10:56 2022

@author: Sebastijan Mrak <sebastijan.mrak@jhuapl.edu>
(c) [2026] The Johns Hopkins University Applied Physics Laboratory LLC
"""

import xarray as xr
import numpy as np
import glob, os
from matplotlib import pyplot as plt

f = '/Users/mraks1/Library/CloudStorage/Box-Box/Projects/eclipse/Eclipse_20211204_NASAISE21/mask/geo/'
files = np.array(sorted(glob.glob(f + '*150km*1.1.nc')))

th = 0.25
th2 = 0.99

xg, yg = np.meshgrid(xr.open_dataset(files[0]).glon.values, xr.open_dataset(files[0]).glat.values)
path = np.ones(xg.shape)
time = np.empty(xg.shape, dtype='datetime64[ns]')

for ifn, fn in enumerate(files):
    of = xr.open_dataset(fn).of.values
    sza = xr.open_dataset(fn).sza.values
    
    valid = (sza < 89)
    szav = np.copy(sza)
    szav[~valid] = np.nan
    ofc = np.copy(of)
    ofc[~valid] = np.nan
    
    # get coordinates of the eclipse
    ide = np.where(ofc < .99)
    for i in range(ide[0].size):
        path[ide[0][i],ide[1][i]] = ofc[ide[0][i],ide[1][i]] if path[ide[0][i],ide[1][i]] > ofc[ide[0][i],ide[1][i]] else path[ide[0][i],ide[1][i]]
    # idmax = (ofc <= th)
    # idmin = (ofc < 1) & (ofc >= th2)
    # if np.sum(idmax) > 0:
        # path[idmax] = 1
        # time[idmax] = xr.open_dataset(fn).time.values
        # magnitude[idmax] = of[idmax]
    # if np.sum(idmin) > 0:
        # edge[idmin] = 1
