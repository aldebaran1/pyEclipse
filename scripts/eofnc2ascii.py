# -*- coding: utf-8 -*-
"""
Created on Fri May 21 12:48:24 2021

@author: Sebastijan Mrak <sebastijan.mrak@jhuapl.edu>
(c) [2026] The Johns Hopkins University Applied Physics Laboratory LLC
"""

import numpy as np
import xarray, glob, os
import matplotlib.pyplot as plt
from datetime import datetime

idir ='G:\\My Drive\\eclipse\\mask\\20170821\\eof\\'
wl  = ['geo', '94', '193']
altkm = 150
EOFF = np.sort(glob.glob(idir + "*.nc"))[1]

EOF = xarray.open_dataset(EOFF)
time = np.array(EOF.time.values, dtype='datetime64[s]').astype(datetime)
geo = EOF.geo.values
A94 = EOF['94'].values
A193 = EOF['193'].values
f = os.path.splitext(EOFF)[0]+'.txt'
ff = open(f, 'w')
for i in range(time.size):
    if i == 0:
        ff.write("time, uniform, 94A, 193A\n")
    ff.write("{},{:.4f},{:.4f},{:.4f}\n".format(time[i].strftime("%H:%M"), geo[i], A94[i], A193[i]))
#    break
ff.close()
EOF.close()
#for f in EOFF:
#    EOF = xarray.open_dataset(f)
#    mask = EOF.of.values.ravel()
#    ff = open(os.path.splitext(f)[0]+'.txt', 'w')
#    np.savetxt(ff, mask, fmt='%.4f')
#    ff.close()
#    EOF.close()
#    break

#a = np.genfromtxt(os.path.splitext(EOFF[40])[0]+'.txt', dtype=float).reshape(180,360)
#plt.imshow(a, origin='lower')