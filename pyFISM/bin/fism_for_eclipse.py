#/usr/bin/env python

import os
import re
import sys
from datetime import datetime

import numpy as np

import argparse
import datetime
import glob

import scipy.io

import pycurl
import configparser
import yaml


_rpath_ = os.path.abspath(os.path.dirname(os.path.dirname(os.path.realpath(__file__))))
sys.path.insert(1, os.path.join(_rpath_, 'lib'))


import utils as utl


__version__ = '1.1.1'
def get_FISM_results(archive, ydoy, remURL, verb):

    syear = str(ydoy.year)
    strydoy = ydoy.strftime("%Y%j")

    savfiles = glob.glob(os.path.join(archive, syear, 'FISM_60sec_'+strydoy+'*.sav'))
    savfiles.sort()
    nsav = len(savfiles)
    #savefile = None
    savefile = utl.retrieveSAVfile(archive, ydoy, remURL, verb)
    if savfiles is None or nsav == 0:
        if verb:
            print(f"Retrieving file from remote site {remURL}")
        savefile = utl.retrieveSAVfile(archive, ydoy, remURL, verb)
    else:
        savefile = savfiles[-1]
        if verb:
            print(f"Using existing file {savefile}")

    if not os.path.exists(savefile):
        print(f"ERROR - Unable to find or download file {savefile}")
        sys.exit(1)

    savdata = scipy.io.readsav(savefile, python_dict=True)

    savdata['savefile'] = savefile

    return savdata



def ConvertPar(ConDict, parName, type='float', verb=0):
    if verb > 1:
        print(f"Converting parameter {parName} to a list of floats")
    lines = ConDict[parName].split("\n")
    rList = []
    for line in lines:
        items = re.split(r'\s+', line)
        for val in items:
            if type == 'float':
                rList.append(float(val))
            elif type == 'int':
                rList.append(int(val))
            elif type == 'str':
                rList.append(val)

    return rList


def adaptMask(inmask, varnames):

    outmask = np.copy(inmask)
    nonval = -99999

    if '131' not in varnames:
        outmask[130:140] = nonval

    if '284' not in varnames and '285' not in varnames:
        outmask[280:290] = nonval

    if '304' not in varnames:
        outmask[1060:1400] = nonval

    if '1600' not in varnames:
        outmask[1401:1650] = nonval

    if '1700' not in varnames:
        outmask[1651:1899] = nonval

    if 'X' not in varnames:
        if '94' in varnames:
            outmask[0:59] = 2
        else:
            outmask[0:59] = nonval

    return outmask

    # # Set all FUV to 304A, 1600A, or 1700A for now
    # msk_tg[1060:1400] = 4
    # msk_tg[1401:1650] = 6
    # msk_tg[1651:1899] = 9
    #
    # # Force 13-14nm to be 131A and 28-29nm to be 284A
    # msk_tg[130:140] = 8
    # msk_tg[280:290] = 10

    # msk_tg[0:59] = 7




    # Adjust to match EVE best proxy
    # 1'mgii' -> 304
    # 2'f107' -> 94
    # 3'goes' -> XRT
    # 4'lya' -> 304
    # 5'QD' -> XRT
    # 6'171' -> 171
    # 7'304' -> 304
    # 8'335' -> 335
    # 9'369' -> 335
    # 10'171d' -> 171
    # 11'304d' -> 304
    # 12'lyad' -> 304
    # for i in range(60, 1060):
    #     match bestpp['best_primary_tag'][i - 60]:
    #         case 1:
    #             msk_tg[i] = 4
    #         case 2:
    #             msk_tg[i] = 0
    #         case 3:
    #             msk_tg[i] = 7
    #         case 4:
    #             msk_tg[i] = 4
    #         case 5:
    #             msk_tg[i] = 7
    #         case 6:
    #             msk_tg[i] = 1
    #         case 7:
    #             msk_tg[i] = 4
    #         case 8:
    #             msk_tg[i] = 5
    #         case 9:
    #             msk_tg[i] = 5
    #         case 10:
    #             msk_tg[i] = 1
    #         case 11:
    #             msk_tg[i] = 4
    #         case 12:
    #             msk_tg[i] = 4
    #



#FISM_60sec_2023001_v02_01.sav

def main(args):
    yd = args.yd
    mask_fl = args.msk_fl
    fl_time = args.fl_time
    verb = args .verbose
    archive = args.archive
    config = args.config
    msk_dir = args.msk_dir
    outdir = args.outdir

    fyaml = None
    if config is None or config == '' or not os.path.exists(config):
        _rpath_ = os.path.abspath(os.path.dirname(os.path.dirname(os.path.realpath(__file__))))
        fyaml = (os.path.basename(__file__)).replace('.py', '.yml')
        fyaml = os.path.join(_rpath_, 'cfg', fyaml)
        if verb:
            print(f"INFO - Trying to use default confi file {fyaml}")

        if not os.path.exists(fyaml):
            print(f"ERROR - Unable to find default config file {fyaml}")
            sys.exit(1)
    else:
        fyaml = config


    YConfig = None
    if fyaml is not None and os.path.exists(fyaml):
        with open(fyaml, 'r') as file:
            YConfig = (yaml.safe_load(file))['defaults']
    else:
        print(f"ERROR - Unable to find config file {fyaml}. Unable to proceed.")
        sys.exit(1)


    if archive == '':
        archive = YConfig['archive']


    rootdir = YConfig['rootdir'] #'/Users/romeog1/BOX/eclipse/'
    rootURL = YConfig['rootURL']



    # Restore the found best primary proxy vs wavelength
    # EUV/EVE
    erstr = ''

    best_primary_proxy = YConfig['best_primary_proxy']
    best_primary_proxy_fuv = YConfig['best_primary_proxy_fuv']

    bestpp = None
    savefile1 = os.path.join(archive, best_primary_proxy)
    if os.path.exists(savefile1):
        bestpp = scipy.io.readsav(savefile1, python_dict=True)
    else:
        erstr += f"\t\tUnable to find IDL save file {savefile1}\n"

    betsFUV = None
    savefile2 = os.path.join(archive, best_primary_proxy_fuv)
    if os.path.exists(savefile2):
        betsFUV = scipy.io.readsav(savefile2, python_dict=True)
    else:
        erstr += f"\t\tUnable to find IDL save file {savefile2}\n"

    if erstr != '':
        print(f"ERROR:\n{erstr}\n\nUnable to proceed.")
        sys.exit(1)


    # start_wv = ConvertPar(ConDict, 'start_wv', 'float', verb)
    # end_wv = ConvertPar(ConDict, 'end_wv', 'float', verb)

    # changed on Feb 11, 2025 on Sebastijan request to sort wavelengths

    start_wv = np.sort(YConfig['start_wv'])
    end_wv = np.sort(YConfig['end_wv'])

    wac_start_wv = np.sort(YConfig['waccmx_start_wv']) / 10.0
    wac_end_wv   = np.sort(YConfig['waccmx_end_wv']) / 10.0

    tlsm_start_wv = np.sort(YConfig['tlsm_start_wv']) / 10.0
    tlsm_end_wv   = np.sort(YConfig['tlsm_end_wv']) / 10.0

    requiredWL = YConfig['requiredWL']
    nreqwl = len(requiredWL)

    ngitmbins = len(start_wv)
    nwac = len(wac_start_wv)
    ntlsm = len(tlsm_start_wv)

    names = YConfig['paramNames']
    n_names = len(names)

    if not os.path.exists(archive):
        try:
            os.makedirs(archive, exist_ok=True)
        except:
            print(f"ERROR - Unable to create directory archive {archive}")
            sys.exit(1)

    # Create a best aia mask tag for all FISM wavelenghts
    # 0:94; 1:171, 2:193, 3:211, 4:304, 5:335, 6:1600
    msk_tg = np.zeros(1900, dtype=np.int32)
    wac_msk_tg = np.zeros(1900, dtype=np.int32)
    #   ; Set XUV to the 94A (tag=0), or XRT (tag=7) if/when avaialble
    msk_tg[0:59] = 7
    wac_msk_tg[0:nwac] = 7
    # Adjust to match EVE best proxy
    # 1'mgii' -> 304
    # 2'f107' -> 94
    # 3'goes' -> XRT
    # 4'lya' -> 304
    # 5'QD' -> XRT
    # 6'171' -> 171
    # 7'304' -> 304
    # 8'335' -> 335
    # 9'369' -> 335
    # 10'171d' -> 171
    # 11'304d' -> 304
    # 12'lyad' -> 304
    for i in range(60, 1060):
        match bestpp['best_primary_tag'][i - 60]:
            case 1:
                msk_tg[i] = 4
            case 2:
                msk_tg[i] = 0
            case 3:
                msk_tg[i] = 7
            case 4:
                msk_tg[i] = 4
            case 5:
                msk_tg[i] = 7
            case 6:
                msk_tg[i] = 1
            case 7:
                msk_tg[i] = 4
            case 8:
                msk_tg[i] = 5
            case 9:
                msk_tg[i] = 5
            case 10:
                msk_tg[i] = 1
            case 11:
                msk_tg[i] = 4
            case 12:
                msk_tg[i] = 4

    # # Set all FUV to 304A, 1600A, or 1700A for now
    # msk_tg[1060:1400] = 4
    # msk_tg[1401:1650] = 6
    # msk_tg[1651:1899] = 9
    #
    # # Force 13-14nm to be 131A and 28-29nm to be 284A
    # msk_tg[130:140] = 8
    # msk_tg[280:290] = 10

    # Set all FUV to 304A, 1600A, or 1700A for now
    msk_tg[1060:1401] = 4
    msk_tg[1401:1651] = 6
    msk_tg[1651:1900] = 9

    # Force 13-14nm to be 131A and 28-29nm to be 284A
    msk_tg[130:141] = 8
    msk_tg[280:291] = 10


    org_msk_tg = np.copy(msk_tg)


    nyd = len(yd)
    ydoy = None
    if nyd == 7:
        ydoy = datetime.datetime.strptime(yd, "%Y%j")
    elif nyd == 8:
        ydoy = datetime.datetime.strptime(yd, "%Y%m%d")
    else:
        print(f"ERROR - Unable to parse input date {yd}")
        sys.exit(1)

    fl_times = []
    if fl_time == 'all':
        cydoy = ydoy
        nydoy = ydoy + datetime.timedelta(days=1)
        while cydoy <= nydoy:
            fl_times.append(cydoy.strftime("%H%M"))
            cydoy += datetime.timedelta(minutes=5)
    else:
        fl_times.append(fl_time)



    strymd = ydoy.strftime("%Y%m%d")
    syear = str(ydoy.year)
    strydoy = ydoy.strftime("%Y%j")
    sdoy = ydoy.strftime("%j")

    maskdir = os.path.join(rootdir, 'Eclipse_'+strymd, msk_dir)
    if not os.path.exists(maskdir):
        print(f"ERROR: Directory {maskdir} does not exist. Please verify.\n", file=sys.stderr)
        sys.exit(1)

    fism_res = get_FISM_results(archive, ydoy, rootURL, verb)
    for fltime in fl_times:
        if mask_fl == '' or mask_fl is None or fl_time == 'all':
            #mask_fl = os.path.join(rootdir, 'Eclipse_'+strymd, 'mask', 'fism2-input', strymd+fltime+'00_150km_alleof.nc')
            # mask_fl = os.path.join(rootdir, 'Eclipse_'+strymd, msk_dir, strymd+fltime+'00_150km_alleof.nc')
            mask_fl = os.path.join(maskdir, strymd+fltime+'00_150km_alleof.nc')

        if not os.path.exists(mask_fl):
            if verb:
                print(f"ERROR - Unable to find input file {mask_fl}")
            continue


        pDict = {}
        pDict['netfile'] = mask_fl
        pDict['ValuesOnly'] = 0
        pDict['getMetadata'] = 1
        pDict['reMapNames'] = 0
        jnk, nc_data = utl.ReadNetcdfFile(pDict)

        varnames = list(nc_data['variables'].keys())
        nchecks = 0
        for wl in requiredWL:
            if wl in varnames:
                nchecks += 1

        if nchecks < nreqwl and '94' not in varnames and 'X' in varnames:
            nchecks += 1

        if nchecks < nreqwl:
            print(f"ERROR - Not all required wavelengths are present. Skipping this interval {fltime}")
            continue

        msk_tg = np.copy(org_msk_tg)
        #msk_tg = adaptMask(msk_tg, varnames)

        fname = os.path.basename(mask_fl)
        msk_st_hr = int(fname[8:10])
        msk_st_min = int(fname[10:12])
        msk_st_sec = int(fname[12:14])
        msk_st_utc = msk_st_hr * 3600 + msk_st_min * 60 + msk_st_sec

        # Find the numbers of lats and longs in the file
        nlat = nc_data['dimensions']['glat']
        nlon = nc_data['dimensions']['glon']


        fism_st_ind_tmp = np.where(fism_res['utc'] >= msk_st_utc)[0]
        fism_st_ind = fism_st_ind_tmp[0]
        sod = fism_res['utc'][fism_st_ind_tmp[0]]

        fism2 = fism_res['irradiance'][fism_st_ind, :]

        sza = np.zeros([nlat, nlon], dtype=np.float32)  # declare solar zenith angle array
        iseclipse = np.zeros(sza.shape)



        # Apply the mask factors vs wavelength to the FISM spectra
        msk_irradiance = np.zeros([nlat, nlon, 1900], dtype=np.float32)     # declare array
        msk_irradiance_gitm = np.zeros([nlat, nlon, ngitmbins], dtype=np.float32)  # declare array for GITM binned data
        msk_irradiance_waccmx = np.zeros([nlat, nlon, nwac], dtype=np.float32)     # declare array for WACCMX binned data
        msk_irradiance_tlsm = np.zeros([nlat, nlon, ntlsm], dtype=np.float32)      # declare array for TLSM binned data
        fism2_gitm = np.zeros([ngitmbins], dtype=np.float32)                       # declare array for GITM binned data
        fism2_waccmx = np.zeros([nwac], dtype=np.float32)                          # declare array for WACCMX binned data
        fism2_tlsm = np.zeros([ntlsm], dtype=np.float32)                            # declare array for TLSM binned data

        w_gitm_list = []
        for m in range(ngitmbins):
            w_gitm_list.append(np.where((fism_res['wavelength'] >= start_wv[m]) & (fism_res['wavelength'] < end_wv[m]))[0])

        w_waccmx_list = []
        for m in range(nwac):
            w_waccmx_list.append(np.where((fism_res['wavelength'] >= wac_start_wv[m]) & (fism_res['wavelength'] < wac_end_wv[m]))[0])

        w_tlsm_list = []
        for m in range(ntlsm):
            w_tlsm_list.append(np.where((fism_res['wavelength'] >= tlsm_start_wv[m]) & (fism_res['wavelength'] < tlsm_end_wv[m]))[0])

        for j in range(0, nlat):
            for k in range(0, nlon):
                msk_fct = np.zeros(1900, dtype=np.float32)
                #names = ['94', '171', '193', '211', '304', '335', '1600', 'X', '131', '1700', '284']
                # for i in range(n_names):
                #     idxs = np.where(msk_tg == i)[0]
                #     nidx = len(idxs)
                #     if nidx > 0:
                #         msk_fct[idxs] = nc_data['variables'][names[i]]['values'][j, k]

                if sza[j,k] < 90.0:
                    a = np.ones(n_names)
                    for i in range(n_names):
                        if names[i] not in nc_data['variables']:
                            idxs = np.where(msk_tg == i)[0]
                            nidx = len(idxs)
                            if nidx > 0:
                                msk_fct[idxs] = 1.0
                                a[i] = 1.0

                            continue

                        a[i] = nc_data['variables'][names[i]]['values'][j,k]

                        idxs = np.where(msk_tg == i)[0]
                        nidx = len(idxs)
                        if nidx > 0:
                            msk_fct[idxs] = nc_data['variables'][names[i]]['values'][j, k]

                        # print(f"Deading with {i} ({names[i]}) (j={j}, k={k})")
                        # print(msk_fct[280:283])

                        pass
                    if not np.logical_or(np.all(a==0), np.all(a==1)):
                        iseclipse[j,k] = 1

                msk_irradiance[j, k, :] = fism_res['irradiance'][fism_st_ind, :] * msk_fct
                sza[j,k] = nc_data['variables']['sza']['values'][j,k]

                # Put full masked spectrum into GITM bins
                for m in range(ngitmbins):
                    #w_gitm = np.where((fism_res['wavelength'] >= start_wv[m]) & (fism_res['wavelength'] < end_wv[m]))[0]
                    ir_gitm = np.sum(msk_irradiance[j,k,w_gitm_list[m]])/10.    #/10 as FISM2 has 0.1nm bins
                    fism2_gitm[m] = np.sum(fism2[w_gitm_list[m]])/10    #/10 as FISM2 has 0.1nm bins Convert input fism2 spectra
                    msk_irradiance_gitm[j,k,m] = ir_gitm            # W/m^2


                # Put full masked spectrum into WACCMX bins
                for m in range(nwac):
                    #w_gitm = np.where((fism_res['wavelength'] >= start_wv[m]) & (fism_res['wavelength'] < end_wv[m]))[0]
                    ir_waccmx = np.sum(msk_irradiance[j,k,w_waccmx_list[m]])/10.    #/10 as FISM2 has 0.1nm bins
                    fism2_waccmx[m] = np.sum(fism2[w_waccmx_list[m]])/10    #/10 as FISM2 has 0.1nm bins Convert input fism2 spectra
                    msk_irradiance_waccmx[j,k,m] = ir_waccmx            # W/m^2


                # Put full masked spectrum into TLSM bins
                for m in range(ntlsm):
                    ir_tlsm = np.sum(msk_irradiance[j,k,w_tlsm_list[m]])/10.    #/10 as FISM2 has 0.1nm bins
                    fism2_tlsm[m] = np.sum(fism2[w_tlsm_list[m]])/10            #/10 as FISM2 has 0.1nm bins Convert input fism2 spectra
                    msk_irradiance_tlsm[j,k,m] = ir_tlsm                        # W/m^2

                # for i in range(0, 1899):
                #     match msk_tg[i]:
                #         case 0: msk_fct = nc_data['variables']['94']['values'][j, k]
                #         case 1: msk_fct = nc_data['variables']['171']['values'][j, k]
                #         case 2: msk_fct = nc_data['variables']['193']['values'][j, k]
                #         case 3: msk_fct = nc_data['variables']['211']['values'][j, k]
                #         case 4: msk_fct = nc_data['variables']['304']['values'][j, k]
                #         case 5: msk_fct = nc_data['variables']['335']['values'][j, k]
                #         case 6: msk_fct = nc_data['variables']['1600']['values'][j, k]
                #         case 7: msk_fct = nc_data['variables']['X']['values'][j, k]
                #         case 8: msk_fct = nc_data['variables']['131']['values'][j, k]
                #         case 9: msk_fct = nc_data['variables']['1700']['values'][j, k]
                #         case 10: msk_fct = nc_data['variables']['284']['values'][j, k]

                #    msk_irradiance[j, k, i] = fism_res['irradiance'][fism_st_ind, i] * msk_fct



        # Save data into arrays
        lat = nc_data['variables']['glat']['values']
        lon = nc_data['variables']['glon']['values']

        if outdir is None:
            outdir = os.path.join(archive, 'aia_masks', syear, sdoy)
        if not os.path.exists(outdir):
            os.makedirs(outdir, exist_ok=True)

        outfile1 = os.path.join(outdir, 'FISM_MASKED_'+strymd+'_'+fltime+'00.nc4')
        # outfile2 = os.path.join(outdir, 'FISM_MASKED_'+strymd+'_'+fltime+'00_GITM.nc4')
        # outfile3 = os.path.join(outdir, 'FISM_MASKED_'+strymd+'_'+fltime+'00_WACCMX.nc4')
        # outfile4 = os.path.join(outdir, 'FISM_MASKED_'+strymd+'_'+fltime+'00_TLSM_EOF.nc4')




        # dict1 = {'msk_irradiance':msk_irradiance, 'sod':sod, 'ydoy':strydoy,
        #          'lat':lat, 'lon':lon, 'wavelength':fism_res['wavelength'],
        #          'sza':sza, 'iseclipse':iseclipse, 'fism2':fism2}
        #
        # dict2 = {'msk_irradiance_gitm':msk_irradiance_gitm, 'sod':sod, 'ydoy':strydoy,
        #          'lat':lat, 'lon':lon, 'start_wv':start_wv, 'end_wv':end_wv, 'bin_fism2':fism2_gitm,
        #          'sza':sza, 'iseclipse':iseclipse, 'fism2': fism2, 'wavelength':fism_res['wavelength']}
        #
        #
        # dict3 = {'msk_irradiance_waccmx':msk_irradiance_waccmx, 'sod':sod, 'ydoy':strydoy,
        #          'lat':lat, 'lon':lon, 'start_wv':wac_start_wv, 'end_wv':wac_end_wv,'bin_fism2':fism2_waccmx,
        #          'sza':sza, 'iseclipse':iseclipse, 'fism2': fism2, 'wavelength':fism_res['wavelength']}
        #
        #
        # dict4 = {'msk_irradiance_tlsm':msk_irradiance_tlsm, 'sod':sod, 'ydoy':strydoy,
        #          'lat':lat, 'lon':lon, 'start_wv':tlsm_start_wv, 'end_wv':tlsm_end_wv,'bin_fism2':fism2_tlsm,
        #          'sza':sza, 'iseclipse':iseclipse, 'fism2': fism2, 'wavelength':fism_res['wavelength']}



        dict1 = {'msk_irradiance':msk_irradiance, 'sod':sod, 'ydoy':strydoy,
                 'lat':lat, 'lon':lon, 'wavelength':fism_res['wavelength'],
                 'sza':sza, 'iseclipse':iseclipse, 'fism2':fism2, 'version':__version__}

        dict_gitm = {'msk_irradiance_gitm':msk_irradiance_gitm, 'start_wv':start_wv,
                 'end_wv':end_wv, 'fism2_gitm':fism2_gitm}


        dict_waccmx = {'msk_irradiance_waccmx':msk_irradiance_waccmx, 'start_wv':wac_start_wv,
                 'end_wv':wac_end_wv,'fism2_waccmx':fism2_waccmx}


        dict_tlsm = {'msk_irradiance_tlsm':msk_irradiance_tlsm, 'start_wv':tlsm_start_wv,
                 'end_wv':tlsm_end_wv,'fism2_tlsm':fism2_tlsm}





        compDict = None
        if 'compare' in YConfig and YConfig['compare'] != '0':
            # compfile = os.path.join(rootdir, 'Eclipse_20240408', 'mask', 'fism2-output', 'fism_masked_'+\
            #                         strymd+'_'+fltime+'00.sav')
            compfile = os.path.join(archive, 'aia_masks', 'idl', syear, 'fism_masked_'+\
                                    strymd+'_'+fltime+'00.sav')
            if os.path.exists(compfile):
                compDict = scipy.io.readsav(compfile, python_dict=True)
                newar = np.transpose(compDict['msk_irradiance'])

                try:
                    diff = (newar - dict1['msk_irradiance'])/newar
                except:
                    print(f"ERROR - Unable to calculate diff")



        utl.writeFISMNetCDF(outfile1, dict1, dict_gitm, dict_waccmx, dict_tlsm, verb)
        # utl.writeFISMNetCDF(outfile2, dict2, verb)
        # utl.writeFISMNetCDF(outfile3, dict3, verb)
        # utl.writeFISMNetCDF(outfile4, dict4, verb)

        pass


if __name__ == "__main__":

    #fism_for_eclipse, yd = yd, msk_fl = msk_fl, fl_time = fl_time
    parser = argparse.ArgumentParser(
        prog="fism_for_eclipse", description="Python version of the IDL code"
    )

    parser.add_argument(
        "--yd",
        help="""YearDOY in the for YYYYDDD (e.g. 2023287)""",
        #default='2023287',
        #default='2024099',
        default='20211204',
        type = str
    )

    parser.add_argument(
        "--msk_fl",
        help="""Input netCDF file.""",
        default = '',
        type = str
    )

    parser.add_argument(
        "--msk_dir",
        help="""Input subdirectory where mask file are located.""",
        #default = 'mask/fism2-input',
        default='fism2/input',
        dest='msk_dir',
        type = str
    )

    parser.add_argument(
        "-T", "--fl_time",
        help="""Event time in the form of HHMM (e.g. 0650), Using 'all' will make the script do all times, with increments of 5 minutes""",
        required=False,
        #default='1920',
        default='all',
        type = str
    )

    parser.add_argument(
        "-C", "--config",
        help="""Configuration file""",
        required=False,
        default='',
        type = str
    )

    parser.add_argument(
        "-O", "--outdir",
        help="""Parameter to specify output directory. Default is <archive>/aia_masks/YEAR/DOY""",
        required=False,
        dest='outdir',
        default='/Users/romeog1/BOX/eclipse/FISM_Archive/aia_masks_new/2021/338',
        type = str
    )

    parser.add_argument(
        "-A", "--archive",
        help="""Archive of downloaded mask files""",
        required=False,
        #default='/Users/romeog1/BOX/eclipse/FISM_Archive',
        default='',
        type = str
    )

    parser.add_argument(
        "-V", "--verbose",
        help="""Verbosity level, default is 0""",
        required=False,
        default=0,
        type = int
    )


    args = parser.parse_args()

    if len(args.yd) == 8:
        ymd = datetime.datetime.strptime(args.yd, "%Y%m%d")
        args.yd = ymd.strftime("%Y%j")

    main(args)

# -V 1 -T 1920

