# pyEclipse

:copyright: [2026] The Johns Hopkins University Applied Physics Laboratory LLC

[![DOI](https://zenodo.org/badge/362197547.svg)](https://zenodo.org/badge/latestdoi/362197547)

This model was supported by National Science Foundation grant AGS-13019141 and by NASA grant 80NSSC22K0324. The addition of Hinode XRT is supported by AFOSR under grant FA9550-24-1-0013.


PyEclipse is a pythonic software framework for computing solar eclipses. The unique feature of this framework is a computation of eclipse penumbra at wavelengths captured by solar telescopes at various wavelengths. Momentarily, we interface with Virtual Solar Observatory, using SunPy library, to retrieve Solar Dynamics Observatory (SDO) Atmospheric Imaging Assembly (AIA) images at Extreme UltraViolet (EUV) Wavelengths. SDO AIA images are high-resolution (4096x4096) and high cadence (1 minute per wavelength). We can download SOHO EIT as well using SunPy interface, however, the data quality is very poor. PyEclipse has a custom interface to noaa.ncei to download GOES SUVI L1b and L2 data. Only L2 data is good enough quality for precise eclipse modeling.*[Other telescopes can be added to the package, for instance, \, GOES SXI, as long as they are provided the metadata described below]*   

SDO AIA EUV telescope images coronal (and chromosphere) emissions at: 
- 94A (Angstrom, 10 A = 1 nm)
- 131A
- 171A
- 193A
- 211A
- 304A
- 335A    
- 1600 A (continuum line from the photosphere/transition region)
For more information about these coronal lines refer to Lemen et al (2012) [a]. The original works used NOVAS Fortran routines developed by Douglas Drob (NRL). The results wee published in Geophysical Research Letters [b,c,d]. This software framework is purely Pythonic, all NOVAS Fortran routines are re-written in Python. The 2-D maps take a long time to compute, so the tedious *for*-loops are parallelized with `concurrent.futures.ThreadPoolExecutor()`. Running more scripts in parallel will jam your CPUs [Just saying].

GOES-R SUVI telescope images coronal emissions at:
- 94A
- 131A
- 171A
- 195A
- 285A
- 304A

SUVI downloads use the public NOAA GOES AWS S3 buckets to retrieve Level-1b
data. `download_solar_images_cli.py` searches GOES-16 through GOES-19, selects the nearest
requested wavelength, and downloads ten consecutive images; `--instrument
suvi16` restricts the search to GOES-16. The AWS CLI must be installed. For
example, use `--instrument suvi --wl 304`.

TO DO: add capability to download Honode XRT synoptic maps from https://solar.physics.montana.edu/HINODE/XRT/SCIA/synop_official/

Currently, the XRT images need to be downloaded manually, but pyEclipse reads the data with eio.load('hinode_image.fits')

To download desired SDO AIA images in .fits format, 

`python download_solar_images_cli.py  2017-8-21T18:00  2017-8-21T18:15 --wl 335 --odir /path/to/your/directory/`

This command will download AIA images at 335A taken between 18 and 18:10 UT to you output directory. If you want to download just the first image from the batch add `--first` flag in the command.

If the VSO download endpoint is unavailable, pass a registered JSOC email to use
the direct JSOC export service. You need to register your email with JSOC. Follow the ins
tructions on http://jsoc.stanford.edu/ajax/register_email.html. The following command was verified to download a
19.3 nm (193 A) AIA FITS image to `test/sdo/`:

`python download_solar_images_cli.py 2024-04-08T18:01 2024-04-08T18:01 --wl 193 --odir test/sdo/ --jsoc-email your.name@email.com`

These level 1 image `.fits` files are annotated. We utilze *Astropy* to read `fits` files as `astropy.io.fits.open(filname.fits)` and read the important metadata from the header:

`timestamp = Data.header[T_REC] `   
`center_x = Data.header[CRPIX1] `   
`center_y = Data.header[CRPIX2] `   
`pixel2arcsec = Data.header[CDELT1]`   
`wavelength = Data.header[WAVELNTH]`

#### Solar-north image rotation (`eio.load()`)

Raw Level-1/1b solar FITS frames are not guaranteed to have solar north aligned with the top of the image. SDO AIA frames typically carry a small roll offset (`CROTA2`, generally within a fraction of a degree), while GOES-R SUVI is Earth-oriented rather than solar-north-oriented, so SUVI Level-1b images are rotated by the solar $P$-angle (up to $\pm 26.3^\circ$, recorded in `PC1_1`/`PC2_1` and `CROTA`). Downstream eclipse geometry and parallactic-angle rotations assume solar north is at the top of the image (`origin='lower'`).

When loading AIA or SUVI images, `eio.load()` reads the WCS rotation angle from the FITS header (`atan2(PC2_1, PC1_1)` when the `PC` matrix is present, otherwise `CROTA2` or `CROTA`), rotates the image by `-crota` (counter-clockwise in `origin='lower'` coordinates) using `scipy.ndimage.rotate(..., reshape=False, order=1, cval=0.0)` so solar north points up, and transforms the sun-center coordinates (`x0`, `y0` from `CRPIX1`, `CRPIX2`) by the same rotation.

The model takes into acount the altitude of an observer and a horizon, which also changes with altitude. This altitude dependance assumes *the Earth as a sphere*, which limits the model's accuracy at higher altitudes >~300 km and high solar zenith angles. Atmospehric refraction is parameterazed in pyEphem as a funcition of temperature, pressure and altitude. All these parameters are set default.

### Setup
Install the software framework  
`python -m pip install -e .`

The core packages are in `src/eclipse/` and `src/fism/`. Install the project
once before running the eclipse scripts from this checkout. The FISM2 master
script is `fism_for_eclipse.py` in the repository root.

Import the functionalities in your python codes as   
`from eclipse import utils,eio`

### Eclipse -- Observer's Point of View:

Compute the visual eclipse transion for an observer's geolocation: *glon, glat, galt*. The Eclipse POV can be computed using SDO AIA images or assuming a uniform Sun with adjustable solar radii. POV Eclipse images are computed in a horizontal coordinate systems, also known as Altitude/azimute system. In this orientation, obserers pespectice is fixed in time and geolocation causing apparent roration of the Sun due to an (changing) angle between observer's zenith and Sun's north. This sngle is known as the parallactic angle. The parallactic angle was verificated against Peater Meadows routine and software *Helio*[1].  

`python eclipse_animation.py 2017-8-21T16:00 2017-8-21T20:00 -100 40.7 0 --dt 5 --wl 171 --odir /path/to/your/directory/pov/ --animation`     
`--animation` creates a .mp4 file. This functionality requres *py-lapse* package [2]    
`--wl` specifies the desired wavelength. Choose `geo` to create POV for uniform eclipse.     
`--srad` spacifies the solar radii for uniform eclipse. Defualt is 1.0. Set it to 1.15, that is inflating the solar radii by 15% to get maximum elcipse of ~0.9. Depending on solar activity.

Example of a POV EUV eclipse at 19.3 nm doe 2017 Eclipse:
![a](https://github.com/aldebaran1/pyEclipse/blob/master/misc/Aug2017_pov.gif)

### Eclipse time series

Compute the eclipse occultation as a function of time for a desired geographic location (glon, glat, galt) and eclipse mode. Choose between SDO AIA wavelengths you downloaded previously or GEOmetricaly uniform sun with adjustable solar radii. The timeseries profile is saved into a netCDF file by default.

`
pyhton mask_time_cli.py 2017-8-21T16:00 2017-8-21T19:45 -100 40.8 0 /path/to/output/directory/mask.nc --altkm 0 --tres 60 --sdodir /path/to/sdoaia/images/ --wl 94 193 211 geo --plot --srad 1.15
`

`--plot` option plots the output in the console  
`--save` option does not save the output to data  
`--wl` takes >1 argument. `--wl 94 193 211 geo` computes 4 profiles in the given order

Example of a time series for August 2017 eclipse for parameters in the above command.
![b](https://github.com/aldebaran1/pyEclipse/blob/master/misc/time_series_2017.png)

### Eclipse mask 2-D / longitude-latitude

Compute a lat/lon eclipse mask at a given altitude and time using `mask_lonlat_cli.py`, which supports both solar-image inputs (`--instrument aia|suvi|eit|xrt`) and the uniform geometric disk approximation (`--wl geo` or `--instrument geo`). Both modes parallelize lat/lon bin calculations across worker processes (`-j` / `--proc`).

Compute a 2D eclipse mask at 18:00UT on 21 August 2017 using a 211A AIA image in `/path/to/sdoaia/`. Output mask is saved as a netCDF file:
`python mask_lonlat_cli.py 2017-8-21T18:00 2017-8-21T18:01 /path/to/output/aiamask/ --imdir /path/to/sdoaia/ --dlon 1 --dlat 1 --wl 211 --altkm 125`
`--dlon, --dlat` arguments set lon and lat resolution in degrees (floats supported).
`--tres` sets the time resolution in minutes between *time1* and *time2*.
`--imdir` (or `--sdodir`) specifies the directory containing the solar FITS images.

For a geometrically symmetric eclipse mask:
`python mask_lonlat_cli.py 2017-8-21T18:00 2017-8-21T18:01 /path/to/output/geomask/ --wl geo --dlon 1 --dlat 1 --sunradii 1.15 --altkm 125`    

Here are two examples:   
SDO AIA 94A Penumbra at 150 km   
![c](https://github.com/aldebaran1/pyEclipse/blob/master/misc/aug2017_aia94A.gif)      
Uniform eclipse with inflated solar radii by 10%    
![d](https://github.com/aldebaran1/pyEclipse/blob/master/misc/Aug2017_geo1.1.gif)      

### Lateral cuts through a penumbra: Lat-alt projection

Compute a 2-D latitude–altitude eclipse cut along a fixed longitude to analyze height dependence (shadow tilt with latitude, spatial irregularities, etc.) using `mask_latalt_cli.py`. Like `mask_lonlat_cli.py`, it supports both solar-image inputs (`--wl 193 --imdir ...`) and geometric disk approximation (`--wl geo --sunradii 1.15`), parallelizes across worker processes (`-j` / `--proc`), writes NetCDF outputs, and optionally saves PNG figures (`--plot`):

`python mask_latalt_cli.py 2024-04-08T18:01 2024-04-08T18:01 -105 /path/to/output/latalt/ --imdir /path/to/sdoaia/ --wl 193 --glat 10 32 --dlat 0.5 --altkm 0 400 --dalt 20 --plot`

For a geometric cut:
`python mask_latalt_cli.py 2024-04-08T18:01 2024-04-08T18:01 -105 /path/to/output/latalt/ --wl geo --sunradii 1.15 --glat 10 32 --dlat 0.5 --altkm 0 400 --dalt 20 --plot`

Here is an example profile:    
![e](https://github.com/aldebaran1/pyEclipse/blob/master/misc/lat_alt_2017.png)

### FISM2 eclipse spectra

The FISM2 pipeline downloads daily solar spectra, applies consolidated
wavelength-dependent eclipse occultation factors (EOFs) to all 1,900 spectral
samples, and integrates the masked spectra into configurable GITM/EUVAC,
TLSM, and WACCMX bins. It writes `FISM_MASKED_YYYYMMDD_HHMMSS.nc4` files.
Masks represent the remaining irradiance: 1 is unobscured and 0 is fully blocked.

The master script is [`fism_for_eclipse.py`](fism_for_eclipse.py). The supported
Python API and CLI are in `src/fism/fism2.py` and `src/fism/cli.py`.

#### Quick start: consolidated EOFs and a FISM2 SAV file

From the repository root, install the package and run the included offline scenario:

```sh
python -m pip install -e .
python test/run_fism2_example.py --overwrite
```

This uses `test/20240408180000_150km_alleof.nc` and
`test/2024/FISM_60sec_2024099_v02_01.sav` to produce and validate
`test/output/FISM_MASKED_20240408_180000.nc4`. The proxy calibration `.sav`
files are installed with the package in `src/fism/input/`; they do not belong
in `test/` or the daily FISM2 archive. The example requires no network access,
uses roughly 1 GiB of RAM, and writes about 45 MiB of output.

For your own consolidated EOF file and cached FISM2 daily SAV, use:

```sh
python fism_for_eclipse.py --yd 20240408 \
  --archive /path/to/FISM_Archive \
  --msk_fl /path/to/20240408180000_150km_alleof.nc \
  --outdir /path/to/output
```

Place the daily SAV at
`/path/to/FISM_Archive/2024/FISM_60sec_2024099_v02_01.sav` for this date.
`--archive` takes the archive directory, not the SAV filename. If the daily
file is missing, the downloader retrieves it from LASP. Keep the consolidated
mask filename in `YYYYMMDDHHMMSS_ALTkm_alleof.nc` form because the CLI reads
its UTC timestamp from the filename. Add `--overwrite` to replace an existing
output. The next sections describe preparation, configuration, and output units.

#### Install and inputs

From the repository root:

```sh
python -m pip install -e .
```

The standard installation includes the FISM2 dependencies: NumPy, SciPy,
netCDF4, PyYAML, and xarray. It can run from this checkout
without importing the solar-image dependencies in `eclipse`.

Supply:

- Wavelength-specific pyEclipse masks, or combined `YYYYMMDDHHMMSS_ALTkm_alleof.nc`
  files with `glat`, `glon`, `sza`, and wavelength variables. Masks are remaining
  irradiance fractions: 1 = unobscured, 0 = fully blocked. The telescope channel
  names are in Angstrom (`94`, `171`, etc.); `X` identifies XRT.
- `best_primary_proxy.sav`, bundled in the package's `src/fism/input/` directory. Its 1,000 `best_primary_tag`
  entries assign EVE/FISM2 channels at indices 60–1059 to telescope proxies.
  This calibration is **not** downloaded from the daily FISM endpoint.
  Relative proxy filenames in YAML resolve against the package input directory;
  an absolute path can select an alternative calibration.
- Daily `ARCHIVE/YEAR/FISM_60sec_YYYYDDD_vNN_NN.sav`. The downloader reuses the
  latest cached version, or obtains the latest available version from LASP.
  Downloads use temporary files, validate the SAV, and publish it atomically.

`best_primary_proxy_fuv.sav` is not required: the supplied branch loaded it
but never used its values. The UV mapping follows the branch's explicit overrides.

#### Process your own EOF masks

Combine existing wavelength maps (one output per timestamp; existing outputs
are skipped, preserving the main checkout's local behavior):

```sh
python consolidate_masks_cli.py /path/to/masks --altkm 150 --odir /path/to/combined
```

Download a day without processing masks:

```sh
python fism_for_eclipse.py --yd 2024099 --archive /path/to/FISM_Archive --download-only
```

Process a day, or select a time with `-T 1800` / `-T 18:00`:

```sh
python fism_for_eclipse.py --yd 20240408 \
  --archive /path/to/FISM_Archive --msk_dir /path/to/combined \
  --outdir /path/to/output
```

Use `--msk_fl /path/to/20240408180000_150km_alleof.nc` to select one file.
The nearest mask must be within five minutes of a requested time. FISM2
uses the first sample at or after the mask time, within 60 seconds (some
2021 samples are offset by three seconds). Dates in a mask directory are
filtered to the requested day. Multiple altitudes at the same timestamp
must be processed separately.

After installation, the command is `fism-for-eclipse`; `python -m fism.cli`
also works. The root script adds its adjacent `src/` directory to the import
path, so `python /path/to/pyEclipse/fism_for_eclipse.py ...` can run directly
from any working directory when the FISM2 dependencies are available.
Default filenames are `FISM_MASKED_YYYYMMDD_HHMMSS.nc4`; use
`--prefix FISM2_MASKED` for the newer Downloads naming convention.
Existing outputs require explicit `--overwrite`.

#### Proxy mapping and output bins

The map uses XRT for indices 0–59 and the EVE calibration for 60–1059.
It retains the Downloads overrides for 131 Å at indices 130–140 and
284/285 Å at 280–290. Above index 1059 the default proxy is 304 Å;
1600 Å overrides indices 1401 onward, and 1700 Å overrides 1651 onward
when those masks are present. Missing XRT falls back to 94 Å with a warning.
Missing UV channels fall back to 304 Å, or 1600 Å for missing 1700 Å.
Core masks absent from the map produce an error instead of silently zeroing
part of the spectrum. The exact map is written as `ProxyChannel`.

Edit `src/fism/cfg/fism_for_eclipse.yml`, or pass a copy via `--config`.
Each start is paired with the end at the **same index**. Input order,
overlaps and duplicates are preserved. `start_wv`/`end_wv` use nm;
`waccmx_*` and `tlsm_*` use Angstrom and are converted to nm.
Additional custom integrations can call:

```python
from fism.fism2 import integrate_bins
binned = integrate_bins(wavelength_nm, spectral_density, [1., 10.], [10., 20.])
```

Ordinary bins select wavelength centers in `[start, end)` and sum spectral
density times 0.1 nm, matching the archive's integration convention. This is
not fractional-edge interpolation. A zero-width line (the supplied TLSM
1215.67 Å entry) uses its nearest FISM2 sample times 0.1 nm. This line is
also contained in the broader 120–125 nm bin; overlapping or duplicate bins
must not be summed as if they partition the spectrum.

The root variables retain the archive names `Lat`, `Lon`, `Wavelengths`,
`msk_irradiance`, `fism2`, `sza`, and `iseclipse`. Full spectra have units
W m-2 nm-1; integrated products have units W m-2. The groups are:

| Group | Masked irradiance | Bins |
| --- | --- | --- |
| `euvac` | `msk_irradiance_gitm` | 59 |
| `sb_tgcm` | `msk_irradiance_tlsm` | 37 |
| `sb_waccm` | `msk_irradiance_waccmx` | 24 |

Each group includes `Start_wavelength`, `End_wavelength`, `EOF`, and the
unmasked binned spectrum `fism2_*`. `EOF` is the masked/unmasked ratio;
a zero unmasked bin gives NaN, not infinity. Source filenames, units,
mask time and selected FISM sample time are recorded. Input masks already
include the horizon; no additional SZA cutoff is imposed. The historical
`iseclipse` flag indicates any partial attenuation and can include the horizon.

#### Archive investigation and numerical changes

Inspected the supplied Box archive:

- `2024/099_new2`: 410 files, with full spectra and separate model products.
- `2024/099`: 82 grouped products, including `FISM_MASKED_20240408_180000.nc4`.
- `2023`: 135 products, including the newer `FISM2_MASKED` names.
- `2021/338`: 67 grouped products; a 05:00 mask uses FISM sample 18003 seconds.

The full spectra have shape `(180, 360, 1900)` and wavelength centers
0.05–189.95 nm. Archive analysis scripts `new3_nc4_output.py` and
`comapre_nc4_sav.py` confirm the group layout, wavelength units and SAV ancestry.
For the 2024 18:00 product, independent integration at four locations
(daylight, eclipse, and night) agreed with all three saved groups to within
3.73e-9 W m-2 using their stored bin edges.

Results are intentionally not bit-identical to every historical output:

- The Downloads working copy changed override boundaries relative to the May
  2025 archive. At sampled eclipse locations, those changes affect indices
  140, 290, 1400, 1650, and 1899. Index 59 now consistently uses XRT,
  fixing the single-sample gap before the EVE mapping.
- Historical independent sorting of starts and ends changed interval pairing.
  This integration honors the configuration's original pairs and order.
- The zero-width TLSM line is explicitly integrated rather than becoming an
  empty bin or inheriting an unrelated end edge after sorting.
- Missing proxy channels now use documented fallbacks or fail clearly,
  rather than silently imposing zero or unattenuated irradiance.

Legacy auxiliary scripts under `src/fism/bin` are retained for historical use;
the validation here covers the supported eclipse CLI and reusable API.

Run automated checks with `python -m pytest -q` from the repository root.

The updated CLI was also run on the complete 2024-04-08 18:00 UTC input grid.
The regenerated product is 47,069,383 bytes, with all 123,120,000 spectral
values finite, nonnegative and bounded by the unmasked spectrum. All three
binned EOF arrays are finite and within [0, 1]; sampled re-integrations match.
The regression suite contains 15 passing tests, including downloader cache,
failed-download cleanup, time selection, proxy mapping, paired bins, NetCDF
output, and mask collection. Downloader network behavior is mocked in tests;
the real-data run used the existing daily SAV cache.

#### Included offline example

The repository's [`test/` scenario](test/README.md) includes a daily FISM2
SAV and a consolidated 150-km EOF mask for 2024-04-08 18:00 UTC copied from Box.
Proxy calibrations are installed with the software package. Run `python test/run_fism2_example.py`
from the repository root to produce and validate
`test/output/FISM_MASKED_20240408_180000.nc4` without network access.

### References
All details are available in the following associated paper. Please cite this software and methodology as:

Mrak, S., Zhu, Q., Deng, Y., Dammasch, I. E., Dominique, M., Hairston, M. R., Nishimura, Y., & Semeter, J. (2022). Modeling Solar Eclipses at Extreme Ultra Violet Wavelengths and the Effects of Nonuniform Eclipse Shadow on the Ionosphere-Thermosphere system. Journal of Geophysical Research: Space Physics, e2022JA031058. https://doi.org/10.1029/2022JA031058


[a] Lemen et al. (2012), Doi:10.1007/s11207-011-9776-8     
[b] Huba nd Drob (2017), Doi:10.1002/2017GL073549    
[c] Mrak et al. (2018), Doi:10.1029/2017GL076771     
[d] Hairston et al. (2018), Doi:10.1029/2018GL077381    
[1] https://www.petermeadows.com/html/parallactic.html    
[2] https://github.com/aldebaran1/pyEclipse/py-lapse.git
