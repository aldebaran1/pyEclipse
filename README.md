# pyEclipse

:copyright: [2026] The Johns Hopkins University Applied Physics Laboratory LLC

[![DOI](https://zenodo.org/badge/362197547.svg)](https://zenodo.org/badge/latestdoi/362197547)

This model was supported by NSF AGS-13019141 and by NASA grant 80NSSC22K0324. 
The new addiotn to the v0.2.0 release was supported by AFOSR FA9550-24-1-0013, NSF AGS-2412295, NASA grants 80NSSC24K1268 and 80NSSC19K0773.


PyEclipse is a pythonic software framework for computing solar eclipses. The unique feature of this framework is a computation of eclipse penumbra at wavelengths captured by solar telescopes at various wavelengths. Momentarily, we interface with Virtual Solar Observatory, using SunPy library, to retrieve Solar Dynamics Observatory (SDO) Atmospheric Imaging Assembly (AIA) images at Extreme UltraViolet (EUV) Wavelengths. SDO AIA images are high-resolution (4096x4096) and high cadence (1 minute per wavelength). SunPy.Fido can be used to download SOHO EIT images, but the current version of this software is not optimized to deal with EIT's poor SNR images. We instead prefer GOES SUVI L1b images that are downloaded from the new NOAA NCEI AWS S3 bucket. Additional processing is included that genreates better "proxy L2" SUVI images with imporved SNR. Hinode XRT reader is supported, however, the XRT composite images can be acquired manually by reaching out to Harvard CfA, POC is Katherine Reeves.
[Other telescopes can be added to the package, for instance, \, GOES SXI, as long as they are provided the metadata described below]*   

### How To Cite

For the use of software:
- Sebastijan Mrak, & gromeo. (2026). aldebaran1/pyEclipse: FISM2-Eclipse (Version v0.2.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25735249
For refernce to eclipse masks:
- Mrak, S., Zhu, Q., Deng, Y., Dammasch, I. E., Dominique, M., Hairston, M. R., Nishimura, Y., & Semeter, J. (2022). Modeling Solar Eclipses at Extreme Ultra Violet Wavelengths and the Effects of Nonuniform Eclipse Shadow on the Ionosphere-Thermosphere system. Journal of Geophysical Research: Space Physics, e2022JA031058. https://doi.org/10.1029/2022JA031058
For reference to FISM2-Eclipse Irradiance:
- Mrak, S., Aryal, S., Cantrall, C. E., Chamberlin, P. C., Evans, J. S., & Eastes, R. W. (2026). Quantifying the 14 October 2023 Solar Eclipse Impacts on the Thermospheric Column O/N 2 Observations. Journal of Geophysical Research: Space Physics, 131(12). https://doi.org/10.1029/2026JA035562

### Input data

SDO AIA EUV telescope images coronal (and chromosphere) emissions at: 
- 94A (Angstrom, 10 A = 1 nm)
- 131A
- 171A
- 193A
- 211A
- 304A
- 335A    
- 1600 A (continuum line from the photosphere/transition region)
- 1700 A (continuum line from the photosphere/transition region)
For more information about these coronal lines refer to [1]. The original works used NOVAS Fortran routines developed by Douglas Drob (NRL). The results wee published in Geophysical Research Letters [2,3,4]. This software framework is purely Pythonic, all NOVAS Fortran routines are re-written in Python. The 2-D maps take a long time to compute, so the tedious *for*-loops are parallelized with `concurrent.futures.ThreadPoolExecutor()`.

GOES-R SUVI telescope images coronal emissions at:
- 94A
- 131A
- 171A
- 195A
- 284A
- 304A

SUVI downloads use the public NOAA GOES AWS S3 buckets to retrieve Level-1b
data. `download_solar_images_cli.py` searches GOES-16 through GOES-19, selects the nearest
requested wavelength, and downloads ten consecutive images.
`--instrument suvi16` restricts the search to GOES-16. For example, use
`--instrument suvi --wl 304`.

If `aws` is available on `PATH`, the downloader uses unsigned AWS CLI commands.
Otherwise it automatically uses Python's standard library to list the same
public S3 buckets over HTTPS, including paginated results, and stream the FITS
files to disk. Neither path requires AWS credentials, and the Python fallback
requires no AWS CLI, SDK, or additional Python dependencies. Existing files are
reused; failed native downloads remove their temporary files rather than
leaving incomplete FITS files in the cache.

When loading a SUVI directory, `eio.load(..., instrument='suvi', time=...)`
combines the ten available images nearest the requested time (`--imtime` in
`mask_lonlat_cli.py`), using each file's `DATE-OBS` header. Selection considers
both earlier and later observations without a fixed ten-minute cutoff and
filters by wavelength and, when specified, GOES satellite number. If fewer
than ten matching images exist, all available matches are used. Metadata comes
from the closest image. The images are combined with a pixelwise temporal
median (`np.nanmedian(..., axis=0)`), followed by one 3x3 median-filter pass
and solar-north rotation. No radius-based mask, annular background estimate,
or off-disk rejection condition is applied.

The final percentile cutoff defaults to **10** and is measured from finite
positive filtered pixels so zero padding does not dominate its value.
Set `bottom_percentile` in `eio.load()` or
`--suvi-percentile` in the lon/lat and time-mask CLIs to override it. Disable
median filtering with `suvi_filter=False` and percentile rejection with
`bottom_percentile=0`. Metadata records `suvi_reduction`, `suvi_image_count`,
the percentile cutoff, and the fraction of flux removed by thresholding.
A temporal median reduces sensitivity to outlier exposures but is not a
stray-light calibration or a replacement for exposure-quality screening.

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

AIA downloads are validated before success is reported: stored FITS checksums
(when present), image decompression, wavelength, and usable pixel data are
checked. Output includes the actual image dimensions, file size, compression,
and any nonzero `QUALITY` flags. Quality flags need inspection but do not by
themselves mean that a FITS file is corrupt. File size alone is not a validity
test: Rice-compressed 94 A data and resampled images can be much smaller than
other AIA files. Use `--overwrite` to replace an invalid cached download, for
example:

```sh
python download_solar_images_cli.py 2026-08-12T18:00 2026-08-12T18:00 --wl 94 --odir test/sdo/ --jsoc-email your.name@email.com --overwrite
```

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
script is `fism2-eclipse_cli.py` in the repository root.

Runtime dependencies are listed in `requirements.txt` and loaded by
`pyproject.toml`. This includes Cartopy and `cartomap` for `nc2png_cli.py`.
`cartomap` is installed from a pinned GitHub revision providing its 0.5.0 API;
the older PyPI release is not used. Git must be available during installation.

Optional features can be installed separately:

| Command | Additional dependencies and purpose |
| --- | --- |
| `python -m pip install -e ".[video]"` | OpenCV for `eclipse_mask_animpation.py` and `eclipse_pov_animation.py --animation` |
| `python -m pip install -e ".[tlsm]"` | Python `wget` for historical TLSM downloads |
| `python -m pip install -e ".[geomagnetic]"` | `apexpy`, `scikit-image`, and `igrf` for geomagnetic/conjugate mapping scripts |
| `python -m pip install -e ".[dev]"` | `pytest` and Ruff |
| `python -m pip install -e ".[all]"` | All optional features above |

The geomagnetic packages can require a Fortran compiler or other native build
tools. SUVI acquisition can optionally use the separately installed
[AWS CLI](https://docs.aws.amazon.com/cli/latest/userguide/getting-started-install.html)
on `PATH`; without it, native Python HTTPS is used automatically. No AWS
credentials are needed for the public NOAA buckets. Cartopy
may download Natural Earth map data on first use.

Import the functionalities in your python codes as   
`from eclipse import utils,eio`

### Eclipse -- Observer's Point of View:

Compute the visual eclipse transion for an observer's geolocation: *glon, glat, galt*. The Eclipse POV can be computed using SDO AIA images or assuming a uniform Sun with adjustable solar radii. POV Eclipse images are computed in a horizontal coordinate systems, also known as Altitude/azimute system. In this orientation, obserers pespectice is fixed in time and geolocation causing apparent roration of the Sun due to an (changing) angle between observer's zenith and Sun's north. This sngle is known as the parallactic angle. The parallactic angle was verificated against Peater Meadows routine and software *Helio*[5].  

`python eclipse_pov_animation.py 2017-8-21T16:00 2017-8-21T20:00 -100 40.7 0 --dt 5 --wl 171 --odir /path/to/your/directory/pov/ --animation`
`--animation` creates an MP4 file using `eclipse_mask_animpation.py` and OpenCV (`python -m pip install -e ".[video]"`).
`--wl` specifies the desired wavelength. Choose `geo` to create POV for uniform eclipse.     
`--srad` spacifies the solar radii for uniform eclipse. Defualt is 1.0. Set it to 1.15, that is inflating the solar radii by 15% to get maximum elcipse of ~0.9. Depending on solar activity.

Example of a POV EUV eclipse at 19.3 nm doe 2017 Eclipse:
![a](https://github.com/aldebaran1/pyEclipse/blob/master/misc/Aug2017_pov.gif)

### Eclipse time series

Compute the eclipse occultation as a function of time for a desired geographic location (glon, glat, galt) and eclipse mode. Choose between SDO AIA wavelengths you downloaded previously or GEOmetricaly uniform sun with adjustable solar radii. The timeseries profile is saved into a netCDF file by default.

```sh
python mask_time_cli.py 2017-8-21T16:00 2017-8-21T19:45 -100 40.8 /path/to/output/directory/ --altkm 0 --tres 60 --imdir /path/to/sdoaia/images/ --wl 94 193 211 geo --plot --srad 1.15
```

`--plot` option plots the output in the console  
`--save` option does not save the output to data  
`--wl` accepts one or more arguments. `--wl 94 193 211 geo` computes 4 profiles in the given order.
`--instrument aia` or `--instrument suvi` selects the image source, and
`--imtime` selects the source-image time independently of the modeled times.
Saved channel values are remaining irradiance fractions (EOF); eclipse
attenuation is `1 - EOF`, not geometric eclipse magnitude.

Run `python test/test_mask_time_comparison.py` for a matched AIA/SUVI 304 A
comparison at the 2024-04-08 greatest-eclipse location. It reuses cached FITS
images, downloads only missing inputs, runs both time-series CLIs, and saves
the comparison PNG and NetCDF under `test/output/aia_suvi_time/`. If the AIA
image is missing, supply `--jsoc-email` or set `JSOC_EMAIL`.

Example of a time series for August 2017 eclipse for parameters in the above command.
![b](https://github.com/aldebaran1/pyEclipse/blob/master/misc/time_series_2017.png)

#### AIA Versus SUVI at 304 A

The figure below compares the loaded, solar-north-up **SDO AIA** and
**GOES-16 SUVI** 304 A images and their modeled eclipse attenuation on
2024-04-08. Both calculations use the same observer at **25.286667 N,
104.138333 W, sea level**, sampled every **30 seconds**.

![AIA and SUVI 304 A input images, eclipse attenuation, and their difference](misc/sdo_suvi_comp_304A.png)

Panels **A-B** show the input images on the same angular field of view, with
independent square-root intensity scales for visibility; gray outside the AIA
footprint is not observed data. AIA uses a single image, while SUVI uses the
pixelwise temporal median of the ten nearest images, one 3x3 spatial median
filter, and a **10th-percentile cutoff over finite positive pixels**. No
radius-based mask is applied.

Panel **C** shows the resulting attenuation (`1 - EOF`) computed from the
unscaled full-frame images, and panel **D** shows AIA minus SUVI in percentage
points. Peak attenuation is **94.49% for AIA** and **96.10% for SUVI**, both at
18:17:30 UTC on this sampling grid. The maximum difference over the time series
is **1.62 percentage points**. This illustrates the impact of image selection
and processing; it is not an absolute cross-calibration of the instruments.

Reproduce the figure from the repository root (cached FITS inputs are reused):

```sh
python test/test_mask_time_comparison.py --suvi-percentile 10 --figure misc/sdo_suvi_comp_304A.png
```

### Eclipse mask 2-D / longitude-latitude

Compute a lat/lon eclipse mask at a given altitude and time using `mask_lonlat_cli.py`, which supports both solar-image inputs (`--instrument aia|suvi|eit|xrt`) and the uniform geometric disk approximation (`--wl geo` or `--instrument geo`). Both modes parallelize lat/lon bin calculations across worker processes (`-j` / `--proc`).

Compute a 2D eclipse mask at 18:00UT on 21 August 2017 using a 211A AIA image in `/path/to/sdoaia/`. Output mask is saved as a netCDF file:
`python mask_lonlat_cli.py 2017-8-21T18:00 2017-8-21T18:01 /path/to/output/aiamask/ --imdir /path/to/sdoaia/ --dlon 1 --dlat 1 --wl 211 --altkm 125`
`--dlon, --dlat` arguments set lon and lat resolution in degrees (floats supported).
`--tres` sets the time resolution in minutes between *time1* and *time2*.
`--imdir` specifies the directory containing the solar FITS images.
`--imtime` selects the solar-image timestamp independently of the mask times;
if omitted, it defaults to the first mask timestamp.
If omitted, `mask_lonlat_cli.py` reads `defaults.sdofolder` from the installed
`src/fism/cfg/fism_for_eclipse.yml`, independently of the working directory.
Set it to an absolute solar-image path, or select your own YAML with `--config`.
The bundled value is unset, so image mode requires a configured path or
`--imdir`. Geometric mode does not read this configuration.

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

The master script is [`fism2-eclipse_cli.py`](fism2-eclipse_cli.py). The supported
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
file is installed with the package in `src/fism/cfg/`; it does not belong
in `test/` or the daily FISM2 archive. The example requires no network access,
uses roughly 1 GiB of RAM, and writes about 45 MiB of output.

For your own consolidated EOF file and cached FISM2 daily SAV, use:

```sh
python fism2-eclipse_cli.py --yd 20240408 \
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
- `best_primary_proxy.sav`, bundled in the package's `src/fism/cfg/` directory. Its 1,000 `best_primary_tag`
  entries assign EVE/FISM2 channels at indices 60–1059 to telescope proxies.
  This calibration is **not** downloaded from the daily FISM endpoint.
  Relative proxy filenames in YAML resolve against the package cfg directory;
  an absolute path can select an alternative calibration.
- Daily `ARCHIVE/YEAR/FISM_60sec_YYYYDDD_vNN_NN.sav`. The downloader reuses the
  latest cached version, or obtains the latest available version from LASP.
  Downloads use temporary files, validate the SAV, and publish it atomically.

The UV mapping follows explicit channel overrides rather than the FUV proxy
calibration. `src/fism/tlsm/input/best_primary_proxy_fuv.sav` is bundled for reference:
it contains `sol_wv` (6,501 samples from 115 to 310, spaced by 0.03) and
`best_primary_tag_fuv` (proxy IDs 1, 2, and 3). The file does not define the
proxy IDs' channel names, so these tags are not currently applied to EOFs.

#### Historical spectral conversion

The older TIMED/SEE, Hinteregger reconstruction, and cross-section-based
rebinning code is isolated in `src/fism/tlsm/`. Its functions are available from
`fism.tlsm.lib.utils`, its scripts are in `tlsm/bin/`, and its reference data
and INI configuration are in
`tlsm/input/` and `tlsm/cfg/`. Install `python -m pip install -e ".[tlsm]"` to
include its legacy download dependency. These scripts still require their own
input spectra and target bin definitions; the historical default
`low_bins.txt` is not bundled, so supply `--bin_file` explicitly.

The supported FISM2-EOF-to-NetCDF workflow does not import these legacy
utilities. Its configuration remains in `src/fism/cfg/`, and its required
calibration is in `src/fism/cfg/best_primary_proxy.sav`. The satellite
API is available at `fism.utils.estimate_fism2_eclipse_irradiance`.

#### Process your own EOF masks

Combine existing wavelength maps (one output per timestamp; existing outputs
are skipped, preserving the main checkout's local behavior):

```sh
python consolidate_masks_cli.py /path/to/masks --altkm 150 --odir /path/to/combined
```

Download a day without processing masks:

```sh
python fism2-eclipse_cli.py --yd 2024099 --archive /path/to/FISM_Archive --download-only
```

Process a day, or select a time with `-T 1800` / `-T 18:00`:

```sh
python fism2-eclipse_cli.py --yd 20240408 \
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
path, so `python /path/to/pyEclipse/fism2-eclipse_cli.py ...` can run directly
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

#### Included offline example

The repository's [`test/` scenario](test/README.md) includes a daily FISM2
SAV and a consolidated 150-km EOF mask for 2024-04-08 18:00 UTC copied from Box.
Proxy calibrations are installed with the software package. Run `python test/run_fism2_example.py`
from the repository root to produce and validate
`test/output/FISM_MASKED_20240408_180000.nc4` without network access.

### References
All details are available in the following associated paper. Please cite this software and methodology as:

[1] Lemen et al. (2012), Doi:10.1007/s11207-011-9776-8     
[2] Huba nd Drob (2017), Doi:10.1002/2017GL073549    
[3] Mrak et al. (2018), Doi:10.1029/2017GL076771     
[4] Hairston et al. (2018), Doi:10.1029/2018GL077381    
[5] https://www.petermeadows.com/html/parallactic.html    
