<!--
Wiki-ready Home.md for aldebaran1/pyEclipse.wiki.git.
The media are hosted in the main repository, not the separate Wiki repository.
Publish misc/wiki/ to the main repository's master branch before publishing
this page. The GitHub Wiki must be initialized before its Git repository exists.
-->

# Eclipse Gallery

This gallery summarizes six solar eclipses modeled with **pyEclipse** using
**SDO AIA 193 Angstrom (19.3 nm)** images. Each event includes a global eclipse
animation, a simulated ground-observer view, and a maximum-occultation
trajectory with a filled-contour attenuation envelope.

These are model visualizations, not recordings of the Moon crossing the Sun
from those ground locations. All times below are **UTC**.

[Project repository](https://github.com/aldebaran1/pyEclipse) |
[Installation and methodology](https://github.com/aldebaran1/pyEclipse/blob/master/README.md)

## Eclipse Overview

The input windows in this table describe the trajectory calculations. The
animation windows are listed separately for each event.

| Eclipse | Optical type | Region | Trajectory input window | Masks / track points |
| --- | --- | --- | --- | --- |
| [2017-08-21](#2017-08-21-total-eclipse) | Total | North America | 15:30-21:00 | 67 / 64 |
| [2021-06-10](#2021-06-10-annular-eclipse) | Annular | Arctic | 07:30-12:20 | 59 / 52 |
| [2021-12-04](#2021-12-04-total-eclipse) | Total | Antarctica and the Southern Ocean | 05:00-10:30 | 67 / 52 |
| [2023-10-14](#2023-10-14-annular-eclipse) | Annular | The Americas | 14:00-21:30 | 91 / 73 |
| [2024-04-08](#2024-04-08-total-eclipse) | Total | Mexico, United States, and Canada | 15:00-21:45 | 82 / 64 |
| [2026-08-12](#2026-08-12-total-eclipse) | Total | Greenland, Iceland, and Spain | 14:55-20:30 | 68 / 56 |

## Reading the Figures

- **Global animation:** remaining irradiance fraction, or **EOF**, at **150 km
  altitude**, sampled every **five minutes**. EOF = 1 means unattenuated image
  intensity and EOF = 0 means no remaining intensity. Dark regions can represent
  nighttime as well as eclipse attenuation. Each GIF is 800 x 500 pixels.
- **Observer POV:** the apparent eclipse at **sea level**, near NASA's published
  greatest-eclipse coordinates. The view includes the changing parallactic
  angle and uses a **two-minute cadence**, with a frame and playback pause at
  the modeled closest Sun-Moon alignment. Each GIF is 800 x 800 pixels.
- **Trajectory and penumbra:** the left panel follows the sunlit native-grid
  location with the largest image-weighted attenuation in each mask. The right
  panel shows the **largest attenuation reached at each location over the full
  input window**, not an instantaneous shadow. Only track points and plotted
  envelope values at or above **1% attenuation** are shown.

Attenuation is **1 - EOF**. The trajectory figures use a **1 x 1 degree native
grid**, five-minute samples, and **0.25-degree display interpolation**. The
interpolation does not improve trajectory accuracy. The cyan star marks the
largest sampled attenuation in that sequence.

**EUV attenuation is not optical eclipse magnitude.** The 193 Angstrom emission
comes from an extended, nonuniform corona, so an optically total eclipse need
not block all EUV emission. The 150 km, image-weighted trajectory also need not
coincide with the ground-level geometric centerline or the POV alignment time.

Expand an event to view its media. Each image or animation can be opened at
full size; the POV GIFs in particular can be several megabytes.

## 2017-08-21 Total Eclipse

The North American total eclipse provides a mid-latitude example of a moving
EUV attenuation footprint.

- **Global animation:** 15:30-21:00; 67 frames at 150 km.
- **Ground POV:** 36.967 N, 87.672 W, near Hopkinsville, Kentucky;
  16:35:31-20:11:31; 109 frames. Modeled closest alignment: **18:25:31**.
- **Solar reference:** approximately 18:00:07 for both products.
- **Largest sampled map attenuation:** **81.04%**, at **18:15**, near the native
  grid point **38 N, 92 W**. The extracted track contains 64 points.
- **Location reference:** [NASA eclipse-path table](https://eclipse.gsfc.nasa.gov/SEpath/SEpath2001/SE2017Aug21Tpath.html).

<details>
<summary>View the 2017 map animation, ground POV, and trajectory</summary>

### Global EUV Eclipse

![2017-08-21 AIA 193 Angstrom global eclipse animation at 150 km](https://raw.githubusercontent.com/aldebaran1/pyEclipse/master/misc/wiki/eclipse_20170821_aia193A.gif)

### Simulated Ground POV

![2017-08-21 AIA 193 Angstrom eclipse POV near Hopkinsville](https://raw.githubusercontent.com/aldebaran1/pyEclipse/master/misc/wiki/eclipse_20170821_pov_aia193A.gif)

### Maximum-Occultation Track and Penumbra Envelope

![2017-08-21 AIA 193 Angstrom maximum-occultation track and attenuation envelope](https://raw.githubusercontent.com/aldebaran1/pyEclipse/master/misc/wiki/eclipse_trajectory_20170821_193A_150km.png)

</details>

## 2021-06-10 Annular Eclipse

This Arctic eclipse illustrates a high-latitude trajectory and the difference
between an optical annular eclipse and attenuation of extended coronal emission.

- **Global animation:** 07:30-12:20; 59 frames at 150 km.
- **Ground POV:** 80.815 N, 66.780 W;
  09:15:55-12:09:55; 88 frames. Modeled closest alignment: **10:41:55**.
- **Solar reference:** map metadata records 10:00:06; the POV FITS `DATE-OBS`
  is approximately 10:00:04.84.
- **Largest sampled map attenuation:** **61.99%**, at **10:30**, near the native
  grid point **78 N, 43 W**. The extracted track contains 52 points.
- **Location reference:** [NASA eclipse-path table](https://eclipse.gsfc.nasa.gov/SEpath/SEpath2001/SE2021Jun10Apath.html).

<details>
<summary>View the June 2021 map animation, ground POV, and trajectory</summary>

### Global EUV Eclipse

![2021-06-10 AIA 193 Angstrom Arctic eclipse animation at 150 km](https://raw.githubusercontent.com/aldebaran1/pyEclipse/master/misc/wiki/eclipse_20210610_aia193A.gif)

### Simulated Ground POV

![2021-06-10 AIA 193 Angstrom annular eclipse POV in the Arctic](https://raw.githubusercontent.com/aldebaran1/pyEclipse/master/misc/wiki/eclipse_20210610_pov_aia193A.gif)

### Maximum-Occultation Track and Penumbra Envelope

![2021-06-10 AIA 193 Angstrom maximum-occultation track and attenuation envelope](https://raw.githubusercontent.com/aldebaran1/pyEclipse/master/misc/wiki/eclipse_trajectory_20210610_193A_150km.png)

</details>

## 2021-12-04 Total Eclipse

The Antarctic eclipse provides a southern high-latitude counterpart to the
June 2021 event.

- **Global animation:** 05:00-10:30; 67 frames at 150 km.
- **Ground POV:** 76.783 S, 46.162 W, in the Weddell Sea region;
  06:21:28-08:47:28; 74 frames. Modeled closest alignment: **07:33:28**.
- **Solar references differ:** the maps use the observation near **06:00:05**,
  whereas the POV uses **07:30:05**. They should not be treated as identical
  image-input realizations.
- **Largest sampled map attenuation:** **80.33%**, at **07:35**, near the native
  grid point **79 S, 27 W**. The extracted track contains 52 points.
- **Location reference:** [NASA eclipse-path table](https://eclipse.gsfc.nasa.gov/SEpath/SEpath2001/SE2021Dec04Tpath.html).

<details>
<summary>View the December 2021 map animation, ground POV, and trajectory</summary>

### Global EUV Eclipse

![2021-12-04 AIA 193 Angstrom Antarctic eclipse animation at 150 km](https://raw.githubusercontent.com/aldebaran1/pyEclipse/master/misc/wiki/eclipse_20211204_aia193A.gif)

### Simulated Ground POV

![2021-12-04 AIA 193 Angstrom total eclipse POV near Antarctica](https://raw.githubusercontent.com/aldebaran1/pyEclipse/master/misc/wiki/eclipse_20211204_pov_aia193A.gif)

### Maximum-Occultation Track and Penumbra Envelope

![2021-12-04 AIA 193 Angstrom maximum-occultation track and attenuation envelope](https://raw.githubusercontent.com/aldebaran1/pyEclipse/master/misc/wiki/eclipse_trajectory_20211204_193A_150km.png)

</details>

## 2023-10-14 Annular Eclipse

The annular eclipse over the Americas demonstrates how solar structure affects
the modeled EUV attenuation along the path.

- **Global animation:** 14:00-21:30; 91 frames at 150 km.
- **Ground POV:** 11.370 N, 83.102 W, in the Caribbean Sea;
  15:53:28-20:05:28; 127 frames. Modeled closest alignment: **17:59:28**.
- **Solar reference:** approximately 18:00:05 for both products.
- **Largest sampled map attenuation:** **65.71%**, at **18:05**, near the native
  grid point **10 N, 85 W**. The extracted track contains 73 points.
- **Location reference:** [NASA eclipse-path table](https://eclipse.gsfc.nasa.gov/SEpath/SEpath2001/SE2023Oct14Apath.html).

<details>
<summary>View the 2023 map animation, ground POV, and trajectory</summary>

### Global EUV Eclipse

![2023-10-14 AIA 193 Angstrom annular eclipse animation at 150 km](https://raw.githubusercontent.com/aldebaran1/pyEclipse/master/misc/wiki/eclipse_20231014_aia193A.gif)

### Simulated Ground POV

![2023-10-14 AIA 193 Angstrom annular eclipse POV in the Caribbean](https://raw.githubusercontent.com/aldebaran1/pyEclipse/master/misc/wiki/eclipse_20231014_pov_aia193A.gif)

### Maximum-Occultation Track and Penumbra Envelope

![2023-10-14 AIA 193 Angstrom maximum-occultation track and attenuation envelope](https://raw.githubusercontent.com/aldebaran1/pyEclipse/master/misc/wiki/eclipse_trajectory_20231014_193A_150km.png)

</details>

## 2024-04-08 Total Eclipse

This North American eclipse is illustrated with the same 193 Angstrom channel
used throughout the gallery, independently of the repository's 304 Angstrom
AIA/SUVI comparison example.

- **Global animation:** 15:00-21:45; 82 frames at 150 km.
- **Ground POV:** 25.287 N, 104.138 W, in northern Mexico;
  16:39:16-19:59:16; 101 frames. Modeled closest alignment: **18:17:16**.
- **Solar reference:** approximately 19:00:05 for both products.
- **Largest sampled map attenuation:** **84.33%**, at **18:25**, near the native
  grid point **27 N, 102 W**. The extracted track contains 64 points.
- **Location reference:** [NASA eclipse-path table](https://eclipse.gsfc.nasa.gov/SEpath/SEpath2001/SE2024Apr08Tpath.html).

<details>
<summary>View the 2024 map animation, ground POV, and trajectory</summary>

### Global EUV Eclipse

![2024-04-08 AIA 193 Angstrom North American eclipse animation at 150 km](https://raw.githubusercontent.com/aldebaran1/pyEclipse/master/misc/wiki/eclipse_20240408_aia193A.gif)

### Simulated Ground POV

![2024-04-08 AIA 193 Angstrom total eclipse POV in Mexico](https://raw.githubusercontent.com/aldebaran1/pyEclipse/master/misc/wiki/eclipse_20240408_pov_aia193A.gif)

### Maximum-Occultation Track and Penumbra Envelope

![2024-04-08 AIA 193 Angstrom maximum-occultation track and attenuation envelope](https://raw.githubusercontent.com/aldebaran1/pyEclipse/master/misc/wiki/eclipse_trajectory_20240408_193A_150km.png)

</details>

## 2026-08-12 Total Eclipse

The North Atlantic eclipse shows the attenuation footprint crossing the
Greenland-Iceland-Europe sector.

- **Global animation:** 14:55-20:15; 65 frames at 150 km.
- **Ground POV:** 65.225 N, 25.228 W, west of Iceland;
  16:23:51-19:05:51; 82 frames. Modeled closest alignment: **17:45:51**.
- **Solar reference:** approximately 18:00:05 for both products.
- **Largest sampled map attenuation:** **78.16%**, at **17:50**, near the native
  grid point **62 N, 30 W**. The extracted track contains 56 points.
- **Coverage note:** the trajectory uses 68 masks through **20:30**, including
  three later masks that are not present in the 65-frame map GIF.
- **Location reference:** [NASA eclipse-path table](https://eclipse.gsfc.nasa.gov/SEpath/SEpath2001/SE2026Aug12Tpath.html).

<details>
<summary>View the 2026 map animation, ground POV, and trajectory</summary>

### Global EUV Eclipse

![2026-08-12 AIA 193 Angstrom North Atlantic eclipse animation at 150 km](https://raw.githubusercontent.com/aldebaran1/pyEclipse/master/misc/wiki/eclipse_20260812_aia193A.gif)

### Simulated Ground POV

![2026-08-12 AIA 193 Angstrom total eclipse POV west of Iceland](https://raw.githubusercontent.com/aldebaran1/pyEclipse/master/misc/wiki/eclipse_20260812_pov_aia193A.gif)

### Maximum-Occultation Track and Penumbra Envelope

![2026-08-12 AIA 193 Angstrom maximum-occultation track and attenuation envelope](https://raw.githubusercontent.com/aldebaran1/pyEclipse/master/misc/wiki/eclipse_trajectory_20260812_193A_150km.png)

</details>

## Provenance and Limitations

- The 2017 global masks were recomputed with the updated solar-north and signed
  parallactic-angle implementation. The other global GIFs visualize existing
  archived masks. Their source processing versions and image preprocessing can
  differ; rendering an animation does not update those underlying calculations.
- The trajectory PNGs were derived from the available 193 Angstrom mask series
  with `eclipse_trajectory.py`. Nighttime and nonfinite samples are excluded.
  The envelope uses unrounded native-grid minima; locations never observed in
  daylight remain missing rather than being labeled as eclipsed.
- Each animation uses a fixed solar reference image for that sequence. The POV
  movies include observer-dependent apparent rotation, but do not model the
  intrinsic evolution of the corona during the animation.
- The map and POV observer altitudes differ: **150 km versus sea level**. Their
  peaks, apparent paths, and eclipse durations should not be equated directly.
- POV observer coordinates are approximate greatest-eclipse locations from the
  linked NASA tables. The reported POV alignment times are calculated for those
  locations and need not exactly equal a catalog's global greatest-eclipse time.
- Playback is accelerated and includes pauses; GIF playback duration is not
  eclipse duration. The trajectory's filled contours are a maximum-over-time
  footprint, not the penumbra at any one instant.

## Code and Data

The media are stored in the main repository's
[`misc/wiki/` directory](https://github.com/aldebaran1/pyEclipse/tree/master/misc/wiki).
Relevant programs are:

- [`mask_lonlat_cli.py`](https://github.com/aldebaran1/pyEclipse/blob/master/mask_lonlat_cli.py): compute wavelength-dependent longitude/latitude masks.
- [`eclipse_pov_animation.py`](https://github.com/aldebaran1/pyEclipse/blob/master/eclipse_pov_animation.py): generate observer-view frames.
- [`eclipse_trajectory.py`](https://github.com/aldebaran1/pyEclipse/blob/master/eclipse_trajectory.py): extract per-time maxima and the attenuation envelope.

GIFs were assembled from rendered PNG frames. Raw FITS images, NetCDF masks,
and intermediate frames are not embedded in this page. Local trajectory
NetCDF/CSV products and the batch summary are generated under
`test/trajectory/`; those outputs are not committed with the gallery images.

## Credits

Solar observations: **NASA/SDO AIA**. Eclipse-path predictions and location
references: **Fred Espenak, NASA's Goddard Space Flight Center**. Maps use
Natural Earth coastlines rendered with Cartopy. Software, methodology, and
citation details are provided in the
[project README](https://github.com/aldebaran1/pyEclipse/blob/master/README.md).
