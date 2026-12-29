# TLSM Python Conversion

This directory contains a Python conversion of the TLSM software originally
written in IDL and distributed by NCAR's High Altitude Observatory (HAO):

- [Original IDL programs](https://download.hao.ucar.edu/pub/lqian/tlsm/idl/)
- [Original input and reference files](https://download.hao.ucar.edu/pub/lqian/tlsm/idl/input/)
- [Original main program, `tlsm.pro`](https://download.hao.ucar.edu/pub/lqian/tlsm/idl/tlsm.pro)

The Python version retains the original spectral-conversion approach and adds
historical pyEclipse adapters for FISM2 spectra and eclipse products. These
adapters are extensions to the IDL workflow, not necessarily part of the
original distribution.

## Purpose

TLSM converts solar spectra to a selected low-resolution binning scheme for
NCAR thermosphere models. It does more than sum irradiance over wavelength
intervals: some model bins cover the same wavelength interval but represent
different N2 absorption-cross-section ranges.

The conversion follows this sequence:

1. Read the spectrum and convert to common internal units: wavelength in
   Angstrom and photon flux in photons cm^-2 s^-1.
2. Rebin to the intermediate wavelength scheme in `input/nm_bins.txt`.
3. Redistribute flux using the Hinteregger reference spectrum, particularly
   over 100-1000 Angstrom, where finer structure is needed for cross-section
   grouping. This is reference-based reconstruction, not a new measurement of
   fine spectral structure.
4. Aggregate the reconstructed spectrum into the selected model bins, including
   cross-section-based logical bins in the 650-975 Angstrom region.
5. Write the converted spectrum to NetCDF.

## Layout

```text
tlsm/
    bin/
        tlsm.py                  Original-style spectrum conversion driver
        tlsm_fism2.py            Historical gridded FISM2-Eclipse adapter
        downSample_to_GITM.py    Historical FISM2-to-GITM conversion driver
    cfg/
        fism_for_eclipse.config  Historical INI configuration
    input/                      Reference tables and example spectra
    lib/
        utils.py                Conversion, rebinning, and NetCDF functions
```

## Installation

From the pyEclipse repository root:

```sh
python -m pip install -e ".[tlsm]"
```

This installs pyEclipse and the optional `wget` dependency used by the legacy
download helper. IDL is not required to import or run the Python programs.

## Usage

Run these commands from the repository root after installation.

### Convert a TIMED/SEE Spectrum

The default target-bin file, `low_bins.txt`, is **not bundled** in this checkout.
It is available in the original distribution:

<https://download.hao.ucar.edu/pub/lqian/tlsm/idl/input/low_bins.txt>

Supply its local path explicitly:

```sh
python -m fism.tlsm.bin.tlsm \
    --solar_file /path/to/see__L3_merged_2009316_010.ncdf \
    --bin_file /path/to/low_bins.txt \
    --verbose 1
```

A TIMED/SEE example is bundled in this directory's `input/` folder. The writer
creates `<input-stem>_<number-of-bins>_py.nc` beside the input spectrum. The
input directory must be writable, and an existing output with that name is
replaced.

### Convert Historical FISM2-Eclipse Products

```sh
python -m fism.tlsm.bin.tlsm_fism2 \
    --indir /path/to/historical/products \
    --filepatt 'FISM_MASKED_*.nc4' \
    --bin_file /path/to/low_bins.txt \
    --verbose 1
```

This adapter expects the historical root-level NetCDF variable and dimension
layout, including `nLat`, `nLon`, `Wavelengths`, `fism2`, and `msk_irradiance`.
Its outputs use the `_TLSM_EOF` filename suffix and are written beside their
inputs. Compatibility with arbitrary NetCDF files or newer grouped output
formats should not be assumed.

Inspect the additional historical GITM driver with:

```sh
python -m fism.tlsm.bin.downSample_to_GITM --help
```

That driver currently defaults to the package-level YAML configuration in
`src/fism/cfg/`, not the historical INI file retained here. Its archive paths
and other scenario-specific settings must be reviewed before use.

## Functions and Resources

Import the conversion functions from:

```python
from fism.tlsm.lib import utils
```

The main sequence is `get_spectra()`, `hi_to_nm()`, `nm_to_hs()`, `rebin()`,
and `put_spectra()`. Functions accepting a base path expect the TLSM directory
containing `input/`; the bundled drivers supply that path automatically.

| Resource | Purpose |
| --- | --- |
| `nm_bins.txt` | Intermediate wavelength-bin definitions |
| `sc21refw.dat` | Hinteregger reference solar spectrum |
| `phfenn.tab`, `henken.tab` | Absorption-cross-section tables used by `rebin()` |
| `see__L3_merged_2009316_010.ncdf` | TIMED/SEE example spectrum |
| `see__L3_merged_2009316_010_37_py.nc` | Retained example converted product |
| `eve2008_min.dat` | Retained solar-minimum reference dataset; no current Python caller |
| `best_primary_proxy_fuv.sav` | Retained FUV proxy-selection table; not used by the current conversion pipeline |

The FUV SAV contains `sol_wv` and `best_primary_tag_fuv`, but no definitions
linking its proxy IDs 1, 2, and 3 to physical channels. Do not assume these IDs
identify AIA 1600/1700 Angstrom channels.

## Relationship to Current FISM2-Eclipse

The supported EOF-to-NetCDF workflow uses `fism.fism2` and `fism.cli`, while
the satellite API is `fism.utils.estimate_fism2_eclipse_irradiance()`. Those
paths operate directly on the native FISM2 spectrum and do not call these
historical conversion functions.

In particular, direct integration into configured wavelength intervals is not
equivalent to TLSM's reference-based redistribution and cross-section-dependent
logical bins, even when the outputs use similar model or group names.

## Validation Status

From the repository root:

```sh
python -m pytest test/test_fism2_config.py -q
```

These regression checks verify relocated resource availability, bin-table
reading, FUV SAV structure, and separation from the active FISM2 API. The
relocated drivers also support `--help`. These checks do **not** establish
numerical equivalence to the original IDL implementation or validate every
historical file format. Compare against trusted IDL outputs before using the
Python conversion for a new scientific analysis.
