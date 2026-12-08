# FISM2 eclipse spectra

The FISM2 addition imports the `gromeonimo/pyEclipse` history through
`de10a99`, including the processing changes in the supplied Downloads
working copy. The supported pipeline is now in `pyFISM.fism2` and
`pyFISM.cli`; the master script is `fism_for_eclipse.py` at the repository root.
The importable packages live in `src/eclipse/` and `src/pyFISM/`; the
public import names `eclipse` and `pyFISM` are unchanged. Auxiliary TLSM conversion scripts and their reference inputs
are retained from that branch.

## Install and inputs

From the repository root:

```sh
python -m pip install -e '.[fism2]'
```

The FISM pipeline needs NumPy, SciPy, netCDF4 and PyYAML. Combining the
individual pyEclipse masks also needs xarray. It can run from this checkout
without importing the solar-image dependencies in `eclipse`.

Supply:

- Wavelength-specific pyEclipse masks, or combined `YYYYMMDDHHMMSS_ALTkm_alleof.nc`
  files with `glat`, `glon`, `sza`, and wavelength variables. Masks are remaining
  irradiance fractions: 1 = unobscured, 0 = fully blocked. The telescope channel
  names are in Angstrom (`94`, `171`, etc.); `X` identifies XRT.
- `best_primary_proxy.sav` in the archive root. Its 1,000 `best_primary_tag`
  entries assign EVE/FISM2 channels at indices 60–1059 to telescope proxies.
  This calibration is **not** downloaded from the daily FISM endpoint.
- Daily `ARCHIVE/YEAR/FISM_60sec_YYYYDDD_vNN_NN.sav`. The downloader reuses the
  latest cached version, or obtains the latest available version from LASP.
  Downloads use temporary files, validate the SAV, and publish it atomically.

`best_primary_proxy_fuv.sav` is not required: the supplied branch loaded it
but never used its values. The UV mapping follows the branch's explicit overrides.

## Run

Combine existing wavelength maps (one output per timestamp; existing outputs
are skipped, preserving the main checkout's local behavior):

```sh
python mask_to_fism2_input.py /path/to/masks --altkm 150 --odir /path/to/combined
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

After installation, the command is `fism-for-eclipse`; `python -m pyFISM.cli`
also works. The root script adds its adjacent `src/` directory to the import
path, so `python /path/to/pyEclipse/fism_for_eclipse.py ...` can run directly
from any working directory when the FISM2 dependencies are available.
Default filenames are `FISM_MASKED_YYYYMMDD_HHMMSS.nc4`; use
`--prefix FISM2_MASKED` for the newer Downloads naming convention.
Existing outputs require explicit `--overwrite`.

## Proxy mapping and output bins

The map uses XRT for indices 0–59 and the EVE calibration for 60–1059.
It retains the Downloads overrides for 131 Å at indices 130–140 and
284/285 Å at 280–290. Above index 1059 the default proxy is 304 Å;
1600 Å overrides indices 1401 onward, and 1700 Å overrides 1651 onward
when those masks are present. Missing XRT falls back to 94 Å with a warning.
Missing UV channels fall back to 304 Å, or 1600 Å for missing 1700 Å.
Core masks absent from the map produce an error instead of silently zeroing
part of the spectrum. The exact map is written as `ProxyChannel`.

Edit `src/pyFISM/cfg/fism_for_eclipse.yml`, or pass a copy via `--config`.
Each start is paired with the end at the **same index**. Input order,
overlaps and duplicates are preserved. `start_wv`/`end_wv` use nm;
`waccmx_*` and `tlsm_*` use Angstrom and are converted to nm.
Additional custom integrations can call:

```python
from pyFISM.fism2 import integrate_bins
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

## Archive investigation and numerical changes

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

Legacy auxiliary scripts under `src/pyFISM/bin` are retained for historical use;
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

## Included offline example

The repository's [`test/` scenario](../test/README.md) includes a daily FISM2
SAV, a consolidated 150-km EOF mask for 2024-04-08 18:00 UTC, and the required
proxy calibration copied from Box. Run `python test/run_fism2_example.py`
from the repository root to produce and validate
`test/output/FISM_MASKED_20240408_180000.nc4` without network access.
