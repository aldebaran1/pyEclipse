# Offline FISM2 eclipse example

This scenario uses the 8 April 2024 eclipse at **18:00 UTC**, with a global
180 x 360 mask grid at **150 km** altitude and all 1,900 FISM2 spectral samples.
The input files are unchanged copies from the project's Box archive.

From the repository root, run:

```sh
python test/run_fism2_example.py
```

The script also works when invoked by its absolute path from another directory.
It uses the same Python interpreter to run the root `fism2-eclipse_cli.py` CLI,
checks input checksums, and validates the resulting spectra and binned products.
No Box mount or network access is needed after these files have been copied.
If dependencies are missing, install the project with `python -m pip install -e .`.

The output is `test/output/FISM_MASKED_20240408_180000.nc4` (about 45 MiB).
The calculation temporarily uses roughly 1 GiB of RAM. Generated files are
ignored by Git. Use `--overwrite` to rerun, or `--output-dir /path/to/output`
to save elsewhere.

| Input | Purpose | Original path relative to the Box `Projects/eclipse` folder |
| --- | --- | --- |
| `2024/FISM_60sec_2024099_v02_01.sav` | Complete daily FISM2 spectra; the `2024/` subfolder matches the CLI cache layout | `FISM_Archive/2024/FISM_60sec_2024099_v02_01.sav` |
| `20240408180000_150km_alleof.nc` | Consolidated wavelength-dependent remaining-irradiance fractions and solar zenith angles | `Eclipse_20240408/mask/fism2-input/20240408180000_150km_alleof.nc` |

`inputs.json` records the original paths, file sizes and SHA-256 checksums.
The primary proxy calibration is bundled in `src/fism/cfg/` and installed with
the software package; it is not a test input. The CLI resolves relative
proxy filenames there, or accepts an absolute calibration path in the YAML
configuration. The unused FUV proxy calibration, legacy reference spectra, and
cross-section tables are isolated under `src/fism/tlsm/input/`.

The output contains the full masked spectrum at the root and the `euvac`,
`sb_tgcm`, and `sb_waccm` groups with 59, 37, and 24 bins, respectively.
A successful run prints `PASS` after checking dimensions, time, finite and
nonnegative irradiance, attenuation bounds, and the presence of partial eclipse
attenuation. This full-data example is separate from the small automated
regression tests in `tests/`.
