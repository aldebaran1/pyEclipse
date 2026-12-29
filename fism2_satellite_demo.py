#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Demonstrate retrieval of FISM2-Eclipse spectral irradiance along a satellite
trajectory using ``eclipse.utils.eof_satellite`` and
``fism.utils.estimate_fism2_eclipse_irradiance``.

Workflow
--------
1. Define (or load) a satellite trajectory ``(times, glon, glat, alt_km)``.
2. Compute Eclipse Occultation Factors (EOFs) for all required FISM2 proxy
   channels (94, 171, 304, 335 A plus any optional AIA/SUVI/XRT channels found
   in the image folder) using ``eclipse.utils.eof_satellite()``.
3. Estimate the full 1,900-wavelength (0.05-189.95 nm) FISM2-Eclipse irradiance
   and integrated model bins (GITM/EUVAC, WACCMX, TLSM/TIE-GCM) with
   ``fism.utils.estimate_fism2_eclipse_irradiance()``.
4. Save a NetCDF4 output file and a diagnostic summary plot.

@author: Sebastijan Mrak <sebastijan.mrak@jhuapl.edu>
(c) [2026] The Johns Hopkins University Applied Physics Laboratory LLC
"""

from argparse import ArgumentParser
from datetime import datetime, timedelta
from pathlib import Path
import sys

from dateutil import parser as date_parser
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import netCDF4
import numpy as np

from eclipse import eio, utils as eclipse_utils
from fism.utils import estimate_fism2_eclipse_irradiance


REQUIRED_AIA_CHANNELS = ("94", "171", "304", "335")
OPTIONAL_AIA_CHANNELS = ("131", "193", "211", "1600", "1700")


def sample_leo_track(t0: datetime, n_points: int = 31, dt_sec: float = 30.0):
    """Return a synthetic LEO pass crossing the 2024-04-08 18:01 UT shadow at 450 km."""
    times = np.array([t0 + timedelta(seconds=i * dt_sec) for i in range(n_points)], dtype=object)
    glat = np.linspace(5.0, 42.0, n_points)
    glon = np.linspace(-108.0, -101.0, n_points)
    alt_km = np.full(n_points, 450.0)
    return times, glon, glat, alt_km


def compute_track_eofs(
    times,
    glon,
    glat,
    alt_km,
    aia_dir: Path,
    xrt_file: Path = None,
    t_img: datetime = None,
    verbose: bool = False,
):
    """Compute per-channel EOFs along a satellite track via ``eclipse.utils.eof_satellite``."""
    t_ref = t_img if t_img is not None else times[len(times) // 2]
    eofs = {}

    for wl in REQUIRED_AIA_CHANNELS + OPTIONAL_AIA_CHANNELS:
        try:
            sun_img = eio.load(folder=str(aia_dir), wl=int(wl), time=t_ref, instrument="aia")
        except Exception as exc:
            if wl in REQUIRED_AIA_CHANNELS:
                raise FileNotFoundError(
                    f"Required AIA {wl} A image not found in {aia_dir}: {exc}"
                ) from exc
            continue
        if isinstance(sun_img, int) and sun_img == 0:
            if wl in REQUIRED_AIA_CHANNELS:
                raise FileNotFoundError(f"No AIA {wl} A image within 24 h of {t_ref} in {aia_dir}")
            continue
        _, of = eclipse_utils.eof_satellite(
            times, glon, glat, alt_km, SDO=sun_img, wl=int(wl),
            instrument="AIA", verbose=verbose,
        )
        eofs[wl] = of
        if verbose:
            print(f"AIA {wl:>4s} A: min EOF = {of.min():.4f}, max EOF = {of.max():.4f}")

    if xrt_file is not None and xrt_file.exists():
        xrt_img = eio.load(folder=str(xrt_file), time=t_ref, instrument="xrt")
        if not (isinstance(xrt_img, int) and xrt_img == 0):
            _, of_x = eclipse_utils.eof_satellite(
                times, glon, glat, alt_km, SDO=xrt_img, wl="X",
                instrument="XRT", verbose=verbose,
            )
            eofs["X"] = of_x
            if verbose:
                print(f"XRT {'X':>4s}  : min EOF = {of_x.min():.4f}, max EOF = {of_x.max():.4f}")

    return eofs


def write_track_netcdf(out_path: Path, eofs: dict, result: dict) -> Path:
    """Save trajectory EOFs, full FISM2-Eclipse spectra, and binned irradiances to NetCDF4."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    times = result["times"]
    wave = result["wavelengths"]
    epoch = datetime(1970, 1, 1)
    unix_sec = np.array([(t - epoch).total_seconds() for t in times], dtype=np.float64)

    with netCDF4.Dataset(out_path, "w") as ds:
        ds.CreationTime = datetime.now().isoformat()
        ds.Description = "FISM2-Eclipse spectral irradiance along a satellite trajectory"
        ds.FISMSources = ", ".join(result["fism_sources"])

        ds.createDimension("nTime", times.size)
        ds.createDimension("nWave", wave.size)

        def put(parent, name, vals, dims, units, dtype="f4"):
            var = parent.createVariable(name, dtype, dims, zlib=True, complevel=5)
            var.units = units
            var[:] = vals

        put(ds, "time_unix", unix_sec, ("nTime",), "seconds since 1970-01-01T00:00:00Z", dtype="f8")
        put(ds, "glon", result["glon"], ("nTime",), "degrees_east")
        put(ds, "glat", result["glat"], ("nTime",), "degrees_north")
        put(ds, "alt_km", result["alt_km"], ("nTime",), "km")
        put(ds, "Wavelengths", wave, ("nWave",), "nm")
        put(ds, "fism2", result["fism2"], ("nTime", "nWave"), "W m-2 nm-1")
        put(ds, "msk_irradiance", result["msk_irradiance"], ("nTime", "nWave"), "W m-2 nm-1")
        put(ds, "eof_spectrum", result["eof_spectrum"], ("nTime", "nWave"), "1")
        proxy_var = ds.createVariable("ProxyChannel", str, ("nWave",))
        proxy_var[:] = result["proxy_channel"].astype(object)

        eof_grp = ds.createGroup("channel_eof")
        for ch, vals in sorted(eofs.items()):
            put(eof_grp, f"eof_{ch}", vals, ("nTime",), "1")

        for group_name, bdata in result.get("bins", {}).items():
            grp = ds.createGroup(group_name)
            grp.createDimension("nBin", bdata["start_wavelength"].size)
            label = bdata["label"]
            put(grp, "Start_wavelength", bdata["start_wavelength"], ("nBin",), "nm")
            put(grp, "End_wavelength", bdata["end_wavelength"], ("nBin",), "nm")
            put(grp, f"fism2_{label}", bdata["fism2"], ("nTime", "nBin"), "W m-2")
            put(grp, f"msk_irradiance_{label}", bdata["msk_irradiance"], ("nTime", "nBin"), "W m-2")
            put(grp, "EOF", bdata["eof"], ("nTime", "nBin"), "1")

    return out_path


def plot_track_summary(out_png: Path, eofs: dict, result: dict) -> Path:
    """Create a 3-panel summary figure of channel EOFs, EUV irradiance, and peak-eclipse spectrum."""
    out_png.parent.mkdir(parents=True, exist_ok=True)
    times = result["times"]
    wave = result["wavelengths"]
    fism2 = result["fism2"]
    masked = result["msk_irradiance"]

    # Integrated EUV (0.1-121 nm) irradiance in mW m^-2 (W m^-2 nm^-1 * 0.1 nm * 1e3)
    euv_sel = (wave >= 0.1) & (wave <= 121.0)
    euv_unmasked = np.sum(fism2[:, euv_sel], axis=1, dtype=np.float64) * 0.1 * 1e3
    euv_masked = np.sum(masked[:, euv_sel], axis=1, dtype=np.float64) * 0.1 * 1e3
    i_peak = int(np.argmin(euv_masked))

    fig, axes = plt.subplots(3, 1, figsize=(10, 10))

    # Panel 1: Per-channel EOFs along the satellite track
    ax = axes[0]
    for ch in ("X", "94", "171", "193", "211", "304", "335", "1600"):
        if ch in eofs:
            label = "XRT" if ch == "X" else f"AIA {ch} A"
            ax.plot(times, eofs[ch], label=label, linewidth=1.6)
    ax.set_ylabel("EOF (remaining fraction)")
    ax.set_ylim(-0.05, 1.05)
    ax.grid(True, alpha=0.35)
    ax.legend(loc="lower left", ncol=4, fontsize=8)
    ax.set_title(
        f"Satellite Track FISM2-Eclipse Irradiance ({times[0]:%Y-%m-%d %H:%M} - {times[-1]:%H:%M} UTC, "
        f"alt={result['alt_km'][0]:.0f} km)"
    )
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))

    # Panel 2: Integrated EUV (0.1-121 nm) unmasked vs eclipse-masked
    ax = axes[1]
    ax.plot(times, euv_unmasked, "k--", linewidth=1.5, label="FISM2 unmasked (0.1-121 nm)")
    ax.plot(times, euv_masked, "r-", linewidth=2.0, label="FISM2-Eclipse masked (0.1-121 nm)")
    ax.axvline(times[i_peak], color="gray", linestyle=":", alpha=0.8)
    ax.set_ylabel("EUV Irradiance [mW m$^{-2}$]")
    ax.set_xlabel("Time [UTC]")
    ax.grid(True, alpha=0.35)
    ax.legend(loc="lower left", fontsize=9)
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))

    # Panel 3: Full FISM2 spectrum at maximum eclipse along the track
    ax = axes[2]
    ax.semilogy(wave, np.maximum(fism2[i_peak], 1e-10), "k", alpha=0.6, linewidth=0.9, label="FISM2 baseline")
    ax.semilogy(wave, np.maximum(masked[i_peak], 1e-10), "r", linewidth=1.0, label="FISM2-Eclipse masked")
    ax.set_xlim(0.0, 190.0)
    ax.set_ylim(1e-7, 1e-1)
    ax.set_xlabel("Wavelength [nm]")
    ax.set_ylabel("Irradiance [W m$^{-2}$ nm$^{-1}$]")
    ax.set_title(
        f"Spectrum at peak eclipse ({times[i_peak]:%H:%M:%S} UTC, "
        f"lat={result['glat'][i_peak]:.1f} N, lon={result['glon'][i_peak]:.1f} E)"
    )
    ax.grid(True, alpha=0.35)
    ax.legend(loc="lower right", fontsize=9)

    fig.tight_layout()
    fig.savefig(out_png, dpi=200)
    plt.close(fig)
    return out_png


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--aia-dir", required=True, help="Directory with SDO AIA FITS (94, 171, 304, 335 A required)")
    p.add_argument("--xrt", default=None, help="Optional Hinode XRT FITS file or directory")
    p.add_argument("--archive", default="./test", help="FISM2 daily SAV archive directory (default: ./test)")
    p.add_argument("--outdir", default="test/output/satellite_fism2", help="Output directory for NetCDF4 and PNG")
    p.add_argument("--t0", default="2024-04-08T17:55:00", help="Track start time UTC (default: 2024-04-08T17:55:00)")
    p.add_argument("--npts", type=int, default=31, help="Number of track samples (default: 31)")
    p.add_argument("--dt", type=float, default=30.0, help="Track cadence in seconds (default: 30)")
    p.add_argument("-v", "--verbose", action="store_true", help="Print per-channel progress")
    args = p.parse_args()

    t0 = date_parser.parse(args.t0)
    times, glon, glat, alt_km = sample_leo_track(t0, n_points=args.npts, dt_sec=args.dt)

    aia_dir = Path(args.aia_dir).expanduser()
    xrt_path = Path(args.xrt).expanduser() if args.xrt else None
    out_dir = Path(args.outdir).expanduser()

    eofs = compute_track_eofs(
        times, glon, glat, alt_km,
        aia_dir=aia_dir, xrt_file=xrt_path, verbose=args.verbose,
    )
    result = estimate_fism2_eclipse_irradiance(
        eof=eofs,
        times=times,
        glon=glon,
        glat=glat,
        alt_km=alt_km,
        archive=args.archive,
        include_bins=True,
    )

    nc_path = write_track_netcdf(out_dir / f"fism2_satellite_{t0:%Y%m%d_%H%M%S}.nc4", eofs, result)
    png_path = plot_track_summary(out_dir / f"fism2_satellite_{t0:%Y%m%d_%H%M%S}.png", eofs, result)

    euv_sel = (result["wavelengths"] >= 0.1) & (result["wavelengths"] <= 121.0)
    ratio = (
        np.sum(result["msk_irradiance"][:, euv_sel], axis=1)
        / np.sum(result["fism2"][:, euv_sel], axis=1)
    )
    i_min = int(np.argmin(ratio))
    print(f"Channels used : {sorted(eofs.keys())}")
    print(f"Peak eclipse  : {times[i_min]:%Y-%m-%d %H:%M:%S} UTC "
          f"(lat={glat[i_min]:.2f}, lon={glon[i_min]:.2f}, alt={alt_km[i_min]:.0f} km), "
          f"EUV remaining = {ratio[i_min]:.4f}")
    print(f"NetCDF4 saved : {nc_path}")
    print(f"Plot saved    : {png_path}")


if __name__ == "__main__":
    sys.exit(main())
