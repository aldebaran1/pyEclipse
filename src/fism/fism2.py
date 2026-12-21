"""FISM2 eclipse processing, with wavelengths in nm and irradiance in W/m²/nm.

Mask values are the *remaining* fraction of irradiance (one = unobscured).
The masks already include the observer's horizon; do not impose a second
90-degree solar-zenith cutoff, especially for observers above the surface.
"""
from datetime import datetime
from html.parser import HTMLParser
from pathlib import Path
import os
import re
import shutil
import tempfile
from urllib.parse import urljoin
from urllib.request import urlopen
import warnings

import netCDF4
import numpy as np
from scipy.io import readsav

from . import __version__

ROOT_URL = "https://lasp.colorado.edu/eve/data_access/eve_data/fism/flare_hr_data/"
CHANNELS = ("94", "171", "193", "211", "304", "335", "1600", "X", "131", "1700", "284")
PROXY_CHANNELS = {1: "304", 2: "94", 3: "X", 4: "304", 5: "X", 6: "171",
                  7: "304", 8: "335", 9: "335", 10: "171", 11: "304", 12: "304"}


def parse_date(value):
    """Parse YYYYDDD or YYYYMMDD, rejecting dates that roll into another year."""
    if isinstance(value, datetime):
        return value.replace(hour=0, minute=0, second=0, microsecond=0)
    value = str(value)
    fmt = {7: "%Y%j", 8: "%Y%m%d"}.get(len(value))
    if fmt is None or not value.isdigit():
        raise ValueError("Date must be YYYYDDD or YYYYMMDD")
    result = datetime.strptime(value, fmt)
    if result.strftime(fmt) != value:
        raise ValueError(f"Invalid date: {value}")
    return result


class _Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            self.links.extend(v for k, v in attrs if k == "href" and v)


def download_fism2(archive, date, root_url=ROOT_URL, timeout=60):
    """Return the latest cached daily SAV, or download it atomically from LASP.

    Existing cached days are used without network access. Failed downloads
    never replace a cache file. The proxy calibration SAV is supplied separately.
    """
    date = parse_date(date)
    folder = Path(archive).expanduser() / str(date.year)
    pattern = re.compile(rf"FISM_60sec_{date:%Y%j}_v\d+_\d+\.sav")
    def version(path):
        return tuple(map(int, re.search(r"_v(\d+)_(\d+)", Path(path).name).groups()))
    cached = [p for p in folder.glob(f"FISM_60sec_{date:%Y%j}*.sav")
              if pattern.fullmatch(p.name) and p.stat().st_size]
    if cached:
        return max(cached, key=version)
    url = root_url.rstrip("/") + f"/{date.year}/"
    with urlopen(url, timeout=timeout) as response:
        parser = _Links()
        parser.feed(response.read().decode("utf-8"))
    names = {Path(link).name for link in parser.links if pattern.fullmatch(Path(link).name)}
    if not names:
        raise FileNotFoundError(f"No FISM2 data for {date:%Y-%m-%d} at {url}")
    name = max(names, key=version)
    folder.mkdir(parents=True, exist_ok=True)
    target = folder / name
    temp = None
    try:
        with tempfile.NamedTemporaryFile(dir=folder, suffix=".part", delete=False) as output:
            temp = Path(output.name)
            with urlopen(urljoin(url, name), timeout=timeout) as response:
                shutil.copyfileobj(response, output)
        # Validate before publishing a download to the cache.
        load_fism2(temp)
        os.replace(temp, target)
    finally:
        if temp is not None:
            temp.unlink(missing_ok=True)
    return target


def load_fism2(path):
    data = readsav(str(path), python_dict=True)
    wave = np.asarray(data["wavelength"])
    utc = np.asarray(data["utc"])
    irradiance = np.asarray(data["irradiance"])
    if wave.shape != (1900,) or not np.allclose(wave, np.arange(1900) / 10 + .05, atol=2e-5):
        raise ValueError("Expected the FISM2 0.1-nm grid, centered at 0.05–189.95 nm")
    if utc.ndim != 1 or not utc.size or irradiance.shape != (utc.size, 1900):
        raise ValueError("Invalid FISM2 time/spectrum dimensions")
    if not np.all(np.isfinite(utc)) or np.any(np.diff(utc) <= 0):
        raise ValueError("FISM2 UTC must be finite and strictly increasing")
    data["savefile"] = str(path)
    return data


def select_spectrum(data, timestamp, max_delay=60):
    """Use the first FISM sample at/after the mask, as in the archive pipeline."""
    sod = timestamp.hour * 3600 + timestamp.minute * 60 + timestamp.second
    utc = np.asarray(data["utc"])
    index = int(np.searchsorted(utc, sod))
    if index == utc.size or utc[index] - sod > max_delay:
        raise ValueError(f"No FISM2 sample within {max_delay} seconds after {timestamp}")
    spectrum = np.asarray(data["irradiance"][index], dtype=np.float32)
    if not np.all(np.isfinite(spectrum)) or np.any(spectrum < 0):
        raise ValueError("FISM2 spectrum contains missing or negative irradiance")
    return spectrum, float(utc[index])


def proxy_channels(best_primary_tag, available):
    """Map all 1,900 FISM samples to available telescope channels.

    EVE's 1,000 proxy tags cover indices 60:1060. Retain the branch's
    optional 131/284 and UV overrides. Missing XRT uses 94 Å; missing UV
    uses 304 Å (1700 falls back to 1600 when available). 285 aliases 284.
    """
    available = set(map(str, available))
    tags = np.asarray(best_primary_tag).reshape(-1)
    if tags.size != 1000 or not np.all(np.isin(tags, list(PROXY_CHANNELS))):
        raise ValueError("Expected 1,000 EVE proxy tags with values 1–12")
    mapping = np.full(1900, "94", dtype="U4")
    mapping[:60] = "X"
    mapping[60:1060] = [PROXY_CHANNELS[int(tag)] for tag in tags]
    mapping[1060:] = "304"
    if "131" in available:
        mapping[130:141] = "131"
    if "284" in available or "285" in available:
        mapping[280:291] = "284" if "284" in available else "285"
    if "1600" in available:
        mapping[1401:] = "1600"
    if "1700" in available:
        mapping[1651:] = "1700"
    if "X" not in available:
        warnings.warn("XRT mask missing; using 94 Å for X-ray proxy channels", stacklevel=2)
        mapping[mapping == "X"] = "94"
    missing = set(mapping) - available
    if missing:
        raise ValueError(f"Missing required mask channels: {', '.join(sorted(missing))}")
    return mapping


def map_occultation(masks, mapping):
    """Return (latitude, longitude, wavelength) remaining-irradiance factors."""
    values = []
    used = sorted(set(mapping))
    for channel in used:
        array = np.asarray(masks[channel], dtype=np.float32)
        if array.ndim != 2 or not np.all(np.isfinite(array)) or np.any((array < 0) | (array > 1)):
            raise ValueError(f"Mask {channel} must contain finite 2-D fractions in [0, 1]")
        values.append(array)
    if len({a.shape for a in values}) != 1:
        raise ValueError("All masks must have the same latitude/longitude shape")
    indices = np.array([used.index(channel) for channel in mapping])
    return np.stack(values, axis=-1)[..., indices]


def integrate_bins(wavelength, spectra, starts, ends, sample_width=.1):
    """Integrate spectral density into paired, half-open bins [start, end).

    Each selected FISM2 sample contributes density * 0.1 nm. Preserve input
    bin order, overlaps, and duplicates. A zero-width line selects its nearest
    sample (within half a sample), so the TLSM Ly-alpha line is not empty.
    """
    wave = np.asarray(wavelength, dtype=float)
    spectra = np.asarray(spectra)
    starts, ends = np.asarray(starts, dtype=float), np.asarray(ends, dtype=float)
    if wave.ndim != 1 or not wave.size or spectra.shape[-1] != wave.size:
        raise ValueError("Spectrum's final axis must match the wavelength grid")
    if (not np.all(np.isfinite(wave)) or np.any(np.diff(wave) <= 0)
            or sample_width <= 0 or not np.isfinite(sample_width)):
        raise ValueError("Wavelengths must increase and sample width must be positive")
    if starts.ndim != 1 or starts.shape != ends.shape or not starts.size:
        raise ValueError("Bin starts and ends must be nonempty paired 1-D arrays")
    if not np.all(np.isfinite([starts, ends])) or np.any(ends < starts):
        raise ValueError("Bins must be finite and end >= start")
    result = np.empty(spectra.shape[:-1] + (starts.size,), dtype=np.float32)
    for i, (start, end) in enumerate(zip(starts, ends)):
        if start == end:
            indices = np.array([np.argmin(abs(wave - start))])
            if abs(wave[indices[0]] - start) > sample_width / 2 + 2e-5:
                raise ValueError(f"Spectral line {start} nm lies outside the FISM2 grid")
        else:
            indices = np.flatnonzero((wave >= start) & (wave < end))
            if start < wave[0] - sample_width/2 - 2e-5 or end > wave[-1] + sample_width/2 + 2e-5:
                raise ValueError(f"Bin [{start}, {end}) extends outside the FISM2 grid")
        if not indices.size:
            raise ValueError(f"Bin [{start}, {end}) contains no FISM2 samples")
        result[..., i] = np.sum(spectra[..., indices], axis=-1, dtype=np.float64) * sample_width
    return result


def configured_bins(config):
    """Read legacy bin definitions (GITM in nm; WACCMX and TLSM in Å)."""
    return {
        "euvac": ("gitm", np.asarray(config["start_wv"]), np.asarray(config["end_wv"])),
        "sb_waccm": ("waccmx", np.asarray(config["waccmx_start_wv"]) / 10,
                     np.asarray(config["waccmx_end_wv"]) / 10),
        "sb_tgcm": ("tlsm", np.asarray(config["tlsm_start_wv"]) / 10,
                    np.asarray(config["tlsm_end_wv"]) / 10),
    }


def read_masks(path):
    with netCDF4.Dataset(path) as ds:
        lat, lon = np.asarray(ds["glat"][:]), np.asarray(ds["glon"][:])
        def grid(name):
            variable = ds[name]
            values = np.ma.filled(variable[:], np.nan)
            if variable.dimensions == ("glon", "glat"):
                values = values.T
            elif variable.dimensions != ("glat", "glon"):
                raise ValueError(f"{name} must have glat/glon dimensions")
            if values.shape != (lat.size, lon.size):
                raise ValueError(f"{name} has incompatible coordinates")
            return values
        masks = {k: grid(k) for k in (*CHANNELS, "285") if k in ds.variables}
        sza = grid("sza")
    return lat, lon, sza, masks


def write_masked(path, timestamp, data, mask_path, best_primary_tag, bins, required=()):
    """Apply masks and write the archive-compatible full spectrum and groups."""
    lat, lon, sza, masks = read_masks(mask_path)
    missing = set(map(str, required)) - set(masks)
    if missing:
        raise ValueError(f"Missing required masks: {sorted(missing)}")
    mapping = proxy_channels(best_primary_tag, masks)
    factors = map_occultation(masks, mapping)
    spectrum, sod = select_spectrum(data, timestamp)
    masked = factors * spectrum
    del factors
    wave = np.asarray(data["wavelength"])
    binned = {}
    for group, (label, starts, ends) in bins.items():
        binned[group] = (label, starts, ends, integrate_bins(wave, masked, starts, ends),
                         integrate_bins(wave, spectrum, starts, ends))
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(dir=output.parent, suffix=".nc4.part")
    os.close(fd)
    try:
        with netCDF4.Dataset(temporary, "w") as ds:
            ds.setncatts({"Year_DOY": timestamp.strftime("%Y%j"), "SecondOfDay": sod,
                         "MaskTimeUTC": timestamp.isoformat() + "Z",
                         "CreationTime": datetime.now().isoformat(), "Provider": "JHU/APL",
                         "Version": __version__, "FISMSource": str(data.get("savefile", "")),
                         "MaskSource": str(mask_path), "BinConvention": "paired [start,end); zero-width lines use nearest sample",
                         "MaskConvention": "remaining fraction; horizon already included"})
            ds.createDimension("nLat", lat.size)
            ds.createDimension("nLon", lon.size)
            ds.createDimension("nWave", wave.size)
            def put(parent, name, values, dims, units):
                v = parent.createVariable(name, "f4", dims, zlib=True, complevel=5)
                v.units = units
                v[:] = values
            put(ds, "Lat", lat, ("nLat",), "degrees_north")
            put(ds, "Lon", lon, ("nLon",), "degrees_east")
            put(ds, "Wavelengths", wave, ("nWave",), "nm")
            put(ds, "fism2", spectrum, ("nWave",), "W m-2 nm-1")
            put(ds, "msk_irradiance", masked, ("nLat", "nLon", "nWave"), "W m-2 nm-1")
            put(ds, "sza", sza, ("nLat", "nLon"), "degree")
            mask_stack = np.stack(list(masks.values()))
            iseclipse = ~(np.all(mask_stack == 0, axis=0) | np.all(mask_stack == 1, axis=0))
            put(ds, "iseclipse", iseclipse, ("nLat", "nLon"), "1")
            ds["iseclipse"].description = "Legacy partial-mask flag; can include horizon attenuation"
            channel = ds.createVariable("ProxyChannel", str, ("nWave",))
            channel[:] = mapping.astype(object)
            for group, (label, starts, ends, irradiance, baseline) in binned.items():
                g = ds.createGroup(group)
                g.createDimension("nWave", len(starts))
                dims = ("nLat", "nLon", "nWave")
                put(g, f"msk_irradiance_{label}", irradiance, dims, "W m-2")
                put(g, "Start_wavelength", starts, ("nWave",), "nm")
                put(g, "End_wavelength", ends, ("nWave",), "nm")
                put(g, f"fism2_{label}", baseline, ("nWave",), "W m-2")
                eof = np.full_like(irradiance, np.nan)
                np.divide(irradiance, baseline, out=eof, where=baseline > 0)
                put(g, "EOF", eof, dims, "1")
        os.replace(temporary, output)
    finally:
        Path(temporary).unlink(missing_ok=True)
    return output
