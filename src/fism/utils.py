import datetime

import numpy as np
import scipy.io


def estimate_fism2_eclipse_irradiance(
    eof,
    times,
    glon=None,
    glat=None,
    alt_km=None,
    archive="./FISM_Archive",
    config_path=None,
    root_url=None,
    max_delay=60,
    include_bins=True,
):
    """Estimate FISM2-Eclipse spectral irradiance along a trajectory or point.

    Maps per-channel Eclipse Occultation Factors (EOFs, remaining fraction in
    ``[0, 1]``) onto the 1,900-point FISM2 0.1-nm grid (0.05-189.95 nm) using
    the configured EVE proxy mapping, multiplies by the FISM2 baseline spectrum
    selected at each UTC timestamp, and optionally integrates the irradiance
    into the configured GITM (EUVAC), WACCMX, and TLSM (TIE-GCM) model bins.

    Parameters
    ----------
    eof : dict[str, array_like | float]
        Mapping of channel key (e.g. ``'94'``, ``'171'``, ``'304'``, ``'335'``,
        optional ``'131'``, ``'193'``, ``'211'``, ``'284'``, ``'1600'``,
        ``'1700'``, ``'X'``) to a 1-D array of EOF values (length ``N``) or a
        scalar for a single timestamp.
    times : datetime.datetime | str | sequence of datetime.datetime | sequence of str
        UTC timestamp(s) along the satellite track (length ``N``).
    glon, glat, alt_km : array_like | float, optional
        Geographic longitude [deg], latitude [deg], and altitude [km] stored as
        coordinates on the returned dataset (length ``N``).
    archive : str | os.PathLike, optional
        Directory holding cached/downloaded daily ``FISM_60sec_YYYYDOY_*.sav``
        files (organized under ``<archive>/<year>/``).
    config_path : str | os.PathLike, optional
        Path to ``fism_for_eclipse.yml``. Defaults to the package config.
    root_url : str, optional
        Base URL for LASP FISM2 daily SAV downloads if not already cached.
    max_delay : float, optional
        Maximum allowed offset [seconds] when selecting the FISM2 sample.
    include_bins : bool, optional
        When True (default), also include integrated ``euvac`` (GITM),
        ``sb_waccm`` (WACCMX), and ``sb_tgcm`` (TLSM) binned irradiances and
        EOFs in the returned dictionary.

    Returns
    -------
    dict
        Dictionary containing:
        - ``'times'``: 1-D ``np.ndarray`` of UTC ``datetime.datetime`` (length ``N``)
        - ``'glon'``, ``'glat'``, ``'alt_km'``: 1-D arrays (or ``None`` if omitted)
        - ``'wavelengths'``: 1-D FISM2 wavelength centers in nm (shape ``(1900,)``)
        - ``'proxy_channel'``: 1-D channel name assigned to each FISM2 bin (shape ``(1900,)``)
        - ``'eof_spectrum'``: 2-D mapped EOF factors (shape ``(N, 1900)``)
        - ``'fism2'``: 2-D unmasked FISM2 irradiance in W m^-2 nm^-1 (shape ``(N, 1900)``)
        - ``'msk_irradiance'``: 2-D eclipse-masked irradiance in W m^-2 nm^-1 (shape ``(N, 1900)``)
        - ``'fism2_utc'``: 1-D selected FISM2 second-of-day per timestamp (shape ``(N,)``)
        - ``'bins'``: dict keyed by ``'euvac'``, ``'sb_waccm'``, ``'sb_tgcm'`` (when ``include_bins=True``),
          each containing ``'start_wavelength'``, ``'end_wavelength'``, ``'fism2'``,
          ``'msk_irradiance'``, and ``'eof'`` (shape ``(N, n_bins)``).
    """
    from pathlib import Path
    from dateutil import parser as date_parser
    import yaml

    from .fism2 import (
        ROOT_URL,
        configured_bins,
        download_fism2,
        integrate_bins,
        load_fism2,
        proxy_channels,
        select_spectrum,
    )

    if isinstance(times, (datetime.datetime, str)):
        time_list = [times]
    else:
        time_list = list(times)
    if not time_list:
        raise ValueError("times must contain at least one timestamp")
    parsed_times = np.array(
        [date_parser.parse(t) if isinstance(t, str) else t for t in time_list],
        dtype=object,
    )
    n_times = parsed_times.size

    if not isinstance(eof, dict) or not eof:
        raise ValueError("eof must be a non-empty dict mapping channel names to EOF arrays")

    norm_eof = {}
    for ch, vals in eof.items():
        arr = np.asarray(vals, dtype=np.float32)
        if arr.ndim == 0:
            arr = np.full(n_times, float(arr), dtype=np.float32)
        elif arr.ndim != 1 or arr.size != n_times:
            raise ValueError(f"EOF channel '{ch}' must have length {n_times}, got shape {arr.shape}")
        if not np.all(np.isfinite(arr)) or np.any((arr < 0) | (arr > 1)):
            raise ValueError(f"EOF channel '{ch}' must contain finite fractions in [0, 1]")
        norm_eof[str(ch)] = arr

    def _norm_coord(val, name):
        if val is None:
            return None
        arr = np.asarray(val, dtype=np.float64)
        if arr.ndim == 0:
            return np.full(n_times, float(arr), dtype=np.float64)
        if arr.ndim != 1 or arr.size != n_times:
            raise ValueError(f"{name} must have length {n_times}, got shape {arr.shape}")
        return arr

    glon_arr = _norm_coord(glon, "glon")
    glat_arr = _norm_coord(glat, "glat")
    alt_arr = _norm_coord(alt_km, "alt_km")

    pkg_dir = Path(__file__).resolve().parent
    cfg_file = Path(config_path) if config_path is not None else pkg_dir / "cfg" / "fism_for_eclipse.yml"
    with cfg_file.open("r", encoding="utf-8") as fh:
        config = yaml.safe_load(fh)["defaults"]

    proxy_path = Path(config["best_primary_proxy"]).expanduser()
    if not proxy_path.is_absolute():
        proxy_path = pkg_dir / "cfg" / proxy_path
    tags = scipy.io.readsav(str(proxy_path), python_dict=True)["best_primary_tag"]

    mapping = proxy_channels(tags, norm_eof.keys())
    used_channels = sorted(set(mapping))
    ch_stack = np.stack([norm_eof[ch] for ch in used_channels], axis=-1)  # (N, n_used)
    ch_idx = np.array([used_channels.index(ch) for ch in mapping])
    eof_spectrum = ch_stack[:, ch_idx]  # (N, 1900)

    url = root_url or config.get("rootURL", ROOT_URL)
    daily_cache = {}
    fism2_spectra = np.empty((n_times, 1900), dtype=np.float32)
    fism2_utc = np.empty(n_times, dtype=np.float64)
    wavelengths = None
    fism_sources = []

    for i, ts in enumerate(parsed_times):
        day_key = ts.strftime("%Y%j")
        if day_key not in daily_cache:
            sav_path = download_fism2(archive, day_key, root_url=url)
            daily_cache[day_key] = load_fism2(sav_path)
            fism_sources.append(str(sav_path))
        data = daily_cache[day_key]
        if wavelengths is None:
            wavelengths = np.asarray(data["wavelength"], dtype=np.float32)
        spec, sod = select_spectrum(data, ts, max_delay=max_delay)
        fism2_spectra[i] = spec
        fism2_utc[i] = sod

    msk_irradiance = eof_spectrum * fism2_spectra

    result = {
        "times": parsed_times,
        "glon": glon_arr,
        "glat": glat_arr,
        "alt_km": alt_arr,
        "wavelengths": wavelengths,
        "proxy_channel": mapping,
        "eof_spectrum": eof_spectrum,
        "fism2": fism2_spectra,
        "msk_irradiance": msk_irradiance,
        "fism2_utc": fism2_utc,
        "fism_sources": fism_sources,
    }

    if include_bins:
        bins_out = {}
        for group, (label, starts, ends) in configured_bins(config).items():
            base = integrate_bins(wavelengths, fism2_spectra, starts, ends)
            masked = integrate_bins(wavelengths, msk_irradiance, starts, ends)
            bin_eof = np.full_like(masked, np.nan)
            np.divide(masked, base, out=bin_eof, where=base > 0)
            bins_out[group] = {
                "label": label,
                "start_wavelength": np.asarray(starts, dtype=np.float32),
                "end_wavelength": np.asarray(ends, dtype=np.float32),
                "fism2": base,
                "msk_irradiance": masked,
                "eof": bin_eof,
            }
        result["bins"] = bins_out

    return result
