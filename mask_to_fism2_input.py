"""Combine pyEclipse wavelength maps into timestamped FISM2 mask inputs."""
from collections import defaultdict
from pathlib import Path

import numpy as np
import xarray as xr


def main(folder, altkm: int, odir=None):
    folder = Path(folder).expanduser()
    output = Path(odir).expanduser() if odir else folder / "fism2_input"
    grouped = defaultdict(list)
    for path in sorted(folder.glob(f"*_{altkm}km*_1.nc")):
        grouped[path.name.split("_")[0]].append(path)
    if not grouped:
        raise FileNotFoundError(f"No masks at {altkm} km in {folder}")
    output.mkdir(parents=True, exist_ok=True)
    for stamp, files in sorted(grouped.items()):
        target = output / f"{stamp}_{altkm}km_alleof.nc"
        # Preserve the main checkout's existing skip-if-present behavior.
        if target.exists():
            continue
        result = None
        for path in files:
            with xr.open_dataset(path) as source:
                lon, lat = source.glon.values, source.glat.values
                sza = source.sza.transpose("glat", "glon").values
                if result is None:
                    result = xr.Dataset(coords={"glon": lon, "glat": lat})
                    result["sza"] = (("glat", "glon"), sza)
                elif (not np.array_equal(result.glon.values, lon)
                      or not np.array_equal(result.glat.values, lat)
                      or not np.allclose(result.sza.values, sza, equal_nan=True)):
                    raise ValueError(f"Inconsistent grid or solar zenith angles in {path}")
                channel = str(source.wl.item())
                if channel.endswith(".0"):
                    channel = channel[:-2]
                if channel in result:
                    raise ValueError(f"Duplicate channel {channel} for {stamp}")
                result[channel] = (("glat", "glon"), source.of.transpose("glat", "glon").values)
        result.to_netcdf(target)
        result.close()
        print(target)


if __name__ == "__main__":
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder")
    parser.add_argument("--altkm", type=int, default=150)
    parser.add_argument("--odir", default=None)
    args = parser.parse_args()
    main(args.folder, args.altkm, args.odir)
