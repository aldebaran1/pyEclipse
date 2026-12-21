"""Command-line entry point for the FISM2 eclipse pipeline."""
import argparse
from datetime import datetime
from pathlib import Path

from scipy.io import readsav
import yaml

from .fism2 import (ROOT_URL, configured_bins, download_fism2, load_fism2,
                    parse_date, write_masked)


def select_masks(date, directory, filename=None, time=None):
    date = parse_date(date)
    files = [Path(filename).expanduser()] if filename else sorted(Path(directory).glob(f"{date:%Y%m%d}*_alleof.nc"))
    selected = []
    for path in files:
        if not path.is_file():
            raise FileNotFoundError(path)
        stamp = datetime.strptime(path.name.split("_")[0], "%Y%m%d%H%M%S")
        if stamp.date() != date.date():
            raise ValueError(f"Mask {path.name} does not match requested date {date:%Y-%m-%d}")
        selected.append((path, stamp))
    if not selected:
        raise FileNotFoundError(f"No masks for {date:%Y-%m-%d} in {directory}")
    if time and time.lower() != "all":
        fmt = "%H:%M" if ":" in time else "%H%M"
        target = datetime.combine(date.date(), datetime.strptime(time, fmt).time())
        closest = min(selected, key=lambda item: abs((item[1] - target).total_seconds()))
        if abs((closest[1] - target).total_seconds()) > 300:
            raise ValueError(f"No mask within five minutes of {target}")
        selected = [closest]
    if len({stamp for _, stamp in selected}) != len(selected):
        raise ValueError("Multiple masks have the same timestamp; select an altitude with --msk_fl or a separate directory")
    return selected


def main(args=None):
    parser = argparse.ArgumentParser(description="Apply eclipse masks to FISM2 and integrate output bins")
    parser.add_argument("--yd", required=True, help="UTC date YYYYDDD or YYYYMMDD")
    parser.add_argument("--msk_fl", default="", help="Single combined *_alleof.nc file")
    parser.add_argument("--msk_dir", default="fism2/input", help="Absolute mask directory or subdirectory of rootdir/Eclipse_DATE")
    parser.add_argument("-T", "--fl_time", default=None, help="HHMM, HH:MM, or all (default)")
    parser.add_argument("-C", "--config", default=None, help="YAML configuration")
    parser.add_argument("-O", "--outdir", default=None, help="Output directory; default ARCHIVE/aia_masks/YEAR/DOY")
    parser.add_argument("-A", "--archive", default=None, help="FISM2 archive and proxy calibration directory")
    parser.add_argument("-V", "--verbose", type=int, default=0)
    parser.add_argument("--download-only", action="store_true", help="Cache the daily FISM2 SAV without processing masks")
    parser.add_argument("--prefix", choices=("FISM_MASKED", "FISM2_MASKED"), default="FISM_MASKED")
    parser.add_argument("--overwrite", action="store_true", help="Replace existing output files")
    args = parser.parse_args(args)
    try:
        date = parse_date(args.yd)
        config_path = Path(args.config) if args.config else Path(__file__).parent / "cfg/fism_for_eclipse.yml"
        with config_path.open() as file:
            config = yaml.safe_load(file)["defaults"]
        archive = Path(args.archive or config["archive"]).expanduser()
        root_url = config.get("rootURL", ROOT_URL)
        if args.download_only:
            print(download_fism2(archive, date, root_url))
            return
        directory = Path(args.msk_dir).expanduser()
        if not directory.is_absolute():
            directory = Path(config["rootdir"]).expanduser() / f"Eclipse_{date:%Y%m%d}" / directory
        files = select_masks(date, directory, args.msk_fl, args.fl_time)
        output = Path(args.outdir).expanduser() if args.outdir else archive / f"aia_masks/{date:%Y/%j}"
        targets = [output / f"{args.prefix}_{stamp:%Y%m%d_%H%M%S}.nc4" for _, stamp in files]
        for target in targets:
            if target.exists() and not args.overwrite:
                raise FileExistsError(f"{target} already exists; choose another output directory or --overwrite")
        proxy_path = Path(config["best_primary_proxy"]).expanduser()
        if not proxy_path.is_absolute():
            proxy_path = Path(__file__).parent / "input" / proxy_path
        tags = readsav(str(proxy_path), python_dict=True)["best_primary_tag"]
        data = load_fism2(download_fism2(archive, date, root_url))
        bins = configured_bins(config)
        for (mask, stamp), target in zip(files, targets):
            if args.verbose:
                print(f"Processing {mask}", flush=True)
            write_masked(target, stamp, data, mask, tags, bins, config.get("requiredWL", ()))
            print(target, flush=True)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"FISM2: {error}\n")


if __name__ == "__main__":
    main()
