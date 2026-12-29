#!/usr/bin/env python3
"""Generate FISM2-Eclipse spectra as FISM_MASKED_*.nc4; run from any directory."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
from fism.cli import main
from fism.fism2 import download_fism2, load_fism2


def get_FISM_results(archive, ydoy, remURL, verb=0):
    return load_fism2(download_fism2(archive, ydoy, remURL))


if __name__ == "__main__":
    main()
