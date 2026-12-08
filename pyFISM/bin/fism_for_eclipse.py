#!/usr/bin/env python3
"""Compatibility entry point; also available as `fism-for-eclipse`."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from pyFISM.cli import main
from pyFISM.fism2 import download_fism2, load_fism2


def get_FISM_results(archive, ydoy, remURL, verb=0):
    return load_fism2(download_fism2(archive, ydoy, remURL))


if __name__ == "__main__":
    main()
