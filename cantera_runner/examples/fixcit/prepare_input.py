"""Verify or rebuild the observation table from the Brune et al. (2024) archive."""

import argparse
from hashlib import sha256
from http.client import HTTPException
import os
from pathlib import Path
from shutil import copyfileobj
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen
from zipfile import ZipFile

from .observations import WIDE_CSV


ARCHIVE_NAME = "brune-et-al-focused-isoprene-experiment-at-the-california-institute-of-technology-fixcit-photochemical-box-modeling-2024"
ARCHIVE_URL = f"https://www.datacommons.psu.edu/download/meteorology/{ARCHIVE_NAME}/{ARCHIVE_NAME}.zip"
ARCHIVE_SHA256 = "042c26ddab29690271b3a2cda9376287621a5d27812e7b4d8a1064b7ec0d08f5"
CSV_SHA256 = "7e56b6d9ee52194f65777be860b12a8aaf130e4cc0f2d8fce80845dcb2d69f45"
MAT_MEMBER = f"{ARCHIVE_NAME}/input-file-matlab/FIX_merge_clean_20200629_20240525_rev.mat"
DOWNLOAD_ATTEMPTS = 5


def verify_digest(path: Path, expected: str) -> None:
    actual = sha256(path.read_bytes()).hexdigest()
    if actual != expected:
        raise ValueError(f"SHA-256 of {path} is {actual}; expected {expected}")


def cached_archive() -> Path:
    base = Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache")
    cache = base / "atmocantera" / "fixcit"
    archive = cache / f"{ARCHIVE_NAME}.zip"
    if archive.is_file():
        try:
            verify_digest(archive, ARCHIVE_SHA256)
        except ValueError:
            print(f"Replacing cached archive with invalid checksum: {archive}")
        else:
            return archive

    cache.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=cache) as temporary:
        download = Path(temporary) / archive.name
        print(f"Downloading the Brune et al. archive to {archive}")
        download_archive(download)
        download.replace(archive)
    return archive


def download_archive(target: Path) -> None:
    """Fetch the archive to ``target``. The server now and then drops a connection or
    stops sending, so a failed or incomplete transfer is tried again."""
    for attempt in range(1, DOWNLOAD_ATTEMPTS + 1):
        try:
            with urlopen(ARCHIVE_URL, timeout=60) as source, target.open("wb") as output:
                copyfileobj(source, output)
            verify_digest(target, ARCHIVE_SHA256)
            return
        except (OSError, HTTPException, ValueError) as error:
            if attempt == DOWNLOAD_ATTEMPTS:
                raise ValueError(f"the Brune et al. archive could not be downloaded ({error})") from error
            print(f"Download attempt {attempt} of {DOWNLOAD_ATTEMPTS} failed ({error}); trying again")


def export_observations(mat: Path, csv: Path) -> None:
    import numpy as np
    import pandas as pd
    from scipy.io import loadmat

    from .observations import FIELD_MAP, wide_column

    fxc = loadmat(str(mat), squeeze_me=True, struct_as_record=False)["fxc"]
    columns = {}
    for key, (field, unit) in FIELD_MAP.items():
        values = np.asarray(getattr(fxc, field), dtype=float).ravel().copy()
        if unit == "s-1":
            values[values > 1.0] = 0.0
        if key != "doy":
            values[values < 0] = 0.0
        columns[wide_column(key, unit)] = values
    pd.DataFrame(columns).to_csv(csv, index=False, float_format="%.6f")


def prepare_input(archive: Path | None = None) -> None:
    if WIDE_CSV.is_file() and sha256(WIDE_CSV.read_bytes()).hexdigest() == CSV_SHA256:
        print(f"Observation table present, SHA-256 verified: {WIDE_CSV}")
        return
    archive = archive if archive is not None else cached_archive()
    verify_digest(archive, ARCHIVE_SHA256)
    with TemporaryDirectory(dir=WIDE_CSV.parent) as temporary:
        mat = Path(temporary) / Path(MAT_MEMBER).name
        csv = Path(temporary) / WIDE_CSV.name
        with ZipFile(archive) as bundle, bundle.open(MAT_MEMBER) as source, mat.open("wb") as target:
            copyfileobj(source, target)
        export_observations(mat, csv)
        verify_digest(csv, CSV_SHA256)
        csv.replace(WIDE_CSV)
    print(f"Rebuilt observation table, SHA-256 verified: {WIDE_CSV}")


def prepare_input_or_exit(archive: Path | None = None) -> None:
    """Run ``prepare_input``; an input that cannot be verified or rebuilt ends the program."""
    try:
        prepare_input(archive)
    except (OSError, ValueError) as error:
        sys.exit(f"FIXCIT input: {error}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="Use an existing ZIP instead of downloading")
    args = parser.parse_args()
    prepare_input_or_exit(args.archive)


if __name__ == "__main__":
    main()
