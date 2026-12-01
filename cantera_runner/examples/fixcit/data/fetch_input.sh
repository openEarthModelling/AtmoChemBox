#!/usr/bin/env bash
# Verify the observation table of the FIXCIT chamber simulation, or rebuild it from its source.
#
#   bash cantera_runner/examples/fixcit/data/fetch_input.sh [python]
#
# d789025_wide.csv next to this script is part of the repository. When its
# SHA-256 is the expected one, this script only confirms that. Otherwise it
# rebuilds the table:
# 1. downloads the model-input archive of Brune et al. (2024) from Penn State
#    Data Commons (5.9 MB) and checks its SHA-256,
# 2. unpacks it into brune2024/ next to this file,
# 3. derives d789025_wide.csv from it (src/data_extractor.py) and checks
#    that it is the table the paper was run with.
#
# The archive itself is third-party material and is not redistributed: git
# ignores brune2024/*. Cite https://doi.org/10.26208/1HV3-4S20 when you use
# the data.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NAME="brune-et-al-focused-isoprene-experiment-at-the-california-institute-of-technology-fixcit-photochemical-box-modeling-2024"
URL="https://www.datacommons.psu.edu/download/meteorology/$NAME/$NAME.zip"
ZIP_SHA256="042c26ddab29690271b3a2cda9376287621a5d27812e7b4d8a1064b7ec0d08f5"
CSV_SHA256="7e56b6d9ee52194f65777be860b12a8aaf130e4cc0f2d8fce80845dcb2d69f45"
PYTHON="${1:-${PYTHON:-$(command -v python || command -v python3)}}"

TARGET="$HERE/brune2024"
ZIP="$TARGET/$NAME.zip"
MAT="$TARGET/$NAME/input-file-matlab/FIX_merge_clean_20200629_20240525_rev.mat"
CSV="$HERE/d789025_wide.csv"

sha256() {
    if command -v sha256sum >/dev/null 2>&1; then sha256sum "$1" | cut -d' ' -f1
    else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

if [ -f "$CSV" ] && [ "$(sha256 "$CSV")" = "$CSV_SHA256" ]; then
    echo "Observation table present, SHA-256 verified: $CSV"
    exit 0
fi
echo "Rebuilding $CSV from the archive of Brune et al. (2024)"
if ! "$PYTHON" -c "import numpy, pandas, scipy" 2>/dev/null; then
    echo "Python '$PYTHON' lacks numpy/pandas/scipy, which are needed to derive the table;
create an environment first: see AtmoCantera_v1.0_GMD/README.md" >&2
    exit 1
fi

# download to $1 with curl, else with wget. The server now and then drops a
# connection or stops sending, so a stalled transfer is aborted (less than
# 1 kB/s for a minute) and failed attempts are repeated.
download() {
    if command -v curl >/dev/null 2>&1; then
        local opts=(-fsSL --retry 5 --retry-delay 5 --speed-limit 1000 --speed-time 60)
        if curl --help all 2>/dev/null | grep -q -- '--retry-all-errors'; then
            opts+=(--retry-all-errors)
        fi
        curl "${opts[@]}" -o "$1" "$URL" && return 0
    fi
    if command -v wget >/dev/null 2>&1; then
        wget -q --tries=5 --timeout=60 --read-timeout=60 -O "$1" "$URL" && return 0
    fi
    return 1
}

# 1. the archive; a copy downloaded before is kept
if [ -f "$ZIP" ] && [ "$(sha256 "$ZIP")" = "$ZIP_SHA256" ]; then
    echo "Archive already present: $ZIP"
else
    mkdir -p "$TARGET"
    echo "Downloading the archive of Brune et al. (2024), 5.9 MB"
    if ! download "$ZIP.part"; then
        rm -f "$ZIP.part"
        echo "The download from Penn State Data Commons failed. Run this script again, or download the
archive in a browser from
    https://www.datacommons.psu.edu/commonswizard/MetadataDisplay.aspx?Dataset=6416
put the ZIP into $TARGET and run this script again." >&2
        exit 1
    fi
    if [ "$(sha256 "$ZIP.part")" != "$ZIP_SHA256" ]; then
        rm -f "$ZIP.part"
        echo "The downloaded archive does not have the expected SHA-256; nothing was installed." >&2
        exit 1
    fi
    mv "$ZIP.part" "$ZIP"
fi

# 2. unpack, with the zipfile module of Python (no `unzip` needed)
if [ -f "$MAT" ]; then
    echo "Already unpacked: $TARGET/$NAME/"
else
    "$PYTHON" -m zipfile -e "$ZIP" "$TARGET/"
    echo "Unpacked into $TARGET/$NAME/"
fi

# 3. the observation table read by the chamber simulation
( cd "$HERE/../src" && "$PYTHON" data_extractor.py )
if [ "$(sha256 "$CSV")" != "$CSV_SHA256" ]; then
    echo "The rebuilt table is not the table the paper was run with (SHA-256 $(sha256 "$CSV")); nothing
was changed in the repository. See README.md next to this script." >&2
    exit 1
fi
echo "Rebuilt: $CSV"
