#!/usr/bin/env bash
# Regenerate and gate EVERY converted mechanism output in this repo, in
# order:
#   [1/6] WRF-Chem v4.8.0        — 30 YAMLs, byte-gated      (convert_wrf_chem.sh)
#   [2/6] GEOS-Chem 14.5.0       — extract + het freeze      (convert_geoschem.sh)
#   [3/6] GEOS-Chem 14.8.0       — extract + het freeze      (convert_geoschem.sh)
#   [4/6] GEOS-Chem 14.8.0 carbon — 1 YAML, byte-gated       (convert_carbon.sh)
#   [5/6] GEOS-Chem 14.8.0 Hg    — 1 YAML, byte-gated        (convert_hg.sh)
#   [6/6] MCM v3.3.1 isoprene    — converter + tuvx chain    (convert_mcm.sh)
# Each family script gates its own outputs (see their headers for the
# gate semantics); the first failure aborts the run with the committed
# outputs left untouched.
set -euo pipefail
cd "$(dirname "$0")/.."

echo "convert_all [1/6] WRF-Chem v4.8.0 (30 mechanisms)"
bash scripts/convert_wrf_chem.sh
echo
echo "convert_all [2/6] GEOS-Chem 14.5.0 fullchem"
bash scripts/convert_geoschem.sh geoschem_14.5.0
echo
echo "convert_all [3/6] GEOS-Chem 14.8.0 fullchem"
bash scripts/convert_geoschem.sh geoschem_14.8.0
echo
echo "convert_all [4/6] GEOS-Chem 14.8.0 carbon"
bash scripts/convert_carbon.sh
echo
echo "convert_all [5/6] GEOS-Chem 14.8.0 Hg"
bash scripts/convert_hg.sh
echo
echo "convert_all [6/6] MCM v3.3.1 isoprene chain"
bash scripts/convert_mcm.sh
echo
echo "convert_all: OK — all six conversion chains regenerated and gated"
