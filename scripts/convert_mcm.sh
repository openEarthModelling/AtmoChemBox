#!/usr/bin/env bash
# Verify both MCM v3.3.1 isoprene chains from a fresh KPP conversion.
# Troe fitting varies in the last digits with numerical libraries. The YAML
# comparison allows 1e-12 relative tolerance for floats and exact structure.
set -euo pipefail
cd "$(dirname "$0")/.."
src=origin_mechanisms/mcm_v3.3.1
reference=mechanisms/mcm_v3.3.1
paper=cantera_runner/examples/mcm
audit=julia_runner/output/data/mcm_isoprene_tuvx/photolysis_mapping_audit.csv
postprocess=kpp_cantera_converter.postprocess
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

check() { python3 -m "$postprocess.compare" "$1" "$2" --rtol 1e-12; }

python3 kpp_cantera_converter.py "$src/mcm_isoprene.kpp" \
    -f "$src/constants_mcm.f90" --dialect mcm -o "$tmp/converted.yaml"
check "$tmp/converted.yaml" "$reference/mcm_isoprene_converted_v2.yaml"
check "$tmp/converted.yaml" "$paper/mcm_isoprene_converted_v2.yaml"

python3 -m "$postprocess.extend" "$tmp/converted.yaml" "$tmp/ch3ono.yaml"
check "$tmp/ch3ono.yaml" "$paper/mcm_isoprene_ch3ono_v2.yaml"
python3 -m "$postprocess.chamber" "$tmp/ch3ono.yaml" "$tmp/chamber.yaml"
check "$tmp/chamber.yaml" "$paper/mcm_isoprene_ch3ono_chamber.yaml"

python3 -m "$postprocess.mcm_tuvx" --input "$tmp/converted.yaml" \
    --output "$tmp/tuvx.yaml" --audit "$tmp/audit.csv"
check "$tmp/tuvx.yaml" "$reference/mcm_isoprene_tuvx.yaml"
mkdir -p "$(dirname "$audit")"
cp "$tmp/audit.csv" "$audit"
echo "convert_mcm: OK"
