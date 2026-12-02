#!/usr/bin/env bash
# Run the FIXCIT manuscript case, or both no-dilution sensitivity cases.
# Usage: bash cantera_runner/examples/fixcit/run_all.sh [python] [paper|sensitivity]
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON="${1:-${PYTHON:-$(command -v python || command -v python3)}}"
if [[ "$PYTHON" == */* && "$PYTHON" != /* ]]; then
    PYTHON="$PWD/$PYTHON"
fi
cd "$HERE/../../.."
exec "$PYTHON" -m cantera_runner.examples.fixcit.run --case "${2:-paper}"
