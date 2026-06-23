"""The --save-all-species flag must appear in fixcit_simulate.py --help."""
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "examples" / "fixcit" / "src" / "fixcit_simulate.py"


def test_save_all_species_flag_in_help():
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--help"],
        capture_output=True, text=True, timeout=60,
    )
    assert result.returncode == 0, result.stderr
    assert "--save-all-species" in result.stdout, (
        "--save-all-species flag missing from fixcit_simulate.py --help"
    )
