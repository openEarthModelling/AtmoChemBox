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


def test_fixcit_config_saves_all_rates_for_budget_source():
    source = SCRIPT.read_text()
    assert "'output_index_mode': 'cantera'" in source
    assert "'save_all_rates': True" in source
    assert "'all_rates': 'all_reaction_rates.csv'" in source


def test_fixcit_records_rates_every_ten_seconds():
    """The default environment step and output interval are both 10 s (--dt)."""
    source = SCRIPT.read_text()
    assert '"--dt", type=float, default=10.0' in source
    assert "'dt_output': args.dt" in source
    assert "'dt_step': args.dt" in source
    assert "dt_step=args.dt" in source
