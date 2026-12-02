"""Run the Chapman and NOx benchmark, then verify the analytical relations."""

from pathlib import Path
import subprocess
import sys

from . import run_chapman_ensemble, verify_analytical


HERE = Path(__file__).resolve().parent
CONFIGURATIONS = ("chapman_constant", "full_constant", "full_diurnal")


def main() -> None:
    simulator_cli = HERE.parents[1] / "cantera_sim.py"
    for case in CONFIGURATIONS:
        print(f"=== {case} ===", flush=True)
        config = HERE / "configs" / f"{case}.yaml"
        subprocess.run([sys.executable, str(simulator_cli), "--config", str(config), "--mode", "sim"],
                       check=True)

    print("=== chapman_ensemble (20 runs x 30 days) ===")
    run_chapman_ensemble.main()
    print("=== analytical checks ===")
    verify_analytical.main()


if __name__ == "__main__":
    main()
