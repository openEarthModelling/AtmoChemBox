"""Compute J values from actinic flux spectra for FIXCIT d789025."""

from pathlib import Path

import numpy as np
import pandas as pd


# H2O2 absorption cross sections (cm^2 / molecule) from JPL 2011 at 298 K
H2O2_XSEC = {
    300: 0.89e-20,
    305: 1.24e-20,
    310: 1.72e-20,
    315: 2.34e-20,
    320: 3.12e-20,
    325: 4.08e-20,
    330: 5.24e-20,
    335: 6.62e-20,
    340: 8.24e-20,
    345: 1.01e-19,
    350: 1.22e-19,
    355: 1.46e-19,
}

# Path to the light flux characterization file
DEFAULT_FLUX_FILE = Path(
    "/home/zhangfan/Project/20251130_KPP2Cantera/KPP2Cantera/REPOS/cantera-simulator"
    "/data/fixcit/d789025/Characterizations"
    "/20131216_LightFluxCharacterization_LFC17_UV-black-lamps--350-nm-centered-_ON100.txt"
)

# DOY range for FIXCIT d789025 experiment (UV lights on at 100% throughout)
DOY_START = 21.9
DOY_END = 22.3
DOY_STEP = 0.01  # ~15-minute resolution


def _load_flux_spectrum(filepath: Path | str) -> pd.DataFrame:
    """Load actinic flux spectrum from ICARUS YAML+CSV file."""
    filepath = Path(filepath)
    with open(filepath, "r") as f:
        lines = f.readlines()

    # Find the CSV header line (first line after the YAML frontmatter)
    csv_start = None
    for i, line in enumerate(lines):
        if line.strip().startswith("nm,ph/nm/cm2/s"):
            csv_start = i
            break

    if csv_start is None:
        raise ValueError(f"Could not find CSV header in {filepath}")

    # Parse CSV data
    data = []
    for line in lines[csv_start + 1 :]:
        line = line.strip()
        if not line:
            continue
        parts = line.split(",")
        if len(parts) != 2:
            continue
        try:
            wavelength = float(parts[0])
            flux = float(parts[1])
            data.append((wavelength, flux))
        except ValueError:
            continue

    return pd.DataFrame(data, columns=["nm", "ph_nm_cm2_s"])


def compute_j_h2o2(flux_file: Path | str | None = None) -> float:
    """Compute J(H2O2 -> 2 OH) from actinic flux spectrum.

    J = integral sigma(lambda) * Phi(lambda) * F(lambda) d(lambda)

    where:
      sigma = H2O2 absorption cross section (cm^2 / molecule)
      Phi   = quantum yield (~1 in UV range)
      F     = photon flux (photons / nm / cm^2 / s)

    Args:
        flux_file: Path to the light flux characterization file.
            Defaults to the FIXCIT d789025 UV-black-lamps ON100 file.

    Returns:
        J in s^-1.
    """
    if flux_file is None:
        flux_file = DEFAULT_FLUX_FILE

    flux_df = _load_flux_spectrum(flux_file)
    wavelengths = flux_df["nm"].values
    flux = flux_df["ph_nm_cm2_s"].values

    # Interpolate cross sections onto the flux wavelength grid
    xsec_wl = np.array(sorted(H2O2_XSEC.keys()), dtype=float)
    xsec_vals = np.array([H2O2_XSEC[wl] for wl in sorted(H2O2_XSEC.keys())], dtype=float)

    # Only integrate over the wavelength range where we have cross section data
    mask = (wavelengths >= xsec_wl.min()) & (wavelengths <= xsec_wl.max())
    wl_sub = wavelengths[mask]
    flux_sub = flux[mask]

    if len(wl_sub) == 0:
        raise ValueError("No overlapping wavelengths between flux spectrum and cross sections")

    # Linear interpolation of cross sections
    sigma_sub = np.interp(wl_sub, xsec_wl, xsec_vals)

    # Quantum yield ~1 across the UV range
    phi = 1.0

    # Integrate: J = sum(sigma * phi * F * d_wl)
    # Use trapezoidal rule
    j_value = np.trapz(sigma_sub * phi * flux_sub, wl_sub)

    return float(j_value)


def get_j_h2o2_timeseries(
    flux_file: Path | str | None = None,
    doy_start: float = DOY_START,
    doy_end: float = DOY_END,
    doy_step: float = DOY_STEP,
) -> pd.DataFrame:
    """Return a constant J_H2O2 timeseries for the FIXCIT experiment.

    For this experiment, UV lights were on at 100% throughout the run,
    so J_H2O2 is constant over time.

    Args:
        flux_file: Path to the light flux characterization file.
        doy_start: Start of DOY range.
        doy_end: End of DOY range.
        doy_step: DOY step size.

    Returns:
        DataFrame with columns ``doy`` and ``j_h2o2_1e4s``
        (J in units of 10^-4 s^-1).
    """
    j_s = compute_j_h2o2(flux_file)
    j_1e4s = j_s * 1.0e4  # convert to 10^-4 s^-1

    doy_values = np.arange(doy_start, doy_end + doy_step / 2, doy_step)
    df = pd.DataFrame({"doy": doy_values, "j_h2o2_1e4s": j_1e4s})

    return df


if __name__ == "__main__":
    j_s = compute_j_h2o2()
    print(f"J_H2O2 = {j_s:.4e} s^-1")
    print(f"J_H2O2 = {j_s * 1e4:.4f} x 10^-4 s^-1")

    ts = get_j_h2o2_timeseries()
    print(f"\nTimeseries: {len(ts)} rows, DOY {ts['doy'].min():.4f} -- {ts['doy'].max():.4f}")
    print(ts.head())
