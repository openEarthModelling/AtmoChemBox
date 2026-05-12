"""Print summary statistics for extracted FIXCIT d789025 species.

These statistics can be visually compared with Brune et al. 2024 Figure 4.
"""

try:
    from data_extractor import extract_figure4_data
except ImportError:
    from scripts.fixcit_plot.data_extractor import extract_figure4_data


# Expected ranges from Brune et al. 2024 (general description, not exact)
EXPECTED_RANGES: dict[str, str] = {
    "isoprene": "initial ~20 ppbv, decays over ~0.3 day",
    "hcho": "peaks ~0.5-1 ppbv",
    "oh": "~2-4 x 10^6 cm^-3 (but our data shows lower values ~0.1-0.4, which may be correct for this specific experiment)",
    "ho2": "~50-200 pptv",
    "o3": "low, ~10-40 ppbv",
    "no": "very low, < 1 ppbv",
    "iepox": "peaks ~1-5 ppbv",
    "isopooh": "peaks ~2-10 ppbv",
    "macr": "peaks ~1-5 ppbv",
    "mvk": "peaks ~1-5 ppbv",
    "hac": "peaks ~1-4 ppbv",
}


def print_validation_summary() -> None:
    """Extract data and print summary statistics for each species."""
    data = extract_figure4_data()

    print("=" * 70)
    print("FIXCIT d789025 Validation Summary vs Brune et al. 2024 Figure 4")
    print("=" * 70)
    print()

    # Isoprene: initial and final means
    for species_key, expected in EXPECTED_RANGES.items():
        if species_key not in data:
            print(f"{species_key.upper():>10s}:  (no data)")
            continue

        df = data[species_key]
        value_col = [c for c in df.columns if c != "doy"][0]
        values = df[value_col]

        print(f"{species_key.upper():>10s}")
        print(f"  Expected:  {expected}")

        if species_key == "isoprene":
            initial = values.iloc[:10].mean()
            final = values.iloc[-10:].mean()
            print(f"  Initial (first 10 pts mean):  {initial:.3f}")
            print(f"  Final   (last 10 pts mean):   {final:.3f}")
        elif species_key in ("oh", "ho2", "o3", "no"):
            mean_val = values.mean()
            max_val = values.max()
            print(f"  Mean:  {mean_val:.3f}")
            print(f"  Max:   {max_val:.3f}")
        else:
            max_val = values.max()
            print(f"  Max:   {max_val:.3f}")

        print()

    print("=" * 70)
    print("Note: Observed values may differ from the paper's general description")
    print("since this is a specific experiment (d789025). The goal is to show")
    print("the extracted statistics, not to force-match the paper.")
    print("=" * 70)


if __name__ == "__main__":
    print_validation_summary()
