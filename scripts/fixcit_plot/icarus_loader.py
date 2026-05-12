"""Parse ICARUS-format data files: YAML header + CSV body."""
import io
import yaml
import pandas as pd
from pathlib import Path

NA_VALUES = ['-9999', '-9999.0', '-9999.00', '-9999.000', '-9999.0000']


def load_icarus_file(filepath: str | Path) -> dict:
    """Load an ICARUS data file.

    Returns a dict with keys:
        - 'header': parsed YAML dict
        - 'data': pandas DataFrame
        - 'filepath': Path object
    """
    filepath = Path(filepath)
    with open(filepath, 'r', encoding='utf-8') as f:
        content = f.read()

    # Split on line-aware '---' delimiter for YAML frontmatter
    import re
    parts = re.split(r'^---\s*\n', content, flags=re.MULTILINE)
    if len(parts) >= 3:
        yaml_text = parts[1]
        csv_text = ''.join(parts[2:])  # rest is CSV
    else:
        # No YAML header — treat entire file as CSV
        yaml_text = ''
        csv_text = content

    header = yaml.safe_load(yaml_text) if yaml_text.strip() else {}

    # Parse CSV; use headers from YAML if present
    csv_lines = [line for line in csv_text.strip().splitlines() if line.strip()]
    if not csv_lines:
        data = pd.DataFrame()
    else:
        # Respect skip_headers from YAML header (e.g., CSV has a header row)
        skip_headers_raw = header.get('skip_headers', 0)
        try:
            skip_headers = int(skip_headers_raw)
        except (ValueError, TypeError) as exc:
            raise ValueError(
                f"Invalid skip_headers value in {filepath}: {skip_headers_raw!r}"
            ) from exc
        if skip_headers < 0:
            raise ValueError(
                f"Invalid skip_headers value in {filepath}: {skip_headers} (must be >= 0)"
            )
        if skip_headers > 0:
            csv_lines = csv_lines[skip_headers:]

        col_names = header.get('headers', None)
        if col_names:
            data = pd.read_csv(
                io.StringIO('\n'.join(csv_lines)),
                header=None,
                names=col_names,
                na_values=NA_VALUES,
            )
        else:
            data = pd.read_csv(
                io.StringIO('\n'.join(csv_lines)),
                na_values=NA_VALUES,
            )

    return {'header': header, 'data': data, 'filepath': filepath}


def utc_seconds_to_doy(seconds: pd.Series, doy_base: int = 21) -> pd.Series:
    """Convert seconds-from-midnight-UTC to day-of-year fraction.

    Jan 21 2014 is DOY 21.  seconds / 86400 gives the fractional day.
    """
    return doy_base + seconds / 86400.0
