"""Validate M3 depletion evidence and rank species by error relative to tolerance."""

import csv
import math
from pathlib import Path


_METRICS = (
    "species,scale,noise,limit,error,pass,legacy_peak,legacy_peak_s,"
    "noise_peak,noise_peak_s,interfaces_peak,interfaces_peak_s"
)
_INTEGRALS = "yaml_index,source,batch,legacy,noise,interfaces"


def _rows(path, header, count):
    columns = header.split(",")
    with path.open(encoding="utf-8", newline="") as stream:
        try:
            reader = csv.reader(stream, strict=True)
            if next(reader, None) != columns:
                raise ValueError(f"{path} has an unexpected header")
            rows = list(reader)
        except csv.Error as exc:
            raise ValueError(f"Invalid CSV in {path}") from exc
    if len(rows) != count:
        raise ValueError(f"{path} has {len(rows)} rows, expected {count}")
    for row in rows:
        if len(row) != len(columns) or not all(field.strip() for field in row):
            raise ValueError(f"{path} has an incomplete row")
        yield row


def _numbers(path, key, fields):
    try:
        values = list(map(float, fields))
    except ValueError as exc:
        raise ValueError(f"{path} has a nonnumeric value for {key}") from exc
    if not all(math.isfinite(v) for v in values):
        raise ValueError(f"{path} has a nonfinite value for {key}")
    return values


def _ratios(path, seconds):
    ratios = {}
    for species, scale, noise, limit, error, passed, *peaks in _rows(path, _METRICS, 363):
        if species in ratios:
            raise ValueError(f"{path} repeats {species}")
        scale, noise, limit, error, *peaks = _numbers(path, species, [scale, noise, limit, error, *peaks])
        expected = max(1e-5 * scale, 1e-11, 5 * noise)
        if min(scale, noise, error) < 0 or not math.isclose(limit, expected, rel_tol=1e-12):
            raise ValueError(f"{path} has invalid metrics for {species}")
        if any(t < 0 or t > seconds or t % 60 for t in peaks[1::2]):
            raise ValueError(f"{path} has invalid peak times for {species}")
        if passed != "True" or error > limit:
            raise ValueError(f"{path} failed for {species} with error {error} and limit {limit}")
        ratios[species] = error / limit
    return ratios


def _channels(path):
    channels = {}
    sources = set()
    for index, source, batch, *fluxes in _rows(path, _INTEGRALS, 123):
        if not index.isdecimal() or int(index) <= 0 or int(index) in channels or source in sources:
            raise ValueError(f"{path} has a duplicate or invalid channel {index} {source}")
        _numbers(path, source, fluxes)
        channels[int(index)] = (source, batch)
        sources.add(source)
    return channels


def trajectory_summary(root: Path) -> list[dict]:
    """Return the worst error/limit ratio for each fullchem 14.8.0 variant and duration."""
    summary = []
    identities = None
    for variant in ("bath", "native"):
        for seconds in (60, 3600, 86400, 345600):
            metrics = root / variant / f"metrics_{seconds}.csv"
            integrals = root / variant / f"integrals_{seconds}.csv"
            ratios = _ratios(metrics, seconds)
            channels = _channels(integrals)
            if identities is None:
                identities = (ratios.keys(), channels)
            if ratios.keys() != identities[0]:
                raise ValueError(f"{metrics} has a different species set")
            if channels != identities[1]:
                raise ValueError(f"{integrals} has different channel assignments")
            worst = max(ratios, key=ratios.get)
            summary.append(dict(variant=variant, seconds=seconds, species=len(ratios),
                                channels=len(channels), worst_species=worst,
                                max_ratio=ratios[worst]))
    return summary
