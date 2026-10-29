"""Flat-JSON serialization for MechBox webapp payloads.

json.dumps is almost right but not quite: Julia's YAML.load (YAML 1.1) reads
exponent floats WITHOUT a decimal point (``2e-9``) as strings, so every float
is emitted here as ``<d>.<ddd...>e±dd`` via ``f"{v:.12e}"`` — a YAML-legal
float that json.loads parses back to the identical double.  Output is a
single line; strings are always quoted, which also keeps lowercase species
keys such as cb05's ``no`` away from YAML 1.1's boolean reading.

Non-finite floats are refused (``TypeError``): ``inf``/``nan`` would cross
the wire as bare tokens that are not JSON — this serializer is the wire
authority and must never emit them.
"""

import math

_ESCAPES = {'"': '\\"', "\\": "\\\\", "\n": "\\n", "\r": "\\r", "\t": "\\t"}


def dumps(obj) -> str:
    """Serialize obj (dict/list/str/float/int) to single-line JSON text."""
    return _encode(obj)


def _encode(value):
    if isinstance(value, dict):
        items = ", ".join(f"{_encode(str(k))}: {_encode(v)}" for k, v in value.items())
        return "{" + items + "}"
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(_encode(v) for v in value) + "]"
    if isinstance(value, str):
        return _encode_string(value)
    if isinstance(value, bool):  # before int: bool is an int subclass
        return "true" if value else "false"
    if isinstance(value, float):
        if not math.isfinite(value):
            raise TypeError(f"jsonflat: refusing non-finite float {value!r}")
        return f"{value:.12e}"
    if isinstance(value, int):
        return str(value)
    raise TypeError(f"jsonflat: cannot serialize {type(value).__name__}")


def _encode_string(s):
    out = ['"']
    for ch in s:
        escape = _ESCAPES.get(ch)
        if escape:
            out.append(escape)
        elif ch < " ":  # other control characters: stripped
            continue
        else:
            out.append(ch)
    out.append('"')
    return "".join(out)
