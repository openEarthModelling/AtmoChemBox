"""Tests for webapp.jsonflat — single-line JSON with YAML-1.1-safe floats.

Julia's YAML.load implements YAML 1.1, which reads exponent floats WITHOUT a
decimal point (``2e-9``) back as strings; jsonflat therefore formats every
float with a dot (``2.000000000000e-09``), parseable identically by
json.loads and YAML.load.
"""

import json
import re

from webapp.jsonflat import dumps


def test_dumps_roundtrips_through_json_loads():
    s = dumps({"a": 2e-9, "b": "x\"y"})
    assert json.loads(s) == {"a": 2e-9, "b": "x\"y"}


def test_dumps_floats_carry_a_decimal_dot():
    s = dumps({"a": 2e-9, "b": "x\"y"})
    m = re.search(r'"a": (-?\d+\.\d+e[+-]\d+)', s)
    assert m, s
    assert float(m.group(1)) == 2e-9


def test_dumps_output_is_single_line():
    s = dumps({"a": 2e-9, "b": "x\"y"})
    assert "\n" not in s
