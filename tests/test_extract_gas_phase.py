"""Tests for gas-phase reaction extraction from GEOS-Chem fullchem.eqn.

The 945 gas / 113 heterogeneous counts asserted here are counts of equation
ROWS in the ``#EQUATIONS`` block of ``fullchem.eqn`` (1058 rows total), NOT of
the reactions the conversion pipeline emits.  The pipeline emits 1080 reactions
from the same file and its summary box reports 977 gas / 103 heterogeneous,
because (a) 22 rows split into two emission channels each (20 gas + 2 het) and
(b) 12 het rows (6 K_MT + 6 K_CLD) are emitted without a Fortran function
name, so the summary criterion (``function_name`` in the rate-constant, written
as ``het-params: {function: ...}``) counts them as gas.  (Every row is emitted:
the ``{}``-comment parser bug that used to silently drop two gas rows was fixed
in ``KPP.lark`` -- see ``test_fullchem_pipeline_reconciliation.py``.)  The full
row-level mapping is pinned in ``test_fullchem_pipeline_reconciliation.py``.

The 14.8.0 family (TestFamily1480) adds 8 het rows — 7 under State_Het calls
(:1809-1815) plus the BARE-name ``CH2O = MDL : K_MDL;`` (:506), matched by the
paren-less ``K_MDL`` pattern — and exactly one gas row (``MDL + OH = HCOOH +
HO2 : 2.4d-12``, the gas-phase tail of the methanediol cycle), giving 946 gas
/ 121 het (1067 rows).
"""

import re
from pathlib import Path

FULLCHEM_EQN = Path("origin_mechanisms/geoschem_14.5.0/fullchem.eqn")
FULLCHEM_EQN_1480 = Path("origin_mechanisms/geoschem_14.8.0/fullchem/fullchem.eqn")

# Patterns that indicate non-gas-phase reactions (cloud/aerosol/sulfur)
HETEROGENEOUS_PATTERNS = [
    "K_MT(", "K_CLD(", "K_MDL", "State_Het", "CloudHet",
    "uptk", "Ars_L1K", "CLOUDPH", "CLOUDET", "kIIR",
]


def _strip_trailing_comment(line):
    """Remove trailing KPP comment blocks {...} from a line.

    Handles multiple comma-separated comment blocks, e.g.:
      PHOTOL(98);     {2023/05/14; Brewer2023; JFB}
      GCARR_ac(2.70d-12, 350.0d0);   {ref1},{ref2}
    """
    result = line.rstrip()
    # Match: optional whitespace, then {..}, then optional whitespace and ,{..} repeating
    m = re.search(r'\s*\{[^}]*\}(?:\s*,\s*\{[^}]*\})*\s*$', result)
    if m:
        result = result[:m.start()]
    return result.rstrip()


def _classify_reactions(filepath):
    """Parse #EQUATIONS section and classify reactions as gas-phase or heterogeneous.

    Handles multi-line reactions by grouping lines until the rate expression
    ends with ';' (after stripping trailing {...} comment blocks).

    Returns (het_count, gas_count).
    """
    het_count = 0
    gas_count = 0
    in_equations = False
    current_reaction_lines = []

    with open(filepath) as f:
        for line in f:
            stripped = line.strip()
            if stripped.startswith("#EQUATIONS"):
                in_equations = True
                continue
            if stripped.startswith("#") and in_equations:
                break  # next section
            if not in_equations or stripped.startswith("//") or not stripped:
                continue

            current_reaction_lines.append(stripped)
            # Strip trailing {...} comments before checking for ';'
            rate_part = _strip_trailing_comment(stripped)
            if rate_part.endswith(";"):
                # End of a reaction -- classify the whole group
                combined = " ".join(current_reaction_lines)
                if any(p in combined for p in HETEROGENEOUS_PATTERNS):
                    het_count += 1
                else:
                    gas_count += 1
                current_reaction_lines = []

    return het_count, gas_count


def test_identify_heterogeneous_reactions():
    """Reactions with K_MT, K_CLD, State_Het, etc. are correctly classified.

    Scans the #EQUATIONS section of fullchem.eqn and groups multi-line reactions
    before classifying them as heterogeneous or gas-phase based on rate-law patterns.

    These are ROW counts of the source file (113 het + 945 gas = 1058 rows), not
    pipeline emission counts -- converting the same file yields 1080 emitted
    reactions (summary box: 977 gas / 103 het).  See
    test_fullchem_pipeline_reconciliation.py for the row <-> emission mapping.
    """
    het_count, gas_count = _classify_reactions(FULLCHEM_EQN)

    # There should be a substantial number of heterogeneous reactions
    assert het_count >= 50, (
        f"Expected >= 50 heterogeneous reactions, got {het_count}"
    )
    # There should be many more gas-phase reactions than heterogeneous ones
    assert gas_count >= 400, (
        f"Expected >= 400 gas-phase reactions, got {gas_count}"
    )
    # Spot-check exact counts (fullchem.eqn has 113 het, 945 gas as of v14.5.0)
    assert het_count == 113, (
        f"Expected 113 heterogeneous reactions, got {het_count}"
    )
    assert gas_count == 945, (
        f"Expected 945 gas-phase reactions, got {gas_count}"
    )
    # Sanity check: gas-phase count should be much larger than heterogeneous
    assert gas_count > het_count, (
        f"Gas-phase ({gas_count}) should outnumber heterogeneous ({het_count})"
    )


def test_extract_script_exists():
    """The extraction script file exists and is importable."""
    script_path = Path("scripts/extract_gas_phase.py")
    assert script_path.exists(), f"Script not found: {script_path}"


def test_extract_script_runs():
    """The extraction script runs successfully and produces correct output."""
    import subprocess
    import tempfile
    import os

    script = "scripts/extract_gas_phase.py"
    input_file = "origin_mechanisms/geoschem_14.5.0/fullchem.eqn"

    with tempfile.TemporaryDirectory() as tmpdir:
        output_file = os.path.join(tmpdir, "fullchem_gas.eqn")
        result = subprocess.run(
            ["python", script, "--input", input_file, "--output", output_file],
            capture_output=True, text=True,
        )
        assert result.returncode == 0, f"Script failed: {result.stderr}"

        # Output file should exist and be non-empty
        assert os.path.getsize(output_file) > 0, "Output file is empty"

        # Output should contain the gas-phase marker
        with open(output_file) as f:
            content = f.read()

        assert "#EQUATIONS" in content, "Output missing #EQUATIONS section"
        assert "fullchem_gas.eqn" in content, "Output missing header"

        # Output should NOT contain heterogeneous rate laws in reaction lines
        for pattern in HETEROGENEOUS_PATTERNS:
            for line in content.splitlines():
                stripped = line.strip()
                # Skip comments and blank lines
                if stripped.startswith("//") or stripped.startswith("#") or not stripped:
                    continue
                assert pattern not in stripped, (
                    f"Heterogeneous pattern '{pattern}' found in gas-phase output: {stripped}"
                )

        # Count gas-phase reactions in the output using same logic
        het_in_output, gas_in_output = _classify_reactions(output_file)

        # No heterogeneous reactions should remain
        assert het_in_output == 0, (
            f"Expected 0 heterogeneous reactions in output, got {het_in_output}"
        )
        # Gas-phase count should match the known gas-phase count
        assert gas_in_output >= 400, (
            f"Expected >= 400 gas-phase reactions in output, got {gas_in_output}"
        )
        assert gas_in_output == 945, (
            f"Expected 945 gas-phase reactions in output, got {gas_in_output}"
        )

        # Output gas count should match input gas count
        _, gas_input = _classify_reactions(input_file)
        assert gas_in_output == gas_input, (
            f"Gas-phase count mismatch: input={gas_input}, output={gas_in_output}"
        )


def test_no_orphan_continuation_lines():
    """Output should not have orphan continuation lines from filtered reactions.

    A continuation line (starting with whitespace) must always be preceded
    by the start of a multi-line reaction in the same output.
    """
    import subprocess
    import tempfile
    import os

    script = "scripts/extract_gas_phase.py"
    input_file = "origin_mechanisms/geoschem_14.5.0/fullchem.eqn"

    with tempfile.TemporaryDirectory() as tmpdir:
        output_file = os.path.join(tmpdir, "fullchem_gas.eqn")
        result = subprocess.run(
            ["python", script, "--input", input_file, "--output", output_file],
            capture_output=True, text=True,
        )
        assert result.returncode == 0, f"Script failed: {result.stderr}"

        # In the #EQUATIONS section, a continuation line (indented, no ':' at start)
        # must follow a non-continuation line that started the reaction
        in_equations = False
        prev_was_reaction_start = False

        with open(output_file) as f:
            for line in f:
                stripped = line.strip()
                if stripped.startswith("#EQUATIONS"):
                    in_equations = True
                    prev_was_reaction_start = False
                    continue
                if stripped.startswith("#") and in_equations:
                    break
                if not in_equations:
                    continue

                # Skip comments and blank lines
                if stripped.startswith("//") or not stripped:
                    prev_was_reaction_start = False
                    continue

                is_continuation = line[0] in (" ", "\t") and ":" not in stripped

                if is_continuation:
                    assert prev_was_reaction_start, (
                        f"Orphan continuation line: {stripped!r}"
                    )
                else:
                    prev_was_reaction_start = True


def test_output_preserves_defvar_and_deffix():
    """Output file should contain #DEFVAR and #DEFFIX sections."""
    import subprocess
    import tempfile
    import os

    script = "scripts/extract_gas_phase.py"
    input_file = "origin_mechanisms/geoschem_14.5.0/fullchem.eqn"

    with tempfile.TemporaryDirectory() as tmpdir:
        output_file = os.path.join(tmpdir, "fullchem_gas.eqn")
        result = subprocess.run(
            ["python", script, "--input", input_file, "--output", output_file],
            capture_output=True, text=True,
        )
        assert result.returncode == 0, f"Script failed: {result.stderr}"

        with open(output_file) as f:
            content = f.read()

        assert "#DEFVAR" in content, "Output missing #DEFVAR section"
        assert "#DEFFIX" in content, "Output missing #DEFFIX section"

        # Spot-check: some known species from #DEFVAR should be present
        assert "ACTA" in content, "Missing species ACTA from #DEFVAR"
        assert "NO2" in content, "Missing species NO2 from #DEFVAR"


def test_kpp_wrapper_file_generated():
    """A companion .kpp file should be generated that #INCLUDEs the .eqn file."""
    import subprocess
    import tempfile
    import os

    script = "scripts/extract_gas_phase.py"
    input_file = "origin_mechanisms/geoschem_14.5.0/fullchem.eqn"

    with tempfile.TemporaryDirectory() as tmpdir:
        output_file = os.path.join(tmpdir, "fullchem_gas.eqn")
        result = subprocess.run(
            ["python", script, "--input", input_file, "--output", output_file],
            capture_output=True, text=True,
        )
        assert result.returncode == 0, f"Script failed: {result.stderr}"

        kpp_file = os.path.join(tmpdir, "fullchem_gas.kpp")
        assert os.path.exists(kpp_file), f"KPP wrapper not generated: {kpp_file}"

        with open(kpp_file) as f:
            kpp_content = f.read()

        assert "#INCLUDE atoms.kpp" in kpp_content, (
            "KPP wrapper missing #INCLUDE atoms.kpp"
        )
        assert "#INCLUDE fullchem_gas.eqn" in kpp_content, (
            "KPP wrapper missing #INCLUDE fullchem_gas.eqn"
        )


def test_cli_interface():
    """Test CLI with default and explicit arguments."""
    import subprocess
    import tempfile
    import os

    script = "scripts/extract_gas_phase.py"

    # Test --help
    result = subprocess.run(
        ["python", script, "--help"],
        capture_output=True, text=True,
    )
    assert result.returncode == 0, "Script --help failed"
    assert "fullchem.eqn" in result.stdout, "Help text missing input file reference"

    # Test with explicit --input and --output
    with tempfile.TemporaryDirectory() as tmpdir:
        output_file = os.path.join(tmpdir, "test_output.eqn")
        result = subprocess.run(
            ["python", script,
             "--input", "origin_mechanisms/geoschem_14.5.0/fullchem.eqn",
             "--output", output_file],
            capture_output=True, text=True,
        )
        assert result.returncode == 0, f"Script failed with explicit args: {result.stderr}"
        assert os.path.exists(output_file), "Output file not created"


def test_heterogeneous_patterns_not_in_output():
    """Output file should not contain any heterogeneous reaction patterns."""
    import subprocess
    import tempfile
    import os

    script = "scripts/extract_gas_phase.py"
    input_file = "origin_mechanisms/geoschem_14.5.0/fullchem.eqn"

    with tempfile.TemporaryDirectory() as tmpdir:
        output_file = os.path.join(tmpdir, "fullchem_gas.eqn")
        result = subprocess.run(
            ["python", script, "--input", input_file, "--output", output_file],
            capture_output=True, text=True,
        )
        assert result.returncode == 0, f"Script failed: {result.stderr}"

        with open(output_file) as f:
            content = f.read()

        # Check that no heterogeneous patterns appear in reaction lines
        for line in content.splitlines():
            stripped = line.strip()
            # Skip comments, blank lines, and section headers
            if (stripped.startswith("//") or stripped.startswith("#")
                    or not stripped):
                continue
            for pattern in HETEROGENEOUS_PATTERNS:
                assert pattern not in stripped, (
                    f"Heterogeneous pattern '{pattern}' found in output: "
                    f"{stripped[:80]}"
                )


# ═══════════════════════════════════════════════════════════════════
# 14.8.0 family — --family parameterization + the K_MDL bare-name row
# ═══════════════════════════════════════════════════════════════════

class TestFamily1480:
    """The 14.8.0 upstream (946 gas / 121 het rows): +8 het rows vs 14.5.0
    — the 5 SO2uptkby*/2 HMS* State_Het calls (:1809-1815) plus the bare
    ``CH2O = MDL : K_MDL;`` (:506) — and +1 gas row: the methanediol
    cycle's gas tail ``MDL + OH = HCOOH + HO2 : 2.4d-12``."""

    def test_classify_counts_1480(self):
        het_count, gas_count = _classify_reactions(FULLCHEM_EQN_1480)
        assert het_count == 121, (
            f"Expected 121 heterogeneous rows in 14.8.0, got {het_count}"
        )
        assert gas_count == 946, (
            f"Expected 946 gas rows in 14.8.0, got {gas_count}"
        )

    def test_delta_vs_1450(self):
        """+9 het / +1 gas exactly (the 14.8.0 mechanism delta)."""
        het_new, gas_new = _classify_reactions(FULLCHEM_EQN_1480)
        het_old, gas_old = _classify_reactions(FULLCHEM_EQN)
        assert (het_new - het_old, gas_new - gas_old) == (8, 1)

    def test_extract_family_1480_removes_k_mdl(self):
        """``--family geoschem_14.8.0`` (defaults derived) strips the
        bare-name K_MDL row along with the 8 new State_Het rows."""
        import subprocess
        import tempfile
        import os

        with tempfile.TemporaryDirectory() as tmpdir:
            output_file = os.path.join(tmpdir, "fullchem_gas.eqn")
            result = subprocess.run(
                ["python", "scripts/extract_gas_phase.py",
                 "--family", "geoschem_14.8.0",
                 "--output", output_file],
                capture_output=True, text=True,
            )
            assert result.returncode == 0, f"Script failed: {result.stderr}"

            with open(output_file) as f:
                content = f.read()
            assert "K_MDL" not in content, (
                "Bare-name K_MDL row leaked into the 14.8.0 gas extract"
            )
            assert "SO2uptkby" not in content
            assert "HMSDecomp" not in content

            het_out, gas_out = _classify_reactions(output_file)
            assert het_out == 0
            assert gas_out == 946

    def test_extract_default_family_unchanged(self):
        """No --family: the 14.5.0 default path (byte-identity guard for
        the existing freeze pipeline)."""
        import subprocess
        import tempfile
        import os

        with tempfile.TemporaryDirectory() as tmpdir:
            output_file = os.path.join(tmpdir, "fullchem_gas.eqn")
            result = subprocess.run(
                ["python", "scripts/extract_gas_phase.py",
                 "--output", output_file],
                capture_output=True, text=True,
            )
            assert result.returncode == 0, f"Script failed: {result.stderr}"
            het_out, gas_out = _classify_reactions(output_file)
            assert (het_out, gas_out) == (0, 945)
