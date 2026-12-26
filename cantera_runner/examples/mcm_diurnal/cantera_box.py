"""Concentration box using AtmoCantera kinetics and SUNDIALS CVODE/BDF."""

import csv
from functools import lru_cache
from importlib.util import find_spec
import re
from time import perf_counter

import cantera as ct
import numpy as np
from scipy.sparse import coo_matrix

# Register each Cantera extension once, sharing the runtime’s ENV_STATE.
if find_spec("custom_rates"):
    import custom_rates
else:
    from cantera_runner import custom_rates
from . import scenario
from .build import ROOT, replace_once

BATH = {"N2", "O2", "H2O", "M", "PROD"}
REACTION_TAG = re.compile(r"^# (\d+)(?: \(Channel \d+\))?: ", re.MULTILINE)


def prepare_yaml(raw):
    """Preserve the source MCM rates at the prescribed temperature and density."""
    text = raw.read_text()
    start = text.index("# 1: O = O3\n")
    stop = text.index("# 2: O + O3 = PROD\n", start)
    ozone = text[start:stop]
    ozone = replace_once(ozone, "    efficiencies: {N2: 1.0, O2: 1.0714285714285716}\n",
                         "    efficiencies: {N2: 1.0, O2: 1.0714285714285716}\n    default-efficiency: 0.0\n")
    text = text[:start] + ozone + text[stop:]
    offsets = [m.start() for m in REACTION_TAG.finditer(text)] + [len(text)]
    blocks = [specialize_falloff(text[a:b]) for a, b in zip(offsets[:-1], offsets[1:])]
    # KMT11 has one native Arrhenius channel and one pressure-dependent
    # channel. Specialization makes both elementary with the same equation.
    for i, block in enumerate(blocks):
        if block.startswith("# 29 (Channel ") and "    duplicate: true\n" not in block:
            blocks[i] = block + "    duplicate: true\n"
    path = raw.with_name("benchmark.yaml")
    path.write_text(text[:offsets[0]] + "".join(blocks))
    return path


def specialize_falloff(block):
    if "\n    type: falloff\n" not in block:
        return block
    # The converter records the exact symbolic expression before fitting a
    # Cantera Troe form. At fixed T and M it is an ordinary rate coefficient.
    expanded = re.search(r"^# Expanded Rate Expression: (.+)$", block, re.MULTILINE)[1]
    rate = mcm_falloff_coefficient(expanded)
    if not np.isfinite(rate) or rate <= 0:
        raise ValueError(f"Invalid MCM falloff coefficient: {block.splitlines()[0]}")
    block = block.replace(" (+M)", "")
    block = re.sub(r"^    (?:type: falloff|low-P-rate-constant:.*|high-P-rate-constant:.*|Troe:.*)\n",
                   "", block, flags=re.MULTILINE)
    return block + f"    rate-constant: {{A: {rate:.17e}, b: 0.0, Ea: 0.0}}\n"


@lru_cache
def mcm_falloff_coefficient(expanded):
    import sympy as sp

    if re.sub(r"\b(?:[eE][+-]?\d+|exp|log|cos|M|T|ZENITH)\b|[0-9.eE+*/()\-\s]", "", expanded):
        raise ValueError(f"Unexpected MCM falloff expression: {expanded}")
    temperature, density, zenith = sp.symbols("T M ZENITH")
    expression = sp.sympify(expanded, locals={"T": temperature, "M": density, "ZENITH": zenith})
    # Comments on split rows contain the full expression. Keep the single
    # M-dependent term and leave independent Arrhenius and J rows untouched.
    terms = [term for term in sp.Add.make_args(expression) if term.has(density) and not term.has(zenith)]
    if len(terms) != 1:
        raise ValueError(f"Expected one MCM falloff term: {expanded}")
    return float(terms[0].subs({temperature: scenario.TEMPERATURE, density: scenario.AIR_CGS}))


def load(path):
    gas = ct.Solution(str(path))
    tags = np.array([int(tag) for tag in REACTION_TAG.findall(path.read_text())])
    if len(tags) != gas.n_reactions:
        raise ValueError("YAML reaction labels and Cantera rates have different lengths")
    return gas, tags


class ConcentrationBox:
    """Evolve trace concentrations with a constant total third-body density."""

    def __init__(self, gas, concentrations):
        self.gas = gas
        self.active = np.array([i for i, name in enumerate(gas.species_names) if name not in BATH])
        self.names = [gas.species_names[i] for i in self.active]
        self.n2 = gas.species_index("N2")
        self.o2 = gas.species_index("O2")
        self.h2o = gas.species_index("H2O")
        self.air = scenario.AIR_CGS / (ct.avogadro * 1e-6)
        self.ppbv = self.air * 1e-9
        self.weights = gas.molecular_weights
        self.concentrations = np.zeros(gas.n_species)
        self.concentrations[self.o2] = self.air * scenario.OXYGEN
        self.concentrations[self.h2o] = self.air * scenario.WATER
        self.bath = self.air - self.concentrations.sum()
        unknown = concentrations.keys() - set(self.names)
        if unknown:
            raise ValueError(f"Unknown trace species: {sorted(unknown)}")
        self.initial = np.array([concentrations.get(name, 0.0) for name in self.names])
        self.forcing = None
        gas.TP = scenario.TEMPERATURE, scenario.PRESSURE
        self.set_state(self.initial)

    def set_state(self, ppbv):
        trace = ppbv * self.ppbv
        self.concentrations[self.active] = trace
        self.concentrations[self.n2] = self.bath - trace.sum()
        # CVODE may query slightly negative trial concentrations. Preserve
        # them in the RHS rather than clipping the stage state at zero.
        self.gas.set_unnormalized_mole_fractions(self.concentrations / self.air)
        self.gas.TD = scenario.TEMPERATURE, self.concentrations @ self.weights

    @staticmethod
    def set_zenith(angle):
        custom_rates.ENV_STATE["zenith"] = angle

    def set_solar_grid(self, start, end, step):
        knots = np.arange(start, end + 1, step)
        self.forcing = (knots, np.cos([scenario.zenith(t) for t in knots]))

    def update_solar(self, time):
        if self.forcing is not None:
            self.set_zenith(np.arccos(np.interp(time, *self.forcing)))

    def rhs(self, time, ppbv, output):
        self.update_solar(time)
        self.set_state(ppbv)
        output[:] = self.gas.net_production_rates[self.active] / self.ppbv

    def jacobian_pattern(self):
        index = {name: i for i, name in enumerate(self.names)}
        entries = {(i, i) for i in index.values()}
        for reaction in self.gas.reactions():
            net = {name for name in reaction.reactants.keys() | reaction.products.keys()
                   if reaction.reactants.get(name) != reaction.products.get(name)}
            depends = reaction.reactants.keys() | reaction.orders.keys()
            if reaction.reversible:
                depends |= reaction.products.keys()
            if reaction.third_body:
                efficiencies = reaction.third_body.efficiencies
                default = reaction.third_body.default_efficiency
                if efficiencies.get("N2", default) != default:
                    depends.add("N2")
                depends.update(name for name, efficiency in efficiencies.items() if efficiency != default)
            # N2 is the difference between the fixed bath and the trace total.
            rows = [index[name] for name in net & index.keys()]
            columns = index.values() if "N2" in depends else (index[s] for s in depends & index.keys())
            entries.update((i, j) for j in columns for i in rows)
        i, j = zip(*entries)
        n = len(index)
        return coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n)).tocsc()

    def sparse_jacobian(self, pattern):
        rows = self.active[pattern.indices]
        columns = np.repeat(self.active, np.diff(pattern.indptr))

        def evaluate(time, ppbv, rhs, output):
            self.update_solar(time)
            self.set_state(ppbv)
            partial = self.gas.net_production_rates_ddCi
            output[:] = np.asarray(partial[rows, columns]).ravel() - partial[rows, self.n2].toarray().ravel()

        return evaluate


def write_table(path, headings, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(headings)
        writer.writerows(rows)


def run(path, out, start, end, step, rtol, atol, *, checkpoints=(), initial=None):
    started = perf_counter()
    from sksundae.cvode import CVODE

    scenario.validate_checkpoints(checkpoints, start, end)
    ct.use_sparse(True)
    box = ConcentrationBox(load(path)[0], scenario.INITIAL if initial is None else initial)
    box.set_solar_grid(start, end, step)
    pattern = box.jacobian_pattern()
    solver = CVODE(box.rhs, jacfn=box.sparse_jacobian(pattern), linsolver="sparse", sparsity=pattern,
                   nthreads=1, rtol=rtol, atol=atol, max_num_steps=100000,
                   max_step=scenario.CONTINUOUS_MAX_STEP if checkpoints else 0.0)
    monitors = np.array([box.names.index(name) for name in scenario.MONITORS])
    state = box.initial.copy()
    box.update_solar(start)
    status = solver.init_step(start, state)
    if not status.success:
        raise RuntimeError(str(status))
    initialization = perf_counter() - started

    solve_time = 0.0
    rows = [] if checkpoints else [(start, *state[monitors])]
    marks = []
    targets = checkpoints or range(start + scenario.OUTPUT_STEP, end + scenario.OUTPUT_STEP, scenario.OUTPUT_STEP)
    for next_time in targets:
        next_time = min(next_time, end)
        before = perf_counter()
        status = solver.step(next_time, tstop=next_time if checkpoints else end)
        solve_time += perf_counter() - before
        if not status.success or abs(status.t - next_time) > 1e-8 or not np.isfinite(status.y).all():
            raise RuntimeError(f"CVODE failed to reach {next_time} s\n{status}")
        state = status.y
        rows.append((next_time, *state[monitors]))
        if checkpoints:
            marks.append((next_time, solve_time, status.nfev, status.njev))
    headings = ("time_s", *scenario.MONITORS)
    write_table(out / "states.csv", headings, rows[-1:] if checkpoints else rows)
    if checkpoints:
        write_table(out / "checkpoint_states.csv", headings, rows)
        write_table(out / "checkpoints.csv", ("time_s", "integration_s", "rhs_calls", "jacobian_calls"), marks)
    write_table(out / "solver.csv", ("initialization_s", "integration_s", "rhs_calls", "jacobian_calls"),
                [(initialization, solve_time, status.nfev, status.njev)])


if __name__ == "__main__":
    from pathlib import Path
    import sys

    yaml, out, start, end, step, rtol, atol, *checkpoints = sys.argv[1:]
    run(Path(yaml), Path(out), int(start), int(end), int(step), float(rtol), float(atol),
        checkpoints=tuple(map(int, checkpoints)))
