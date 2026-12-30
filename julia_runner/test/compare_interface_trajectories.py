"""Compare like-for-like fullchem depletion runs. All concentrations use mol/m³."""

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from ruamel.yaml import YAML

ROOT = Path(__file__).resolve().parents[2]
DB = ROOT / "origin_mechanisms/geoschem_14.8.0/species_database.yml"
TABLE = ROOT / "julia_runner/src/GEOS_Chem/interfaces/sources.tsv"
FAMILIES = ("N", "S", "Cl", "Br", "I")
# Tracer conventions in fullchem.eqn. N2 is a carrier. The P/L counters
# and the INDIOL product of nitrate hydrolysis carry no material here.
SUPPLEMENTS = {
    "N": "HONIT IONITA MONITA NIT NITs",
    "Cl": "SALACL SALCCL",
    "S": "SALASO2 SALCSO2 SALASO3 SALCSO3 SO4s",
}


def family_weights(names):
    yaml = YAML(typ="safe", pure=True)
    yaml.allow_duplicate_keys = True
    db = yaml.load(DB)
    weights = pd.DataFrame(0, index=names, columns=FAMILIES)
    for name in names:
        if name == "N2":
            continue
        formula = db.get(name, {}).get("Formula", "")
        for atom, count in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
            if atom in FAMILIES:
                weights.loc[name, atom] += int(count or 1)
    for atom, species in SUPPLEMENTS.items():
        weights.loc[species.split(), atom] = 1
    return weights


def check_alkalinity(directory, seconds, states, flux):
    # In this fixture both bins switch off by the first refresh. R1 and R4
    # consume two equivalents despite the first-order dependence on the bin.
    budgets = []
    for side, frame in states.items():
        for species, start in (("SALAAL", 1), ("SALCAL", 4)):
            rates = flux.loc[start:start + 2, side]
            demand = rates.sum() + rates.loc[start]
            loss = frame[species].iloc[0] - frame[species].iloc[-1]
            if demand <= 0 or loss <= 0 or frame[species].iloc[1:].max() * 6.02214076e17 >= 1:
                raise ValueError(f"unexpected depletion for {side} {species}")
            if directory.name == "native":
                np.testing.assert_allclose(demand, loss, rtol=1e-3, atol=0)
            budgets.append((side, species, demand, loss, demand - loss))
    if seconds > 60:
        first = pd.read_csv(directory / "integrals_60.csv", index_col="yaml_index")
        for side in states:
            np.testing.assert_allclose(flux.loc[1:6, side], first.loc[1:6, side], rtol=1e-10, atol=0)
    columns = ["backend", "species", "integrated_demand", "inventory_loss", "residual"]
    pd.DataFrame(budgets, columns=columns).to_csv(directory / f"alkalinity_{seconds}.csv", index=False)


def bath_exchange(directory, seconds, sources, flux, family):
    external = sources.co_reactant.str.startswith("bath:")
    names = sources.loc[external, "co_reactant"].str.removeprefix("bath:")
    equivalents = 1 + sources.loc[external, "rate_function"].isin(("K_MT(1)", "K_MT(4)")).astype(int)
    budgets = []
    for side, totals in family.items():
        path = directory / side / f"withdrawals_{seconds}.csv"
        withdrawn = pd.read_csv(path, index_col="species").withdrawn_mol_m3
        demand = (flux.loc[external, side] * equivalents).groupby(names).sum()
        pd.testing.assert_index_equal(demand.index, withdrawn.sort_index().index, check_names=False)
        residual = demand - withdrawn
        if not np.isfinite(residual).all():
            raise ValueError(f"invalid bath exchange for {side}")
        for atom, bins in (("Br", ["BrSALA", "BrSALC", "HBr"]), ("Cl", ["SALACL", "SALCCL", "HCl"])):
            inventory = totals[f"{side}_{atom}"]
            drift = inventory.iloc[-1] - inventory.iloc[0]
            print(f"{seconds}s {side} {atom} drift={drift:.6g} "
                  f"after bath exchange={drift - residual[bins].sum():.6g} mol/m³")
        budgets.append(pd.DataFrame({"backend": side, "integrated_demand": demand,
                                     "withdrawn": withdrawn, "residual": residual}))
    pd.concat(budgets).to_csv(directory / f"exchange_{seconds}.csv", index_label="species")


def compare(directory, seconds):
    def read(side, kind):
        with (directory / side / f"{kind}_{seconds}.csv").open() as stream:
            columns = stream.readline().strip().split(",")
            data = pd.DataFrame(np.loadtxt(stream, delimiter=","), columns=columns)
        if kind == "flux":
            data["yaml_index"] = data["yaml_index"].astype(int)
        data = data.set_index(columns[0])
        if not data.index.is_unique or not np.isfinite(data.to_numpy()).all():
            raise ValueError(f"invalid {side} {kind} output")
        return data

    sides = ("legacy", "noise", "interfaces")
    states = {side: read(side, "states") for side in sides}
    old, tight, new = states.values()
    if len(old.columns) != 363 or not np.array_equal(old.index, np.arange(0, seconds+1, 60)):
        raise ValueError("incomplete mechanism or time grid")
    for other in (tight, new):
        pd.testing.assert_index_equal(old.index, other.index)
        pd.testing.assert_series_equal(old.iloc[0].sort_index(), other.iloc[0].sort_index(),
                                       check_exact=True)
    scale = old.abs().max()
    noise = (old - tight).abs().max()
    delta = (old - new).abs()
    limit = np.maximum(np.maximum(1e-5 * scale, 1e-11), 5 * noise)
    passed = delta.max() <= limit
    first = delta.gt(limit).any(axis=1)
    onset = first.idxmax() if first.any() else None
    metrics = pd.DataFrame({"scale": scale, "noise": noise, "limit": limit,
                            "error": delta.max(), "pass": passed})
    weights = family_weights(old.columns)
    family = {}
    for side, frame in states.items():
        metrics[f"{side}_peak"] = frame.max()
        metrics[f"{side}_peak_s"] = frame.idxmax()
        family[side] = (frame @ weights).add_prefix(f"{side}_")
    metrics.to_csv(directory / f"metrics_{seconds}.csv", index_label="species")
    pd.concat(family.values(), axis=1).to_csv(directory / f"families_{seconds}.csv")
    table = pd.read_csv(TABLE, sep="\t")
    sources = table[table.mechanism == "fullchem-14.8.0"].set_index("yaml_index")
    flux = sources[["source", "batch"]].copy()
    for side in sides:
        values = read(side, "flux")
        pd.testing.assert_index_equal(values.index, sources.index)
        flux[side] = values.integral_mol_m3
    check_alkalinity(directory, seconds, states, flux)
    if directory.name == "bath":
        bath_exchange(directory, seconds, sources, flux, family)
    flux.to_csv(directory / f"integrals_{seconds}.csv")
    worst = (metrics.error / limit).idxmax()
    print(f"{directory.name} {seconds}s {passed.sum()}/{len(passed)} "
          f"max error/limit={metrics.error[worst] / limit[worst]:.6g} ({worst})")
    if onset is not None:
        print(f"first crossing at {onset}s", delta.loc[onset][delta.loc[onset] > limit].to_dict())
        print(metrics.loc[~passed, ["scale", "error", "limit"]])
    return passed.all()


if __name__ == "__main__":
    results = [compare(Path(sys.argv[1]) / variant, duration)
               for variant in ("bath", "native") for duration in (60, 3600, 86400, 345600)]
    sys.exit(0 if all(results) else 1)
