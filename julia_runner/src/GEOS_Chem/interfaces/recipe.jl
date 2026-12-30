struct RHInterpolation
    low_rh::Float64
    low_gamma::Float64
    high_rh::Float64
    high_gamma::Float64
end

_gamma(value::Float64, rh) = value
function _gamma(g::RHInterpolation, rh)
    rh <= g.low_rh && return g.low_gamma
    rh >= g.high_rh && return g.high_gamma
    return g.low_gamma + (g.high_gamma - g.low_gamma) * (rh - g.low_rh) /
           (g.high_rh - g.low_rh)
end

struct SurfaceTerm
    id::Symbol
    term_id::Int
    bin::Int
    gamma::Union{Float64,RHInterpolation}
end

struct CloudTerm
    term_id::Int
    gamma_liq::Float64
    gamma_ice::Float64
    branch_liq::Float64
    branch_ice::Float64
end

struct Recipe{N}
    mechanism::Symbol
    variant::Symbol
    source::Symbol
    channel::Symbol
    yaml_index::Int
    equation::String
    rate_function::Symbol
    mw::Float64  # g/mol
    surfaces::NTuple{N,SurfaceTerm}
    cloud::CloudTerm
end

const _FREEZES = (
    (variant=:standard, line=12582,
     digest="7255058786c94b549723a677af048050732fe61da82731d7e3eb04262eea85ca"),
    (variant=:unstripped, line=12592,
     digest="17ba70e14bece6885915009c1eaf812294aa74ce9c257b509b0970613f6cd192"),
)

const _R784_GROUPS = (
    (("DU1", "DU2", "DU3", "DU4", "DU5", "DU6", "DU7"), "const"),
    (("SUL",), "const"), (("BKC",), "const"), (("ORC",), "const"),
    (("SSA", "SSC"), "rh"), (("SLA", "IIC"), "const"),
)

function _require_keys(record, expected...)
    keys(record) == Set(expected) ||
        throw(ArgumentError("R784.c1 expected fields $expected, found $(keys(record))"))
end

function _surface_terms(terms, groups)
    surfaces = SurfaceTerm[]
    for (term_id, (names, kind)) in enumerate(groups)
        term = terms[term_id]
        _require_keys(term, "surfaces", "gamma")
        Tuple(term["surfaces"]) == names ||
            throw(ArgumentError("R784.c1 unexpected surfaces for term $term_id"))
        _require_keys(term["gamma"], kind)
        spec = term["gamma"][kind]
        gamma = kind == "const" ? Float64(spec) : RHInterpolation(spec[1]..., spec[2]...)
        for name in term["surfaces"]
            bin = findfirst(==(name), Het.HET_SURFACES)
            isnothing(bin) && throw(ArgumentError("Unknown aerosol surface $name"))
            push!(surfaces, SurfaceTerm(Symbol(name), term_id, bin, gamma))
        end
    end
    allunique(s.bin for s in surfaces) || throw(ArgumentError("Duplicate uptake surface"))
    return Tuple(surfaces)
end

function _cloud_term(terms)
    _require_keys(last(terms), "cloud")
    cloud = last(terms)["cloud"]
    _require_keys(cloud, "gamLiq", "gamIce", "brLiq", "brIce")
    _require_keys(cloud["gamLiq"], "const")
    _require_keys(cloud["gamIce"], "const")
    return CloudTerm(length(terms), cloud["gamLiq"]["const"], cloud["gamIce"]["const"],
                     cloud["brLiq"], cloud["brIce"])
end

"""Bind R784.c1 before YAML parsing discards the source comments."""
function load_recipe(path::AbstractString)
    raw = read(path, String)
    digest = bytes2hex(sha256(raw))
    match = findfirst(f -> f.digest == digest, _FREEZES)
    isnothing(match) && throw(ArgumentError("Unknown fullchem-14.8.0 SHA-256 $digest"))
    freeze = _FREEZES[match]
    lines = split(raw, '\n')
    src = freeze.line
    index = 804
    lines[src] == "# R784: NO2 = 0.5 HNO3 + 0.5 HNO2" &&
        lines[src+1] == "# Original Rate Expression: NO2uptk1stOrdAndCloud( State_Het )" &&
        findall(startswith("  - equation:"), lines)[index] == src + 3 &&
        count(startswith("# R784:"), lines) == 1 ||
        throw(ArgumentError("R784.c1 source or channel mismatch at YAML reaction $index"))

    row = YAML.load(raw)["reactions"][index]
    _require_keys(row, "note", "type", "order", "equation", "het-params")
    params = row["het-params"]
    _require_keys(params, "function", "mw", "mw-species", "terms")
    row["type"] == "gc-het-uptake" && row["order"] == 1 &&
        row["equation"] == "NO2 => 0.5 HNO3 + 0.5 HNO2" &&
        params["function"] == "NO2uptk1stOrdAndCloud" &&
        params["mw-species"] == "NO2" && params["mw"] == 46.01 ||
        throw(ArgumentError("R784.c1 rate or stoichiometry mismatch"))
    terms = params["terms"]
    length(terms) == length(_R784_GROUPS) + 1 ||
        throw(ArgumentError("R784.c1 requires six surface groups and one cloud term"))
    return Recipe(Symbol("fullchem-14.8.0"), freeze.variant, :R784, :c1, index,
                  row["equation"], Symbol(params["function"]), params["mw"],
                  _surface_terms(terms, _R784_GROUPS), _cloud_term(terms))
end

function _validate_environment(sc)
    isfinite(sc.T) && sc.T > 0 && isfinite(sc.NUMDEN) && sc.NUMDEN > 0 &&
        isfinite(sc.RELHUM) && sc.RELHUM >= 0 ||
        throw(ArgumentError("Expected positive T (K), NUMDEN (molecule/cm³) and nonnegative RH (%)"))
    length(sc.xArea) == length(sc.xRadi) == length(Het.HET_SURFACES) ||
        throw(ArgumentError("Expected one area and radius per aerosol bin"))
    0 <= sc.CldFr <= 1 && 0 <= sc.ClearFr <= 1 ||
        throw(ArgumentError("Cloud and clear fractions must be in [0, 1]"))
    valid(x) = isfinite(x) && x >= 0
    all(valid, sc.xArea) && all(valid, sc.xRadi) &&
        all(valid, (sc.aLiq, sc.rLiq, sc.aIce, sc.rIce)) ||
        throw(ArgumentError("Areas and radii must be finite and nonnegative"))
end

"""Return each aerosol's area density (m⁻¹), transfer velocity (m/s) and γ,
plus the grid-averaged cloud loss frequency (s⁻¹)."""
function contributions(recipe::Recipe, sc::Het.HetScenario)
    _validate_environment(sc)
    sr_mw = sqrt(recipe.mw)
    surfaces = map(recipe.surfaces) do term
        gamma = _gamma(term.gamma, sc.RELHUM)
        area = 100.0 * sc.xArea[term.bin]
        # Unit CGS area density gives the velocity in cm/s even for an empty bin.
        velocity = 0.01 * Het.ars_l1k(sc, 1.0, sc.xRadi[term.bin], gamma, sr_mw)
        (; term.id, term.term_id, area, velocity, gamma)
    end
    c = recipe.cloud
    cloud = Het.cloud_het(sc, sr_mw, c.gamma_liq, c.gamma_ice, c.branch_liq, c.branch_ice)
    return (; surfaces, cloud)
end
