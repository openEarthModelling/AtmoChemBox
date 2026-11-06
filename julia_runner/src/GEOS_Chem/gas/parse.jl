# —— YAML handlers ——————————————————————————————————————————————————————————

# Keys every gc-* row may carry that are NOT rate parameters: the loader reads
# equation/duplicate itself; order/note/negative-A are emitted metadata. `scale`
# is a contract key (all classes) read below.
const _GC_CONTAINER_KEYS = ["equation", "order", "type", "duplicate", "note", "scale",
                            "negative-A"]

# Per-class parameter allowlists (keys beyond _GC_CONTAINER_KEYS; anything else
# on a row is a loud error, so a schema drift cannot load silently).
const _TROE_KEYS = ["mode", "family", "low-A", "low-b", "low-Ea", "low-Tref",
                    "high-A", "high-b", "high-Ea", "high-Tref", "Fc", "N",
                    "branch", "D", "arr-A", "arr-c", "arr-x0", "arr-y0", "clamp"]
const _JPL_KEYS  = ["mode", "family", "low-A", "low-b", "low-Ea", "low-Tref",
                    "high-A", "high-b", "high-Ea", "high-Tref", "Fc", "N",
                    "back-A", "back-c", "act-A", "act-c"]
const _RAT_KEYS  = ["family", "num0", "num0c", "num1", "num1c", "den0", "den0d",
                    "den1", "den1d"]
const _MOB_KEYS  = ["family", "A", "c", "u0", "u1", "v0", "v1",
                    "X-A", "X-gamma", "X-delta", "X-eps", "branch", "clamp-num"]

"Loud unknown-key guard: a row carrying anything outside keys ∪ allowed errors."
function _gc_keys(rxn, allowed::Vector{String})
    bad = sort!(setdiff!(String.(collect(keys(rxn))), union(_GC_CONTAINER_KEYS, allowed)))
    isempty(bad) || error("geos_rates: \"$(rxn["equation"])\" (type $(rxn["type"])) carries ",
                          "unknown key(s): ", join(bad, ", "))
end

_gc_req(rxn, key) = begin
    haskey(rxn, key) || error("geos_rates: \"$(rxn["equation"])\" (type $(rxn["type"])) is ",
                              "missing required key \"", key, "\"")
    return rxn[key]
end
_gc_f(rxn, key)        = Float64(_gc_req(rxn, key))
_gc_fopt(rxn, key, dflt) = haskey(rxn, key) ? Float64(rxn[key]) : Float64(dflt)
# `branch` is emitted as a plain string for GLYCOH/HACOH ("A"/"B") but as a
# ScientificFloat-formatted scalar for the ISO channels (1.0000e+00/2.0000e+00,
# which YAML.jl parses as Float64) — coerce either way; metadata only.
_gc_sopt(rxn, key, dflt) = haskey(rxn, key) ? string(rxn[key]) : String(dflt)

"String-validate an enum-ish optional key against its allowed values."
function _gc_enum(rxn, key, allowed::Vector{String})
    v = _gc_sopt(rxn, key, "")
    v in allowed || error("geos_rates: \"$(rxn["equation"])\" has invalid $key=\"", v,
                          "\" (allowed: ", join(allowed, "|"), ")")
    return v
end

_gc_fvec(rxn, key) = begin
    haskey(rxn, key) || return Float64[]
    v = rxn[key]
    v isa AbstractVector || error("geos_rates: \"$(rxn["equation"])\" key \"", key,
                                  "\" must be a list")
    return Float64.(v)
end

"""
    geos_chem_gas_handlers() -> Dict{String,Function}

Handlers for the converter's GEOS-Chem gas reaction types, for
`load_mechanism(path; rate_type_handlers=geos_chem_gas_handlers())`. Returns
the six gc-* parsers PLUS the shared photolysis handler under its frozen YAML
key `wrf-photolysis` — this ONE table loads the whole gas file. Plain
three-body/falloff rows (no `efficiencies` keys exist in any GEOS-family
mechanism) fall back to ChemMechSim's built-in parsers; the WRF-only handler
keys are NOT merged in (no GEOS-family mechanism uses them — sessions needing
both families merge the two tables, e.g. webapp/worker/worker.jl).
YAML `units:` conversions are applied here per the class docs — file units are
CGS molec/cm³/s with Ea in K (KPP R = 1, kept in Kelvin).
"""
function geos_chem_gas_handlers()
    D = Dict{String,Function}()

    D["gc-troe-branch"] = function (rxn, reactants, name_to_id, ctx)
        _gc_keys(rxn, _TROE_KEYS)
        ord  = sum(values(reactants))
        mode = String(_gc_req(rxn, "mode"))
        mode in ("plain", "branch") ||
            error("geos_rates: \"$(rxn["equation"])\" mode must be plain|branch, got \"", mode, "\"")
        scale = _gc_fopt(rxn, "scale", 1.0)
        if mode == "plain"
            any(k -> haskey(rxn, k), ("branch", "D", "arr-A", "arr-c", "arr-x0", "arr-y0", "clamp")) &&
                error("geos_rates: \"$(rxn["equation"])\" is plain mode but carries branch-mode keys")
            low  = GcArrLimit(convert_afactor(_gc_f(rxn, "low-A"),  ctx, ord + 1),
                              _gc_f(rxn, "low-b"), _gc_f(rxn, "low-Ea"),
                              _gc_fopt(rxn, "low-Tref", 300.0))
            high = GcArrLimit(convert_afactor(_gc_f(rxn, "high-A"), ctx, ord),
                              _gc_f(rxn, "high-b"), _gc_f(rxn, "high-Ea"),
                              _gc_fopt(rxn, "high-Tref", 300.0))
            return GcTroeBranch(mode, low, high, _gc_f(rxn, "Fc"), _gc_f(rxn, "N"),
                                scale, "", 0.0, 0.0, 0.0, 1.0, 0.0, false)
        else
            ord == 2 || error("geos_rates: gc-troe-branch \"$(rxn["equation"])\" branch mode ",
                              "is pinned to reactant order 2 (s⁻¹-family K/D core); got ", ord)
            _gc_enum(rxn, "branch", ["K", "D"]) == "" &&
                error("geos_rates: \"$(rxn["equation"])\" branch mode requires branch: K|D")
            clamp_max0 = _gc_enum(rxn, "clamp", ["", "max0"]) == "max0"
            low  = GcArrLimit(convert_afactor(_gc_f(rxn, "low-A"),  ctx, ord),
                              _gc_f(rxn, "low-b"), _gc_f(rxn, "low-Ea"),
                              _gc_fopt(rxn, "low-Tref", 300.0))
            high = GcArrLimit(convert_afactor(_gc_f(rxn, "high-A"), ctx, ord - 1),
                              _gc_f(rxn, "high-b"), _gc_f(rxn, "high-Ea"),
                              _gc_fopt(rxn, "high-Tref", 300.0))
            return GcTroeBranch(mode, low, high, _gc_f(rxn, "Fc"), _gc_f(rxn, "N"), scale,
                                String(_gc_req(rxn, "branch")), _gc_f(rxn, "D"),
                                convert_afactor(_gc_f(rxn, "arr-A"), ctx, ord),
                                _gc_f(rxn, "arr-c"),
                                _gc_fopt(rxn, "arr-x0", 1.0), _gc_fopt(rxn, "arr-y0", 0.0),
                                clamp_max0)
        end
    end

    D["gc-jpl"] = function (rxn, reactants, name_to_id, ctx)
        _gc_keys(rxn, _JPL_KEYS)
        ord  = sum(values(reactants))
        mode = String(_gc_req(rxn, "mode"))
        scale = _gc_fopt(rxn, "scale", 1.0)
        # Association-channel core: fixed physical orders 3/2 (per-class doc).
        low  = GcArrLimit(convert_afactor(_gc_f(rxn, "low-A"),  ctx, 3),
                          _gc_f(rxn, "low-b"), _gc_f(rxn, "low-Ea"),
                          _gc_fopt(rxn, "low-Tref", 300.0))
        high = GcArrLimit(convert_afactor(_gc_f(rxn, "high-A"), ctx, 2),
                          _gc_f(rxn, "high-b"), _gc_f(rxn, "high-Ea"),
                          _gc_fopt(rxn, "high-Tref", 300.0))
        Fc, N = _gc_f(rxn, "Fc"), _gc_f(rxn, "N")
        if mode == "eq"
            ord == 1 || error("geos_rates: gc-jpl \"$(rxn["equation"])\" eq mode rows are ",
                              "unimolecular (order 1); got ", ord)
            any(k -> haskey(rxn, k), ("act-A", "act-c")) &&
                error("geos_rates: \"$(rxn["equation"])\" eq mode carries ac-mode keys")
            back_A = convert_afactor(_gc_f(rxn, "back-A"), ctx, 2)   # conc⁻¹: cm³/molec → m³/mol
            return GcJpl(mode, low, high, Fc, N, back_A, _gc_f(rxn, "back-c"),
                         0.0, 0.0, scale)
        elseif mode == "ac"
            ord == 2 || error("geos_rates: gc-jpl \"$(rxn["equation"])\" ac mode rows are ",
                              "bimolecular (order 2); got ", ord)
            any(k -> haskey(rxn, k), ("back-A", "back-c")) &&
                error("geos_rates: \"$(rxn["equation"])\" ac mode carries eq-mode keys")
            act_A = convert_afactor(_gc_f(rxn, "act-A"), ctx, ord)
            return GcJpl(mode, low, high, Fc, N, 0.0, 0.0, act_A, _gc_f(rxn, "act-c"), scale)
        else
            error("geos_rates: gc-jpl \"$(rxn["equation"])\" mode must be eq|ac, got \"", mode, "\"")
        end
    end

    D["gc-rational-M"] = function (rxn, reactants, name_to_id, ctx)
        _gc_keys(rxn, _RAT_KEYS)
        ord = sum(values(reactants))
        ord == 2 || error("geos_rates: gc-rational-M \"$(rxn["equation"])\" slot orders are ",
                          "family-pinned to order 2; got ", ord)
        fam = String(_gc_req(rxn, "family"))
        roles = get(_GC_RAT_ROLES, fam, nothing)
        roles === nothing && error("geos_rates: gc-rational-M \"$(rxn["equation"])\" family \"",
                                   fam, "\" has no slot table (known: ",
                                   join(sort(collect(keys(_GC_RAT_ROLES))), ", "), ")")
        conv(v, role) = _gc_role_convert(Float64(v), ctx, Val(role))
        num0 = conv.(_gc_fvec(rxn, "num0"), Ref(roles[1]))
        num1 = conv.(_gc_fvec(rxn, "num1"), Ref(roles[2]))
        den0 = conv.(_gc_fvec(rxn, "den0"), Ref(roles[3]))
        den1 = conv.(_gc_fvec(rxn, "den1"), Ref(roles[4]))
        return GcRationalM(fam, num0, _gc_fvec(rxn, "num0c"), num1, _gc_fvec(rxn, "num1c"),
                           den0, _gc_fvec(rxn, "den0d"), den1, _gc_fvec(rxn, "den1d"),
                           _gc_fopt(rxn, "scale", 1.0))
    end

    D["gc-arr-mobius"] = function (rxn, reactants, name_to_id, ctx)
        _gc_keys(rxn, _MOB_KEYS)
        ord = sum(values(reactants))
        ord == 2 || error("geos_rates: gc-arr-mobius \"$(rxn["equation"])\" is pinned to ",
                          "reactant order 2; got ", ord)
        clamp_num = _gc_enum(rxn, "clamp-num", ["", "max0", "min1"])
        return GcArrMobius(convert_afactor(_gc_f(rxn, "A"), ctx, ord), _gc_f(rxn, "c"),
                           _gc_f(rxn, "u0"), _gc_f(rxn, "u1"), _gc_f(rxn, "v0"), _gc_f(rxn, "v1"),
                           _gc_f(rxn, "X-A"), _gc_f(rxn, "X-gamma"),
                           _gc_f(rxn, "X-delta"), _gc_f(rxn, "X-eps"),
                           clamp_num,
                           _gc_sopt(rxn, "branch", ""), _gc_fopt(rxn, "scale", 1.0))
    end

    D["gc-ho2ho2"] = function (rxn, reactants, name_to_id, ctx)
        _gc_keys(rxn, ["a0", "c0", "a1", "c1"])
        ord = sum(values(reactants))
        ord == 2 || error("geos_rates: gc-ho2ho2 \"$(rxn["equation"])\" is pinned to ",
                          "reactant order 2; got ", ord)
        haskey(name_to_id, "H2O") ||
            error("geos_rates: gc-ho2ho2 \"$(rxn["equation"])\" needs species H2O in the phase")
        # Fortran-hardcoded water factor: 1.4e-21 cm³/molec (conc⁻¹), 2200 K.
        w_A = convert_afactor(1.4e-21, ctx, 2)
        return GcHo2ho2(convert_afactor(_gc_f(rxn, "a0"), ctx, ord), _gc_f(rxn, "c0"),
                        convert_afactor(_gc_f(rxn, "a1"), ctx, ord + 1), _gc_f(rxn, "c1"),
                        w_A, 2200.0, name_to_id["H2O"], _gc_fopt(rxn, "scale", 1.0))
    end

    D["gc-tunneling-plus"] = function (rxn, reactants, name_to_id, ctx)
        _gc_keys(rxn, ["a0", "b0", "c0", "d0", "e0"])
        ord = sum(values(reactants))
        ord == 1 || error("geos_rates: gc-tunneling-plus \"$(rxn["equation"])\" is unimolecular ",
                          "(order 1); got ", ord)
        return GcTunnelingPlus(_gc_f(rxn, "a0"), _gc_f(rxn, "b0"), _gc_f(rxn, "c0"),
                               _gc_f(rxn, "d0"), _gc_f(rxn, "e0"),
                               _gc_fopt(rxn, "scale", 1.0))
    end

    # gc table = gc-* + photolysis ONLY (2026-11-06 de-host): the wrf-photolysis
    # rows ride the shared handler (same object the WRF family table uses — one type
    # identity); WRF-only keys are dropped — no GEOS-family mechanism uses them
    # (verified by grep of mechanisms/geoschem_*).
    D["wrf-photolysis"] = photolysis_handler
    return D
end

