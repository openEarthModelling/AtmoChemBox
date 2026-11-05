# ═════════════════════════════════════════════════════════════════════════════
# YAML parsing (loud: schema drift must not load silently)
# ═════════════════════════════════════════════════════════════════════════════



function _parse_gamma(d, eq::String)
    # allowed keys = the 12 forms + the kernel sub-keys (scale/water/conc/
    # radius/do-scale pair with "from"; ph/hp/cl/br are the Schwartz
    # templates' scenario inputs; "@raw" is resolved extractor-side and
    # never reaches YAML)
    out_keys = ("const", "T", "T2", "Tlin", "Tlin-nomax", "day-night", "rh",
                "rh-step", "ice-nat", "ref", "lin", "from", "scale", "water",
                "conc", "radius", "do-scale", "ph", "hp", "cl", "br")
    extra = sort!(setdiff!(String.(collect(keys(d))), collect(out_keys)))
    isempty(extra) || error("geos_het_rates: \"", eq, "\": gamma carries unknown ",
                            "key(s): ", join(extra, ", "))
    if haskey(d, "const")
        return GammaSpec(:const, (Float64(d["const"]), 0.0, 0.0, 0.0))
    elseif haskey(d, "T")
        v = Float64.(d["T"]); length(v) == 2 || _gerr(eq, "T", 2)
        return GammaSpec(:Texp, (v[1], v[2], 0.0, 0.0))
    elseif haskey(d, "T2")
        v = Float64.(d["T2"]); length(v) == 4 || _gerr(eq, "T2", 4)
        return GammaSpec(:T2, (v[1], v[2], v[3], v[4]))
    elseif haskey(d, "Tlin")
        v = Float64.(d["Tlin"]); length(v) == 2 || _gerr(eq, "Tlin", 2)
        return GammaSpec(:Tlin, (v[1], v[2], 0.0, 0.0))
    elseif haskey(d, "Tlin-nomax")
        # NO max(·,0) clamp — BrNO3's Deiber form goes negative at
        # stratospheric T; the ars_l1k γ < 1e-30 guard zeroes it
        v = Float64.(d["Tlin-nomax"]); length(v) == 2 || _gerr(eq, "Tlin-nomax", 2)
        return GammaSpec(:tlinnomax, (v[1], v[2], 0.0, 0.0))
    elseif haskey(d, "day-night")
        v = Float64.(d["day-night"]); length(v) == 2 || _gerr(eq, "day-night", 2)
        return GammaSpec(:daynight, (v[1], v[2], 0.0, 0.0))
    elseif haskey(d, "rh")
        v = d["rh"]
        (length(v) == 2 && length.(v) == [2, 2]) ||
            error("geos_het_rates: \"", eq, "\": gamma rh form must be ",
                  "[[r0,v0],[r1,v1]]")
        return GammaSpec(:rh, (Float64(v[1][1]), Float64(v[1][2]),
                               Float64(v[2][1]), Float64(v[2][2])))
    elseif haskey(d, "rh-step")
        v = Float64.(d["rh-step"]); length(v) == 3 || _gerr(eq, "rh-step", 3)
        return GammaSpec(:rhstep, (v[1], v[2], v[3], 0.0))
    elseif haskey(d, "ice-nat")
        v = Float64.(d["ice-nat"]); length(v) == 2 || _gerr(eq, "ice-nat", 2)
        return GammaSpec(:icenat, (v[1], v[2], 0.0, 0.0))
    elseif haskey(d, "ref")
        return GammaSpec(:ref, ntuple(_ -> 0.0, 4), Symbol(d["ref"]),
                         :none, :none, false, 1.0)
    elseif haskey(d, "lin")
        v = d["lin"]; length(v) == 2 ||
            error("geos_het_rates: \"", eq, "\": gamma lin form must be [a, field]")
        return GammaSpec(:lin, (Float64(v[1]), 0.0, 0.0, 0.0), Symbol(v[2]),
                         :none, :none, false, 1.0)
    elseif haskey(d, "from")
        f = String(d["from"])
        if f == "gam-no3"
            water = _field_symbol(d["water"], Float64, eq, "gam-no3 water")
            conc = _field_symbol(d["conc"], Float64, eq, "gam-no3 conc")
            scale = haskey(d, "scale") ? Float64(d["scale"]) : 1.0
            return GammaSpec(:gam_no3, ntuple(_ -> 0.0, 4), conc, :none,
                             water, false, scale)
        elseif f == "gam-o3-br"
            conc = _field_symbol(d["conc"], Float64, eq, "gam-o3-br conc")
            radius = haskey(d, "radius") ?
                     _field_symbol(d["radius"], Float64, eq, "gam-o3-br radius") : :none
            return GammaSpec(:gam_o3_br, ntuple(_ -> 0.0, 4), conc, radius,
                             :none, false, 1.0)
        elseif f == "epox"
            do_scale = haskey(d, "do-scale") ? Bool(d["do-scale"]) : false
            return GammaSpec(:epox, ntuple(_ -> 0.0, 4), :none, :none, :none,
                             do_scale, 1.0)
        elseif f == "gam-clno2"
            ph = _field_symbol(d["ph"], Float64, eq, "gam-clno2 ph")
            cl = _field_symbol(d["cl"], Float64, eq, "gam-clno2 cl")
            br = _field_symbol(d["br"], Float64, eq, "gam-clno2 br")
            return GammaSpec(:gam_clno2, ntuple(_ -> 0.0, 4), :none, :none,
                             :none, false, 1.0, (ph, cl, br))
        elseif f == "gam-clno3a"
            br = _field_symbol(d["br"], Float64, eq, "gam-clno3a br")
            return GammaSpec(:gam_clno3a, ntuple(_ -> 0.0, 4), :none, :none,
                             :none, false, 1.0, (br, :none, :none))
        elseif f == "gam-clno3i"
            return GammaSpec(:gam_clno3i, ntuple(_ -> 0.0, 4), :none, :none,
                             :none, false, 1.0)
        elseif f == "gam-hobr-a"
            hp = _field_symbol(d["hp"], Float64, eq, "gam-hobr-a hp")
            cl = _field_symbol(d["cl"], Float64, eq, "gam-hobr-a cl")
            br = _field_symbol(d["br"], Float64, eq, "gam-hobr-a br")
            return GammaSpec(:gam_hobr_a, ntuple(_ -> 0.0, 4), :none, :none,
                             :none, false, 1.0, (hp, cl, br))
        elseif f == "gam-hobr-c"
            return GammaSpec(:gam_hobr_c, ntuple(_ -> 0.0, 4), :none, :none,
                             :none, false, 1.0)
        elseif f == "gam-hobr-i"
            return GammaSpec(:gam_hobr_i, ntuple(_ -> 0.0, 4), :none, :none,
                             :none, false, 1.0)
        elseif f == "gam-hocl-c"
            return GammaSpec(:gam_hocl_c, ntuple(_ -> 0.0, 4), :none, :none,
                             :none, false, 1.0)
        elseif f == "gam-hocl-a"
            hp = _field_symbol(d["hp"], Float64, eq, "gam-hocl-a hp")
            cl = _field_symbol(d["cl"], Float64, eq, "gam-hocl-a cl")
            return GammaSpec(:gam_hocl_a, ntuple(_ -> 0.0, 4), :none, :none,
                             :none, false, 1.0, (hp, cl, :none))
        else
            error("geos_het_rates: \"", eq, "\": unknown gamma kernel \"", f, "\"")
        end
    end
    error("geos_het_rates: \"", eq, "\": gamma form not recognized: ", d)
end

_gerr(eq, key, n) = error("geos_het_rates: \"", eq, "\": gamma ", key,
                          " form must have ", n, " values")

# scenario fields the schema may reference by name (loud on drift); the P2
# additions (2026-10-31) are the halide templates' chemistry state — pH,
# halide/bisulfite concentrations, cloud fractions, θ coverages, tails
const _FLOAT_FIELDS = Set{Symbol}(Symbol.((
    "gamma_HO2", "Cl_conc_SSA", "Cl_conc_SSC", "Br_conc_SSA", "Br_conc_SSC",
    "Br_conc_Cld", "frac_Br_CldA", "frac_Br_CldC", "frac_Br_CldG",
    "f_Acid_SSA", "f_Acid_SSC", "f_Alk_SSA", "f_Alk_SSC",
    "AWATER_FINE", "AWATER_COARSE", "rLiq", "rIce",
    "Cl_conc_Cld", "phCloud", "phSSA1", "phSSA2", "H_conc_lCl",
    "H_conc_SSA", "H_conc_SSC", "HSO3_aq", "SO3_aq", "TSO3_aq",
    "HSO3m", "SO3mm", "Br_over_Cl_Cld", "Br_over_Cl_SSA", "Br_over_Cl_SSC",
    "frac_Cl_CldA", "frac_Cl_CldC", "frac_Cl_CldG", "frac_SALACL",
    "frac_HSO3_aq", "frac_SO3_aq", "HCl_theta", "HBr_theta", "HNO3_theta",
    # P4 (14.8.0): the SO2uptkby* γ refs (gamma: {ref: gamma_SO2_*} — the
    # scenario owns their derivation; SUL+ORC aerosol, gated rh>=50)
    "gamma_SO2_TMI", "gamma_SO2_H2O2", "gamma_SO2_O3", "gamma_SO2_NO2",
    "gamma_SO2_CH2O")))
const _BOOL_FIELDS = Set{Symbol}(Symbol.((
    "SSA_is_Acid", "SSC_is_Acid", "SSA_is_Alk", "SSC_is_Alk")))

function _field_symbol(name::AbstractString, ::Type{T}, eq::String, where_) where T
    sym = Symbol(name)
    valid = T === Bool ? sym in _BOOL_FIELDS : sym in _FLOAT_FIELDS
    valid || error("geos_het_rates: \"", eq, "\": ", where_, " references ",
                   "unknown scenario field \"", name, "\"")
    return sym
end

# the γ templates' branch-output names (BrOut validates loudly against this
# set — a typo must fail at PARSE time, not at the first refresh tick)
const _BR_OUT_NAMES = (:brCl, :brBr, :brHCl, :brHBr, :brH2O, :brHalide,
                       :brHSO3, :brSO3)

"""Parse one `branch` grammar node: `<number>` | `<Float64-field>` |
`{"out": name}` | `{"1-minus": spec}` | `{"mul": [specs]}` |
`{"br2-yield": {ratio, hi, form}}`."""
function _parse_branch(x, eq::String)
    if x isa Real
        return BrConst(Float64(x))
    elseif x isa AbstractString
        return BrField(_field_symbol(x, Float64, eq, "branch"))
    end
    x isa Dict || error("geos_het_rates: \"", eq, "\": branch form not ",
                        "recognized: ", x)
    ks = String.(collect(keys(x)))
    length(ks) == 1 || error("geos_het_rates: \"", eq, "\": branch dict must ",
                             "carry exactly one key, got ", join(ks, ", "))
    k = ks[1]
    if k == "out"
        out = Symbol(x["out"])
        out in _BR_OUT_NAMES || error(
            "geos_het_rates: \"", eq, "\": branch out \"", x["out"],
            "\" not a template output (", join(string.(_BR_OUT_NAMES), "/"), ")")
        return BrOut(out)
    elseif k == "1-minus"
        return Br1Minus(_parse_branch(x["1-minus"], eq))
    elseif k == "mul"
        return BrMul(HetBranch[_parse_branch(p, eq) for p in x["mul"]])
    elseif k == "br2-yield"
        by = x["br2-yield"]
        form = String(get(by, "form", "yield"))
        form in ("yield", "1-minus-yield") || error(
            "geos_het_rates: \"", eq, "\": br2-yield form must be ",
            "yield|1-minus-yield, got \"", form, "\"")
        return BrBr2Yield(_field_symbol(by["ratio"], Float64, eq,
                                        "br2-yield ratio"),
                          Float64(by["hi"]), form == "1-minus-yield")
    end
    error("geos_het_rates: \"", eq, "\": branch key \"", k, "\" not recognized")
end

"""Per-term gate: `"trop"`/`"strat"` regime strings (P2) or a Bool scenario
field (uptake family: SSA_is_Acid…)."""
function _parse_gate(x, eq::String)
    x === nothing && return :none
    s = String(x)
    s == "trop" && return :trop
    s == "strat" && return :strat
    return _field_symbol(s, Bool, eq, "gate")
end

function _parse_term(d, eq::String)
    allowed = ("surfaces", "gamma", "clear", "scale", "gate", "kheti",
               "cloud", "n2o5-inorgorg", "branch")
    extra = sort!(setdiff!(String.(collect(keys(d))), collect(allowed)))
    isempty(extra) || error("geos_het_rates: \"", eq, "\": term carries unknown ",
                            "key(s): ", join(extra, ", "))
    if haskey(d, "cloud")
        haskey(d, "surfaces") &&
            error("geos_het_rates: \"", eq, "\": term mixes cloud + surfaces")
        gate = _parse_gate(get(d, "gate", nothing), eq)
        cl = d["cloud"]
        setdiff!(String.(collect(keys(cl))), ["gamLiq", "gamIce", "brLiq", "brIce"]) |>
            isempty || error("geos_het_rates: \"", eq, "\": cloud keys must be ",
                             "gamLiq/gamIce/brLiq/brIce")
        return HetCloudTerm(_parse_gamma(cl["gamLiq"], eq),
                            _parse_gamma(cl["gamIce"], eq),
                            _parse_branch(cl["brLiq"], eq),
                            _parse_branch(cl["brIce"], eq), gate)
    elseif haskey(d, "n2o5-inorgorg")
        io = d["n2o5-inorgorg"]
        geom = String(io["geometry"])
        geom in ("SNA_ORG", "SSC") ||
            error("geos_het_rates: \"", eq, "\": n2o5-inorgorg geometry must ",
                  "be SNA_ORG|SSC, got \"", geom, "\"")
        mode = String(io["mode"])
        mode in ("hno3", "clno2") ||
            error("geos_het_rates: \"", eq, "\": n2o5-inorgorg mode must ",
                  "be hno3|clno2, got \"", mode, "\"")
        return HetN2O5Term(geom, mode, Float64(io["y-scale"]),
                           Bool(get(d, "clear", false)))
    end
    haskey(d, "surfaces") ||
        error("geos_het_rates: \"", eq, "\": term has no surfaces/cloud/n2o5-inorgorg")
    surfaces = Int[]
    for s in d["surfaces"]
        name = String(s)
        if name == "ACL"
            push!(surfaces, ACL_IDX)
        elseif haskey(_SURF_IDX, name)
            push!(surfaces, _SURF_IDX[name])
        else
            error("geos_het_rates: \"", eq, "\": unknown surface \"", name, "\"")
        end
    end
    gamma = haskey(d, "gamma") ? _parse_gamma(d["gamma"], eq) :
            GammaSpec(:const, (1.0, 0.0, 0.0, 0.0))
    scale = haskey(d, "scale") ?
            _field_symbol(d["scale"], Float64, eq, "scale") : :none
    gate = _parse_gate(get(d, "gate", nothing), eq)
    kheti = haskey(d, "kheti") ? Int(d["kheti"]) : 0
    # P2 widened the lookup table to 11 rows (1..6 uptake, 7..11 halide)
    kheti == 0 || 1 <= kheti <= 11 ||
        error("geos_het_rates: \"", eq, "\": kheti index must be 1..11, got ", kheti)
    branch = _parse_branch(get(d, "branch", 1.0), eq)
    return HetSurfaceTerm(surfaces, gamma, Bool(get(d, "clear", false)),
                          scale, gate, kheti, branch)
end

"""
    geos_chem_het_handlers() -> Dict{String,Function}

Handlers for the converter's heterogeneous reaction types, for
`load_mechanism(path; rate_type_handlers = geos_chem_het_handlers())`:
`gc-het-uptake` (→ `GEOS_Chem_HetUptake`; het-params mw/mw-species/terms/gates +
the educt flavors — `second-order` names the PRESCRIBED educt of an
option-B-stripped order-1 row, `state-second-order` the kept state educt of
an order-2 row, `kii-limiting` which gas limits the kIIR1Ltd fold — P4's
SO2uptkby* rows invert the default), `gc-het-halide-uptake` (same law, the
Schwartz-γ templates + branch grammar), `gc-het-sulfate-seasalt` (→
`GEOS_Chem_KMT`), `gc-het-aqueous` (→ `GEOS_Chem_KCld`, FLAT index), `gc-het-so2-mp`
(→ `GEOS_Chem_So2MP`, FLAT function + kparam, 14.8.0) and `gc-het-cloud-mdl` (→
`GEOS_Chem_CloudMDL`, FLAT type only, 14.8.0).  All parameters stay CGS (the
units block's molec/cm³ convention).
"""
function geos_chem_het_handlers()
    D = Dict{String,Function}()
    D["gc-het-uptake"] = function (rxn, reactants, name_to_id, ctx)
        eq = String(rxn["equation"])
        haskey(rxn, "het-params") ||
            error("geos_het_rates: \"", eq, "\": gc-het-uptake row has no het-params")
        hp = rxn["het-params"]
        # P4 (14.8.0) adds state-second-order + kii-limiting: the SO2uptkby*
        # rows keep their OXIDANT educt as a state reactant (SO2 + H2O2 => …)
        # — a prescribed H2O2 would drain the tracer, same reasoning as the
        # halide gas-educt split (option B)
        allowed = ("function", "mw", "mw-species", "terms", "gates", "second-order",
                   "state-second-order", "kii-limiting")
        extra = sort!(setdiff!(String.(collect(keys(hp))), collect(allowed)))
        isempty(extra) || error("geos_het_rates: \"", eq, "\": het-params carry ",
                                "unknown key(s): ", join(extra, ", "))
        fname = String(hp["function"])
        mw_species = String(hp["mw-species"])
        mw = Float64(hp["mw"])
        haskey(name_to_id, mw_species) ||
            error("geos_het_rates: \"", eq, "\": mw-species \"", mw_species,
                  "\" not in the phase")
        terms = HetTerm[_parse_term(t, eq) for t in hp["terms"]]
        gates = String.(get(hp, "gates", String[]))
        for g in gates
            g in ("troposphere", "stratosphere", "rh>=35", "rh>=50") ||
                error("geos_het_rates: \"", eq, "\": unknown gate \"", g, "\"")
        end
        second_order = haskey(hp, "second-order") ?
                       String(hp["second-order"]) : nothing
        state_second_order = haskey(hp, "state-second-order") ?
                             String(hp["state-second-order"]) : nothing
        second_order === nothing || state_second_order === nothing || error(
            "geos_het_rates: \"", eq, "\": row carries BOTH second-order and ",
            "state-second-order — one educt flavor per row")
        # kii-limiting (P4): which concentration limits the kIIR1Ltd fold.
        # The halide/default convention passes the mw_species gas as the
        # limiting arg; 14.8.0's SO2uptkby* rows INVERT it (RateLawFuncs
        # :1237/:1262/:1287/:1312 call kIIR1Ltd(C(ind_EDUCT), C(ind_SO2), k)
        # — educt limiting, SO2 abundant), so the key rides their rows
        kii_limiting = :mw_species
        if haskey(hp, "kii-limiting")
            ks = String(hp["kii-limiting"])
            ks in ("mw-species", "educt") || error(
                "geos_het_rates: \"", eq, "\": kii-limiting must be ",
                "mw-species|educt, got \"", ks, "\"")
            state_second_order !== nothing || error(
                "geos_het_rates: \"", eq, "\": kii-limiting rides a ",
                "state-second-order row (it selects the fold's limiting gas)")
            kii_limiting = Symbol(ks)
        end
        order = sum(values(reactants))
        if state_second_order !== nothing
            haskey(name_to_id, state_second_order) &&
                haskey(reactants, name_to_id[state_second_order]) || error(
                "geos_het_rates: \"", eq, "\": state-second-order educt \"",
                state_second_order, "\" is not a reactant of the equation")
            order == 2 || error(
                "geos_het_rates: \"", eq, "\": state-second-order rows keep ",
                "their educt — order 2 (mw-species + educt as state ",
                "reactants); got ", order)
        else
            order == 1 || error("geos_het_rates: \"", eq, "\": gc-het-uptake rows ",
                                "are order 1 after the option-B freeze (educts are ",
                                "prescribed scenario concentrations, not reactants); ",
                                "got ", order)
        end
        return GEOS_Chem_HetUptake(fname, mw_species, mw, gates, terms, second_order,
                             state_second_order, :none, kii_limiting)
    end
    D["gc-het-halide-uptake"] = function (rxn, reactants, name_to_id, ctx)
        # same law, halide schema (het_halide.py HALIDE_TABLE): the Schwartz-γ
        # templates + branch grammar + Tlin-nomax; the row classes differ from
        # the uptake family in ONE way — gas educts (H2O/HCl/HBr/SO2) stay
        # state reactants (`state-second-order`, order 2) instead of being
        # prescribed scenario concentrations
        eq = String(rxn["equation"])
        haskey(rxn, "het-params") ||
            error("geos_het_rates: \"", eq, "\": gc-het-halide-uptake row ",
                  "has no het-params")
        hp = rxn["het-params"]
        allowed = ("function", "mw", "mw-species", "terms", "gates",
                   "second-order", "state-second-order", "tail")
        extra = sort!(setdiff!(String.(collect(keys(hp))), collect(allowed)))
        isempty(extra) || error("geos_het_rates: \"", eq, "\": het-params carry ",
                                "unknown key(s): ", join(extra, ", "))
        fname = String(hp["function"])
        mw_species = String(hp["mw-species"])
        mw = Float64(hp["mw"])
        haskey(name_to_id, mw_species) ||
            error("geos_het_rates: \"", eq, "\": mw-species \"", mw_species,
                  "\" not in the phase")
        terms = HetTerm[_parse_term(t, eq) for t in hp["terms"]]
        gates = String.(get(hp, "gates", String[]))
        for g in gates
            g in ("troposphere", "stratosphere", "rh>=35") ||
                error("geos_het_rates: \"", eq, "\": unknown gate \"", g, "\"")
        end
        second_order = haskey(hp, "second-order") ?
                       String(hp["second-order"]) : nothing
        state_second_order = haskey(hp, "state-second-order") ?
                             String(hp["state-second-order"]) : nothing
        second_order === nothing || state_second_order === nothing || error(
            "geos_het_rates: \"", eq, "\": row carries BOTH second-order and ",
            "state-second-order — one educt flavor per row")
        tail = :none
        if haskey(hp, "tail")
            tail = _field_symbol(hp["tail"], Float64, eq, "tail")
            state_second_order !== nothing || error(
                "geos_het_rates: \"", eq, "\": tail without state-second-order ",
                "(the HOCl+SO2 rows' bisulfite fractions multiply kII)")
        end
        order = sum(values(reactants))
        if state_second_order !== nothing
            # reactants is keyed by SpeciesID (Int) — translate the name
            haskey(name_to_id, state_second_order) &&
                haskey(reactants, name_to_id[state_second_order]) || error(
                "geos_het_rates: \"", eq, "\": state-second-order educt \"",
                state_second_order, "\" is not a reactant of the equation")
            order == 2 || error(
                "geos_het_rates: \"", eq, "\": state-second-order rows keep ",
                "their educt — order 2 (gas + educt as state reactants); ",
                "got ", order)
        elseif second_order !== nothing
            order == 1 || error(
                "geos_het_rates: \"", eq, "\": second-order rows are order 1 ",
                "after the option-B freeze (aerosol educts are prescribed ",
                "scenario concentrations); got ", order)
        else
            error("geos_het_rates: \"", eq, "\": halide row carries neither ",
                  "second-order nor state-second-order")
        end
        return GEOS_Chem_HetUptake(fname, mw_species, mw, gates, terms, second_order,
                             state_second_order, tail)
    end
    D["gc-het-sulfate-seasalt"] = function (rxn, reactants, name_to_id, ctx)
        eq = String(rxn["equation"])
        haskey(rxn, "het-params") || error(
            "geos_het_rates: \"", eq, "\": gc-het-sulfate-seasalt row has no ",
            "het-params")
        hp = rxn["het-params"]
        allowed = ("function", "index", "mw", "mw-species", "surface",
                   "gamma", "second-order", "state-second-order", "div-o3")
        extra = sort!(setdiff!(String.(collect(keys(hp))), collect(allowed)))
        isempty(extra) || error("geos_het_rates: \"", eq, "\": het-params carry ",
                                "unknown key(s): ", join(extra, ", "))
        fname = String(hp["function"])
        fname == "K_MT" || error(
            "geos_het_rates: \"", eq, "\": gc-het-sulfate-seasalt function ",
            "must be K_MT, got \"", fname, "\"")
        index = Int(hp["index"])
        1 <= index <= 6 || error("geos_het_rates: \"", eq, "\": K_MT index ",
                                 "must be 1..6, got ", index)
        mw_species = String(hp["mw-species"])
        mw = Float64(hp["mw"])
        haskey(name_to_id, mw_species) || error(
            "geos_het_rates: \"", eq, "\": mw-species \"", mw_species,
            "\" not in the phase")
        surf_name = String(hp["surface"])
        haskey(_SURF_IDX, surf_name) || error(
            "geos_het_rates: \"", eq, "\": unknown surface \"", surf_name, "\"")
        surface = _SURF_IDX[surf_name]
        gamma = Float64(hp["gamma"])
        second_order = haskey(hp, "second-order") ?
                       String(hp["second-order"]) : nothing
        state_second_order = haskey(hp, "state-second-order") ?
                             String(hp["state-second-order"]) : nothing
        second_order === nothing || state_second_order === nothing || error(
            "geos_het_rates: \"", eq, "\": row carries BOTH second-order and ",
            "state-second-order — one educt flavor per row")
        educt = second_order !== nothing ? second_order : state_second_order
        # the hand-authored table's pairing: the fine bin takes SALAAL, the
        # coarse bin SALCAL — reject a hand-edited mismatch loudly
        want_educt = surf_name == "SSA" ? "SALAAL" :
                     surf_name == "SSC" ? "SALCAL" : educt
        educt == want_educt || error(
            "geos_het_rates: \"", eq, "\": surface ", surf_name, " pairs with ",
            "educt ", want_educt, ", got ", educt)
        div_o3 = Bool(get(hp, "div-o3", false))
        order = sum(values(reactants))
        if state_second_order !== nothing
            # fix ④ keeper flavor (--keep-educts variant): the educt stays a
            # state reactant — verify it is one, and the order grows back by 1
            haskey(name_to_id, state_second_order) &&
                haskey(reactants, name_to_id[state_second_order]) || error(
                "geos_het_rates: \"", eq, "\": state-second-order educt \"",
                state_second_order, "\" is not a reactant of the equation")
            order == (div_o3 ? 3 : 2) || error(
                "geos_het_rates: \"", eq, "\": keeper K_MT order is ",
                div_o3 ? 3 : 2, " (educt stays a state reactant; div-o3 ",
                "rows keep O3 and the educt); got ", order)
            return GEOS_Chem_KMT(fname, index, mw_species, mw, surface, gamma,
                           educt, div_o3, true)
        end
        second_order !== nothing || error(
            "geos_het_rates: \"", eq, "\": K_MT rows carry the prescribed ",
            "educt as second-order (option B)")
        order == (div_o3 ? 2 : 1) || error(
            "geos_het_rates: \"", eq, "\": K_MT order is ", div_o3 ? 2 : 1,
            " after the option-B freeze (educt stripped from both sides; ",
            "div-o3 rows keep O3); got ", order)
        return GEOS_Chem_KMT(fname, index, mw_species, mw, surface, gamma, educt, div_o3)
    end
    D["gc-het-aqueous"] = function (rxn, reactants, name_to_id, ctx)
        # the FLAT converter shape (heterogeneous.py _extract_k_cld): type +
        # top-level `index`, NO het-params block — the whole family's physics
        # is literals in the kernel (P3 design: het-params only `index`)
        eq = String(rxn["equation"])
        haskey(rxn, "het-params") && error(
            "geos_het_rates: \"", eq, "\": gc-het-aqueous rows carry no ",
            "het-params (index only — schema drift, check the converter)")
        haskey(rxn, "index") || error(
            "geos_het_rates: \"", eq, "\": gc-het-aqueous row has no index")
        index = Int(rxn["index"])
        1 <= index <= 6 || error("geos_het_rates: \"", eq, "\": K_CLD index ",
                                 "must be 1..6, got ", index)
        order = sum(values(reactants))
        want = (2, 2, 1, 2, 1, 3)[index]
        order == want || error(
            "geos_het_rates: \"", eq, "\": K_CLD(", index, ") equation order ",
            "is ", want, " (native equations — SO2+H2O2 / SO2+O3 / SO2 / ",
            "CH2O+SO2 / HMS / HMS+OH+SO2); got ", order)
        return GEOS_Chem_KCld("K_CLD", index)
    end
    D["gc-het-so2-mp"] = function (rxn, reactants, name_to_id, ctx)
        # 14.8.0 (P4): the SO2 multiphase HMS rows — FLAT like gc-het-aqueous
        # (top-level `function` + `kparam`, NO het-params); the law is pure
        # scenario-param passthrough (H%KaqHMS / H%KaqHMS2, RateLawFuncs
        # :1174-1193) so there is nothing else to carry
        eq = String(rxn["equation"])
        haskey(rxn, "het-params") && error(
            "geos_het_rates: \"", eq, "\": gc-het-so2-mp rows carry no ",
            "het-params (function + kparam only — schema drift, check the ",
            "converter)")
        fname = String(rxn["function"])
        kparam = String(rxn["kparam"])
        if fname == "HMSDecomp"
            want, ksym = 1, "KaqHMS"
        elseif fname == "HMSOxidation"
            want, ksym = 3, "KaqHMS2"
        else
            error("geos_het_rates: \"", eq, "\": gc-het-so2-mp function must ",
                  "be HMSDecomp|HMSOxidation, got \"", fname, "\"")
        end
        kparam == ksym || error(
            "geos_het_rates: \"", eq, "\": ", fname, " pairs with kparam ",
            ksym, " (SetHetState's multiphase channel), got \"", kparam, "\"")
        order = sum(values(reactants))
        order == want || error(
            "geos_het_rates: \"", eq, "\": ", fname, " equation order is ",
            want, " (HMS => SO2 + CH2O + LHMSMP / HMS + OH + SO2 => …); got ",
            order)
        return GEOS_Chem_So2MP(fname, Symbol(kparam))
    end
    D["gc-het-cloud-mdl"] = function (rxn, reactants, name_to_id, ctx)
        # 14.8.0 (P4): K_MDL — CH2O's in-cloud conversion to methanediol,
        # the one BARE-name het rate; FLAT, `type` only (every coefficient
        # is a literal in the Cloud_CH2O_MDL kernel)
        eq = String(rxn["equation"])
        haskey(rxn, "het-params") && error(
            "geos_het_rates: \"", eq, "\": gc-het-cloud-mdl rows carry no ",
            "het-params (type only — schema drift, check the converter)")
        order = sum(values(reactants))
        order == 1 || error(
            "geos_het_rates: \"", eq, "\": K_MDL is order 1 (CH2O => MDL); ",
            "got ", order)
        return GEOS_Chem_CloudMDL("K_MDL")
    end
    return D
end
