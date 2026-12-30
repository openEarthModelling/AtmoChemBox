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
