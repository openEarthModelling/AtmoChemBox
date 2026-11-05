# —— one same-signature override: species-name regex gains `_` ———————————————————
# WRF species like O1D_CB4. Julia replaces ChemMechSim's method with a warning; late
# binding makes the module's internal call sites use the widened class.

@warn "WrfRates: replacing ChemMechSim._parse_terms (species-name regex gains `_` for WRF names like O1D_CB4)"

function ChemMechSim._parse_terms(s::AbstractString)
    result = Dict{String,Float64}()
    s = replace(s, r"\s-\s" => " + -")
    for term in split(s, "+")
        term = strip(term)
        isempty(term) && continue
        m = match(r"^(-)?\s*((?:\d+\.?\d*|\.\d+))?\s*([A-Za-z][A-Za-z0-9_()\-*,#]*)$", term)
        m === nothing && error("_parse_terms: cannot parse term \"$term\"")
        mag  = isnothing(m.captures[2]) ? 1.0 : parse(Float64, m.captures[2])
        coef = isnothing(m.captures[1]) ? mag : -mag
        name = m.captures[3]
        result[name] = get(result, name, 0.0) + coef
    end
    return result
end

# —— YAML handlers ——————————————————————————————————————————————————————————————

_unitctx(rxn, key, default) = haskey(rxn, key) ? Float64(rxn[key]) : default

_species_id(rxn, key, name_to_id) = begin
    name = String(rxn[key])
    haskey(name_to_id, name) ||
        error("wrf_rates: reaction \"$(rxn["equation"])\" references unknown species \"$name\"")
    name_to_id[name]
end

# default-efficiency-aware efficiencies parser (mirrors the Cantera extensible-rate
# convention emitted by the converter's catalytic-species three-body workaround).
function _wrf_parse_efficiencies(eff_dict::Union{Dict,Nothing}, default_α::Float64,
                                 name_to_id::Dict{String,SpeciesID})
    out = Dict{SpeciesID,Float64}()
    eff_dict === nothing && default_α == 1.0 && return out
    if eff_dict !== nothing
        for (name, α) in eff_dict
            haskey(name_to_id, String(name)) ||
                error("wrf_rates: efficiency references unknown species \"$name\"")
            out[name_to_id[String(name)]] = Float64(α)
        end
    end
    default_α == 1.0 && return out
    for (name, id) in name_to_id
        haskey(out, id) || (out[id] = default_α)
    end
    return out
end

function _wrf_arrhenius_from_rc(rc, ctx, order::Real)
    A  = ChemMechSim.convert_afactor(Float64(rc["A"]), ctx, order)
    b  = Float64(rc["b"])
    Ea = Float64(rc["Ea"]) * ctx.ea_J_per_mol
    ChemMechSim.ElementaryArrhenius(A, b, Ea)
end

function _wrf_three_body_parser(rxn_dict, reactants, name_to_id, ctx)
    order = sum(values(reactants)) + 1
    base = _wrf_arrhenius_from_rc(rxn_dict["rate-constant"], ctx, order)
    default_α = Float64(get(rxn_dict, "default-efficiency", 1.0))
    eff = _wrf_parse_efficiencies(get(rxn_dict, "efficiencies", nothing), default_α, name_to_id)
    ChemMechSim.ThirdBodyArrhenius(base, eff)
end

function _wrf_falloff_parser(rxn_dict, reactants, name_to_id, ctx)
    base_order = sum(values(reactants))
    high_rate = _wrf_arrhenius_from_rc(rxn_dict["high-P-rate-constant"], ctx, base_order)
    low_rate  = _wrf_arrhenius_from_rc(rxn_dict["low-P-rate-constant"], ctx, base_order + 1)
    default_α = Float64(get(rxn_dict, "default-efficiency", 1.0))
    eff = _wrf_parse_efficiencies(get(rxn_dict, "efficiencies", nothing), default_α, name_to_id)
    if haskey(rxn_dict, "Troe")
        t = rxn_dict["Troe"]
        T2 = Float64(get(t, "T2", 1e30))
        tp = ChemMechSim.TroeParams(Float64(t["A"]), Float64(t["T1"]), T2, Float64(t["T3"]))
        ChemMechSim.TroeFalloff(low_rate, high_rate, eff, tp)
    else
        ChemMechSim.LindemannFalloff(low_rate, high_rate, eff)
    end
end

"""
    wrf_chem_handlers() -> Dict{String,Function}

Handlers for the converter's WRF reaction types, for
`load_mechanism(path; rate_type_handlers=wrf_chem_handlers())`. Also overrides the
built-in `three-body` / `falloff` parsers with default-efficiency-aware versions.
YAML `units:` conversions are applied here — file units are CGS molec/cm³/s with Ea
in K (KPP R=1 convention, kept in Kelvin).
"""
function wrf_chem_handlers()
    D = Dict{String,Function}()

    D["wrf-troe-fc"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        low = WRF_Chem_ArrLimit(convert_afactor(Float64(rxn["low-A"]), ctx, ord + 1),
                          Float64(rxn["low-b"]), Float64(rxn["low-Ea"]))
        high = WRF_Chem_ArrLimit(convert_afactor(Float64(rxn["high-A"]), ctx, ord),
                           Float64(rxn["high-b"]), Float64(rxn["high-Ea"]))
        WRF_Chem_TroeFc(low, high, Float64(rxn["Fc"]), _unitctx(rxn, "N", 1.0))
    end

    # racm_soa_vbs k57 / racm_soa_vbs_het k63 (CO+OH): pure (300/T)^n limits, no
    # Ea anywhere in the Fortran bodies — Ea hardwired to 0. n0/ninf/nact/ninf_act
    # are (300/T) exponents, hence the leading minus into the (T/300)^b WRF_Chem_ArrLimit.
    D["wrf-chem-act"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        low = WRF_Chem_ArrLimit(convert_afactor(Float64(rxn["k0"]), ctx, ord + 1),
                          -Float64(rxn["n0"]), 0.0)
        high = WRF_Chem_ArrLimit(convert_afactor(Float64(rxn["kinf"]), ctx, ord),
                           -Float64(rxn["ninf"]), 0.0)
        act = WRF_Chem_ArrLimit(convert_afactor(Float64(rxn["kact"]), ctx, ord),
                          -Float64(rxn["nact"]), 0.0)
        actkinf = WRF_Chem_ArrLimit(convert_afactor(Float64(rxn["kinf_act"]), ctx, 1),
                              -Float64(get(rxn, "ninf_act", 0.0)), 0.0)
        WRF_Chem_ChemAct(low, high, Float64(rxn["Fc"]), act, actkinf, _unitctx(rxn, "N", 1.0))
    end

    D["wrf-dransfield"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        WRF_Chem_Dransfield(Float64(rxn["beta"]),
                      convert_afactor(Float64(rxn["k0"]), ctx, ord + 1),
                      Float64(get(rxn, "k0-b", 0.0)),
                      convert_afactor(Float64(rxn["kinf"]), ctx, ord),
                      Float64(rxn["Tc"]))
    end

    D["wrf-ep2"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        WRF_Chem_EP2(convert_afactor(Float64(rxn["a0"]), ctx, ord), Float64(rxn["c0"]),
               convert_afactor(Float64(rxn["a2"]), ctx, ord), Float64(rxn["c2"]),
               convert_afactor(Float64(rxn["a3"]), ctx, ord + 1), Float64(rxn["c3"]))
    end

    D["wrf-ep3"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        bath = get(rxn, "bath", nothing) === nothing || rxn["bath"] == "" ?
               nothing : _species_id(rxn, "bath", name_to_id)
        WRF_Chem_EP3(convert_afactor(Float64(rxn["a1"]), ctx, ord), _unitctx(rxn, "b1", 0.0),
               Float64(rxn["c1"]),
               convert_afactor(Float64(rxn["a2"]), ctx, ord + 1), _unitctx(rxn, "b2", 0.0),
               Float64(rxn["c2"]), bath)
    end

    D["wrf-peroxy"] = function (rxn, reactants, name_to_id, ctx)
        # Guard (F3): the a-diag is converted at order 2 UNCONDITIONALLY. The cbmz
        # peroxy rows are unimolecular ("XO2 => ...") — the 2nd concentration enters
        # through Σ_J a_KJ·[X_J] at eval time, so the load-time unit invariant holds.
        # A bimolecular peroxy row would be off by exactly X^±1 — reject it loudly.
        sum(values(reactants)) == 1 ||
            error("wrf_rates: wrf-peroxy \"$(rxn["equation"])\" must be unimolecular ",
                  "(order-2 a-diag is hardcoded); got reactant order ",
                  sum(values(reactants)))
        species = SpeciesID[_species_id(rxn, "x$j", name_to_id) for j in 1:10]
        adiag = convert_afactor.(Float64.(rxn["a-diag"]), Ref(ctx), Ref(2))
        bdiag = Float64.(rxn["b-diag"])
        a13 = haskey(rxn, "a13") ? convert_afactor(Float64(rxn["a13"]), ctx, 2) : nothing
        b13 = haskey(rxn, "b13") ? Float64(rxn["b13"]) : nothing
        WRF_Chem_Peroxy(Int(rxn["row"]), species, adiag, bdiag, a13, b13)
    end

    D["wrf-keff"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        WRF_Chem_Keff(convert_afactor(Float64(rxn["A0"]), ctx, ord), Float64(rxn["B0"]),
                Float64(rxn["C0"]), Float64(rxn["y1"]), Float64(rxn["y2"]),
                _species_id(rxn, "nume", name_to_id), _species_id(rxn, "den", name_to_id))
    end

    D["wrf-keff2"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        WRF_Chem_Keff2(convert_afactor(Float64(rxn["C0"]), ctx, ord), Float64(rxn["y1"]),
                 Float64(rxn["y2"]), _species_id(rxn, "nume", name_to_id),
                 _species_id(rxn, "den", name_to_id))
    end

    D["wrf-vbs-yield"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        pf = Float64(rxn["prefactor"])
        # A bare vbs_yield callsite (coefficient exactly 1.0) is a pure
        # DIMENSIONLESS channel weight: converting it as an order-2 rate
        # constant inflates it by X = 6.022e17 and gated the mozart_aq
        # titration basin. Dimensional multipliers (5.4e-11 etc.) keep the
        # order-2 fold. (WRF_Chem_VbsYield's own mass action supplies the reactant
        # concentrations; the yield itself is dimensionless.)
        WRF_Chem_VbsYield(convert_afactor(pf, ctx, pf == 1.0 ? 1 : ord),
                    Float64(rxn["alpha-hi"]), Float64(rxn["alpha-lo"]),
                    Float64(rxn["mw-ratio"]), _species_id(rxn, "nume", name_to_id),
                    _species_id(rxn, "den", name_to_id))
    end

    D["wrf-usr9"] = function (rxn, reactants, name_to_id, ctx)
        WRF_Chem_Usr9H2O(convert_afactor(Float64(rxn["ko"]), ctx, 2), Float64(rxn["ko-ea"]),
                   convert_afactor(Float64(rxn["kinf"]), ctx, 3), Float64(rxn["kinf-ea"]),
                   convert_afactor(Float64(rxn["fc"]), ctx, 2), Float64(rxn["fc-ea"]),
                   _species_id(rxn, "h2o", name_to_id))
    end

    D["wrf-ho2ho2-h2o"] = function (rxn, reactants, name_to_id, ctx)
        WRF_Chem_Ho2Ho2H2O(convert_afactor(Float64(rxn["rx1"]), ctx, 2), Float64(rxn["rx1-ea"]),
                     convert_afactor(Float64(rxn["rx2"]), ctx, 3), Float64(rxn["rx2-ea"]),
                     convert_afactor(Float64(rxn["rx3"]), ctx, 2), Float64(rxn["rx3-ea"]),
                     _species_id(rxn, "h2o", name_to_id))
    end

    D["wrf-k46"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        WRF_Chem_K46(convert_afactor(Float64(rxn["k0"]), ctx, ord), Float64(rxn["k0-ea"]),
               convert_afactor(Float64(rxn["k2"]), ctx, ord), Float64(rxn["k2-ea"]),
               convert_afactor(Float64(rxn["k3"]), ctx, ord), Float64(rxn["k3-ea"]))
    end

    D["wrf-photolysis"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        ord == 1 || error("wrf_rates: photolysis \"$(rxn["equation"])\" has order $ord (expected 1)")
        channels = Pair{String,Float64}[]
        for ch in rxn["channels"]
            push!(channels, String(ch["name"]) => Float64(ch["scale"]))
        end
        cap = haskey(rxn, "cap") ? Float64(rxn["cap"]) : NaN
        WRF_Chem_Photolysis(channels, cap, 0.0)
    end

    D["sigmoid-branching"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        SigmoidBranching(convert_afactor(Float64(rxn["A"]), ctx, ord),
                         Float64(rxn["B"]), Float64(rxn["C"]), Float64(rxn["D"]),
                         Bool(get(rxn, "is_complement", false)))
    end

    D["tunneling-arrhenius"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        TunnelingArrhenius(convert_afactor(Float64(rxn["A"]), ctx, ord),
                           Float64(rxn["b"]), Float64(rxn["Ea"]), Float64(rxn["C"]))
    end

    # Built-in parser overrides: default-efficiency support (catalytic three-body).
    D["three-body"] = _wrf_three_body_parser
    D["falloff"] = _wrf_falloff_parser

    return D
end

