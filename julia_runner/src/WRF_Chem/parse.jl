# —— parsed natively by ChemMechSim since v1.3/v1.4 ————————————————————————————
# This file used to carry three ChemMechSim patches; all are upstreamed, so the
# built-in parsers now cover them and no method is replaced here:
#   * species names with `_` (WRF names like O1D_CB4) — v1.3.0;
#   * `default-efficiency` on three-body/falloff rows (the converter's
#     catalytic-species workaround emits `default-efficiency: 0.0`) — v1.3.0;
#   * ` - ` negative product terms (e.g. `... + 0.11 ALD - 0.11 HC3`) — v1.4.0.
# ChemMechSim's `_parse_efficiencies` docstring records that its logic was
# aligned with this module's former override, so dropping the overrides is a
# no-op for every previously loadable mechanism.

# —— YAML handlers ——————————————————————————————————————————————————————————————

_unitctx(rxn, key, default) = haskey(rxn, key) ? Float64(rxn[key]) : default

_species_id(rxn, key, name_to_id) = begin
    name = String(rxn[key])
    haskey(name_to_id, name) ||
        error("wrf_rates: reaction \"$(rxn["equation"])\" references unknown species \"$name\"")
    name_to_id[name]
end

"""
    wrf_chem_handlers() -> Dict{String,Function}

Handlers for the converter's WRF reaction types, for
`load_mechanism(path; rate_type_handlers=wrf_chem_handlers())`. Built-in reaction
types (`three-body`, `falloff`, elementary) need no entries: ChemMechSim ≥ 1.3
parses `default-efficiency` and underscore species names natively.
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

    # wrf-photolysis rows ride the SHARED photolysis core (src/Photolysis.jl,
    # imported at the module root — the same handler serves the GEOS family).
    D["wrf-photolysis"] = photolysis_handler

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

    return D
end

