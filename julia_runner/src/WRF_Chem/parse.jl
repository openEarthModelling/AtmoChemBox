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

# Custom WRF laws evaluate mass-action at STOICHIOMETRIC powers (the lowering builds
# them from rx.reactants), so their effective order is Σν by construction. A row-level
# `kinetic-order` declaration would re-unit-convert the A-factors for a law the code
# never evaluates — reject it loudly. wrf-peroxy is the one exception: its
# Σ_J a_KJ·e^(B_KJ/T)·[X_J] factor adds exactly one concentration, so those rows
# REQUIRE a declaration totaling Σν+1 (the converter emits {X_K: 2.0}); the peroxy
# handler checks that sharper invariant itself.
_wrf_ord(rxn, reactants, ctx, cls) = begin
    stoich = sum(values(reactants))
    ctx.effective_order == stoich ||
        error("wrf_rates: $cls \"$(rxn["equation"])\" does not accept a kinetic-order ",
              "declaration (the law is mass-action at stoichiometric powers); got ",
              "effective order ", ctx.effective_order, " vs stoichiometric ", stoich)
    stoich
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
        ord = _wrf_ord(rxn, reactants, ctx, "wrf-troe-fc")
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
        ord = _wrf_ord(rxn, reactants, ctx, "wrf-chem-act")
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
        ord = _wrf_ord(rxn, reactants, ctx, "wrf-dransfield")
        WRF_Chem_Dransfield(Float64(rxn["beta"]),
                      convert_afactor(Float64(rxn["k0"]), ctx, ord + 1),
                      Float64(get(rxn, "k0-b", 0.0)),
                      convert_afactor(Float64(rxn["kinf"]), ctx, ord),
                      Float64(rxn["Tc"]))
    end

    D["wrf-ep2"] = function (rxn, reactants, name_to_id, ctx)
        ord = _wrf_ord(rxn, reactants, ctx, "wrf-ep2")
        WRF_Chem_EP2(convert_afactor(Float64(rxn["a0"]), ctx, ord), Float64(rxn["c0"]),
               convert_afactor(Float64(rxn["a2"]), ctx, ord), Float64(rxn["c2"]),
               convert_afactor(Float64(rxn["a3"]), ctx, ord + 1), Float64(rxn["c3"]))
    end

    D["wrf-ep3"] = function (rxn, reactants, name_to_id, ctx)
        ord = _wrf_ord(rxn, reactants, ctx, "wrf-ep3")
        bath = get(rxn, "bath", nothing) === nothing || rxn["bath"] == "" ?
               nothing : _species_id(rxn, "bath", name_to_id)
        WRF_Chem_EP3(convert_afactor(Float64(rxn["a1"]), ctx, ord), _unitctx(rxn, "b1", 0.0),
               Float64(rxn["c1"]),
               convert_afactor(Float64(rxn["a2"]), ctx, ord + 1), _unitctx(rxn, "b2", 0.0),
               Float64(rxn["c2"]), bath)
    end

    D["wrf-peroxy"] = function (rxn, reactants, name_to_id, ctx)
        # The evaluated rate is mass-action(reactants) × Σ_J a_KJ·e^(B_KJ/T)·[X_J] —
        # the peroxy factor contributes exactly ONE concentration, so the true total
        # order is Σν + 1. The converter declares it on the row
        # (`kinetic-order: {X_K: 2.0}`) and the A-factors convert at that declared
        # order (`convert_afactor(A, ctx)`), so any row arity loads consistently —
        # bimolecular peroxy rows included (previously rejected by the F3 guard,
        # which hardcoded the order-2 conversion of the unimolecular shape).
        # This guard keeps the declaration honest: the effective order must exceed
        # the stoichiometric sum by exactly the factor's one concentration.
        stoich = sum(values(reactants))
        ctx.effective_order == stoich + 1 ||
            error("wrf_rates: wrf-peroxy \"$(rxn["equation"])\" needs a kinetic-order ",
                  "declaration totaling Σν+1 (the Σ_J a_KJ·[X_J] factor adds one ",
                  "concentration); got effective order ", ctx.effective_order,
                  " for stoichiometric order ", stoich)
        species = SpeciesID[_species_id(rxn, "x$j", name_to_id) for j in 1:10]
        adiag = convert_afactor.(Float64.(rxn["a-diag"]), Ref(ctx))
        bdiag = Float64.(rxn["b-diag"])
        a13 = haskey(rxn, "a13") ? convert_afactor(Float64(rxn["a13"]), ctx) : nothing
        b13 = haskey(rxn, "b13") ? Float64(rxn["b13"]) : nothing
        WRF_Chem_Peroxy(Int(rxn["row"]), species, adiag, bdiag, a13, b13)
    end

    D["wrf-keff"] = function (rxn, reactants, name_to_id, ctx)
        ord = _wrf_ord(rxn, reactants, ctx, "wrf-keff")
        WRF_Chem_Keff(convert_afactor(Float64(rxn["A0"]), ctx, ord), Float64(rxn["B0"]),
                Float64(rxn["C0"]), Float64(rxn["y1"]), Float64(rxn["y2"]),
                _species_id(rxn, "nume", name_to_id), _species_id(rxn, "den", name_to_id))
    end

    D["wrf-keff2"] = function (rxn, reactants, name_to_id, ctx)
        ord = _wrf_ord(rxn, reactants, ctx, "wrf-keff2")
        WRF_Chem_Keff2(convert_afactor(Float64(rxn["C0"]), ctx, ord), Float64(rxn["y1"]),
                 Float64(rxn["y2"]), _species_id(rxn, "nume", name_to_id),
                 _species_id(rxn, "den", name_to_id))
    end

    D["wrf-vbs-yield"] = function (rxn, reactants, name_to_id, ctx)
        ord = _wrf_ord(rxn, reactants, ctx, "wrf-vbs-yield")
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
        _wrf_ord(rxn, reactants, ctx, "wrf-usr9") # fixed HO2+HO2 family: orders 2/3/2
        WRF_Chem_Usr9H2O(convert_afactor(Float64(rxn["ko"]), ctx, 2), Float64(rxn["ko-ea"]),
                   convert_afactor(Float64(rxn["kinf"]), ctx, 3), Float64(rxn["kinf-ea"]),
                   convert_afactor(Float64(rxn["fc"]), ctx, 2), Float64(rxn["fc-ea"]),
                   _species_id(rxn, "h2o", name_to_id))
    end

    D["wrf-ho2ho2-h2o"] = function (rxn, reactants, name_to_id, ctx)
        _wrf_ord(rxn, reactants, ctx, "wrf-ho2ho2-h2o") # fixed HO2 family: orders 2/3/2
        WRF_Chem_Ho2Ho2H2O(convert_afactor(Float64(rxn["rx1"]), ctx, 2), Float64(rxn["rx1-ea"]),
                     convert_afactor(Float64(rxn["rx2"]), ctx, 3), Float64(rxn["rx2-ea"]),
                     convert_afactor(Float64(rxn["rx3"]), ctx, 2), Float64(rxn["rx3-ea"]),
                     _species_id(rxn, "h2o", name_to_id))
    end

    D["wrf-k46"] = function (rxn, reactants, name_to_id, ctx)
        ord = _wrf_ord(rxn, reactants, ctx, "wrf-k46")
        WRF_Chem_K46(convert_afactor(Float64(rxn["k0"]), ctx, ord), Float64(rxn["k0-ea"]),
               convert_afactor(Float64(rxn["k2"]), ctx, ord), Float64(rxn["k2-ea"]),
               convert_afactor(Float64(rxn["k3"]), ctx, ord), Float64(rxn["k3-ea"]))
    end

    # wrf-photolysis rows ride the SHARED photolysis core (src/Photolysis.jl,
    # imported at the module root — the same handler serves the GEOS family).
    # The core stays family-agnostic, so the no-declaration guard lives HERE:
    # unlike the other custom laws (which build their own rate expressions), the
    # Photolysis law lowers through the library default symbolic_rate, which
    # consumes rate_powers(rx) — a stray kinetic-order key would silently change
    # the EVALUATED rate, not just unit metadata.
    D["wrf-photolysis"] = function (rxn, reactants, name_to_id, ctx)
        _wrf_ord(rxn, reactants, ctx, "wrf-photolysis")
        photolysis_handler(rxn, reactants, name_to_id, ctx)
    end

    D["sigmoid-branching"] = function (rxn, reactants, name_to_id, ctx)
        ord = _wrf_ord(rxn, reactants, ctx, "sigmoid-branching")
        SigmoidBranching(convert_afactor(Float64(rxn["A"]), ctx, ord),
                         Float64(rxn["B"]), Float64(rxn["C"]), Float64(rxn["D"]),
                         Bool(get(rxn, "is_complement", false)))
    end

    D["tunneling-arrhenius"] = function (rxn, reactants, name_to_id, ctx)
        ord = _wrf_ord(rxn, reactants, ctx, "tunneling-arrhenius")
        TunnelingArrhenius(convert_afactor(Float64(rxn["A"]), ctx, ord),
                           Float64(rxn["b"]), Float64(rxn["Ea"]), Float64(rxn["C"]))
    end

    return D
end

