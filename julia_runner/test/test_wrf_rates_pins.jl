# test_wrf_rates_pins.jl — numeric pin tests for every WRF_Chem rate family
# (fix-spec F5). One pin per family at T = 298 K against the hand-computed
# WRF-Faithful value in molec/cm³, plus a second temperature for every
# T-sensitive family.
#
# Pattern: RAW (CGS molec/cm³, Ea-in-K) YAML params go through the REAL load-time
# path — wrf_chem_handlers + the WRF units ctx (cm / molec / K), whose
# convert_afactor folds X^(order-1) into each A — and are evaluated numerically
# with wrf_chem_k at SI (mol/m³) concentrations. The audited invariant is
#
#   fidelity = X^(1 + Σ(ord_i − 1) − Σ p_j) = 1  exactly,
#
# so: actual flux = wrf_chem_k(kin, T; SI inputs) × mass-action(SI concs) × X
# must equal the literal WRF Fortran formula written INLINE with RAW params ×
# CGS concentrations — an independent code path. rtol = 1e-10 (the load-time
# conversion is an exact power of X). These pins freeze the F3 verdict: NO
# eval-time unit conversion may be added inside WRF_Chem.jl — any eval-time ×X
# would break them by exactly X^±1.
#
# The mocha-colored numbers after each primary pin are the full-precision hand
# anchors (double precision; the fix-spec's rounded anchors drifted in the 4th-6th
# digit: TroeFc flux is 8.756994e+3 not 8.757013e-3, EP2 9.522195e-12, usr9
# 1.642139e-29 / 4.926417e4, sigmoid 6.258679e-14).
#
# A final, explicitly NON-pass/fail testset records the M_eff-composition vs
# WRF-cair convention ratio (fix-spec F4 gate) from the mozart diurnal trajectory.
#
# Run (from the repository root, ~1-2 min first-load):
#   srun -c 4 --mem=16G julia --threads 4 \
#     --project=/home/zhangfan/Project/20260529_ChemSim/ChemMechSim.jl \
#     julia_runner/test_wrf_rates_pins.jl

using Test
using ChemMechSim

include(joinpath(@__DIR__, "..", "src", "Photolysis.jl"))
include(joinpath(@__DIR__, "..", "src", "WRF_Chem", "WRF_Chem.jl"))
using .WRF_Chem

const X = 6.02214076e17                                      # molec/cm³ per mol/m³
# WRF file units block. ChemMechSim ≥ 1.5 handlers consume the ctx's precomputed
# effective order (load_mechanism sets it per row from ν + any kinetic-order
# overrides); the pins build it the same way — Σν for ordinary rows, Σν+1 (the
# peroxy factor's extra concentration) for wrf-peroxy rows.
mkctx(ord) = ChemMechSim._UnitCtx(0.01, 8.314, 6.02214076e23, Float64(ord))
ctx_for(r) = mkctx(sum(values(r)))
const HANDLERS = wrf_chem_handlers()

mech = ChemMechSim.load_mechanism(
    joinpath(@__DIR__, "..", "..", "mechanisms", "wrf_chem_v4.8.0", "mozart_mosaic_4bin.yaml");
    rate_type_handlers = HANDLERS)
name_to_id = Dict(String(sp.name) => getfield(sp, :id) for sp in mech.species)
sid(name) = name_to_id[name]

# CGS (WRF-native) state, molec/cm³; the SI feed is cgs/X each.
const CGS = Dict{String,Float64}(
    "M" => 2.5e19, "H2O" => 3.0e17, "O2" => 5.0e18, "HO2" => 1.0e8,
    "NO2" => 1.0e9, "OH" => 1.0e8, "ISOP" => 1.0e8, "CH3O2" => 2.0e8,
    "H2O2" => 1.0e8, "NUME" => 2.0e8, "DEN" => 2.0e8, "CO" => 2.4e10)
c_si(name) = CGS[name] / X

@testset "WRF_Chem family pins (handler load path vs inline WRF-Fortran formula)" begin

    @testset "1 WRF_Chem_TroeFc — fixed-Fc Troe" begin
        rxn = Dict("equation" => "OH + ISOP => products",
                   "low-A" => 6.0e-31, "low-b" => 0.0, "low-Ea" => 0.0,
                   "high-A" => 1.0e-12, "high-b" => 0.0, "high-Ea" => 0.0,
                   "Fc" => 0.85, "N" => 1.0)
        rcs = Dict{SpeciesID,Float64}(sid("OH") => 1.0, sid("ISOP") => 1.0)
        kin = HANDLERS["wrf-troe-fc"](rxn, rcs, name_to_id, ctx_for(rcs))
        M_si = c_si("M")
        actual = wrf_chem_k(kin, 298.0, M_si) * c_si("OH") * c_si("ISOP") * X
        Pr = 6.0e-31 * CGS["M"] / 1.0e-12
        F = 0.85^(1 / (1 + (log10(Pr) / 1.0)^2))
        expected = 1.0e-12 * (Pr / (1 + Pr)) * F * CGS["OH"] * CGS["ISOP"]
        @test actual ≈ expected rtol = 1e-10
        @test expected ≈ 8.756994e3 rtol = 1e-6     # hand anchor, k=8.756994e-13 × 1e16
        # Second T (T-sensitive limits: nonzero b and Ea)
        rxn2 = merge(rxn, Dict("low-b" => -2.8, "low-Ea" => -120.0,
                               "high-b" => -1.3, "high-Ea" => 300.0))
        kin2 = HANDLERS["wrf-troe-fc"](rxn2, rcs, name_to_id, ctx_for(rcs))
        T2 = 260.0
        actual2 = wrf_chem_k(kin2, T2, M_si) * c_si("OH") * c_si("ISOP") * X
        k0h = 6.0e-31 * (T2 / 300.0)^(-2.8) * exp(120.0 / T2)
        kinfh = 1.0e-12 * (T2 / 300.0)^(-1.3) * exp(-300.0 / T2)
        Pr2 = k0h * CGS["M"] / kinfh
        F2 = 0.85^(1 / (1 + log10(Pr2)^2))
        @test actual2 ≈ kinfh * (Pr2 / (1 + Pr2)) * F2 * CGS["OH"] * CGS["ISOP"] rtol = 1e-10
    end

    @testset "2 WRF_Chem_Dransfield — TROE2" begin
        rxn = Dict("equation" => "OH + NO2 => HNO3", "beta" => 0.62,
                   "k0" => 1.0e-30, "k0-b" => 0.0, "kinf" => 1.0e-11, "Tc" => 300.0)
        rcs = Dict{SpeciesID,Float64}(sid("OH") => 1.0, sid("NO2") => 1.0)
        kin = HANDLERS["wrf-dransfield"](rxn, rcs, name_to_id, ctx_for(rcs))
        M_si = c_si("M")
        actual = wrf_chem_k(kin, 298.0, M_si) * c_si("OH") * c_si("NO2") * X
        bcrit = 0.62 * CGS["M"] * 1.0e-30 / 1.0e-11
        Trat = 298.0 / 300.0
        dN = (1 - bcrit >= 0 ? 1 : -1) * abs(0.1 - 0.2605766891419492 * Trat)
        N = 0.75 + 0.5515539920171264 * Trat
        Bx = (log10(bcrit) - 0.12) / (N + dN)
        expected = 1.0e-30 * (0.62 * CGS["M"] / (1 + bcrit)) *
                   exp(-Trat / (1 + Bx * Bx)) * CGS["OH"] * CGS["NO2"]
        @test actual ≈ expected rtol = 1e-10
        @test expected ≈ 2.259596e5 rtol = 1e-6     # hand anchor, k=2.259596e-12 × 1e17
        # Second T with k0-b active
        rxn2 = merge(rxn, Dict("k0-b" => -1.5))
        kin2 = HANDLERS["wrf-dransfield"](rxn2, rcs, name_to_id, ctx_for(rcs))
        T2 = 260.0
        actual2 = wrf_chem_k(kin2, T2, M_si) * c_si("OH") * c_si("NO2") * X
        k0t2 = 1.0e-30 * (T2 / 300.0)^(-1.5)
        bcrit2 = 0.62 * CGS["M"] * k0t2 / 1.0e-11
        Trat2 = T2 / 300.0
        dN2 = (1 - bcrit2 >= 0 ? 1 : -1) * abs(0.1 - 0.2605766891419492 * Trat2)
        N2 = 0.75 + 0.5515539920171264 * Trat2
        Bx2 = (log10(bcrit2) - 0.12) / (N2 + dN2)
        @test actual2 ≈ k0t2 * (0.62 * CGS["M"] / (1 + bcrit2)) *
                        exp(-Trat2 / (1 + Bx2 * Bx2)) * CGS["OH"] * CGS["NO2"] rtol = 1e-10
    end

    @testset "3 WRF_Chem_EP2 — thermal + Lindemann-saturating" begin
        rxn = Dict("equation" => "OH + NO2 => HNO3", "a0" => 1.0e-14, "c0" => 0.0,
                   "a2" => 2.6e-11, "c2" => 0.0, "a3" => 6.0e-31, "c3" => 0.0)
        rcs = Dict{SpeciesID,Float64}(sid("OH") => 1.0, sid("NO2") => 1.0)
        kin = HANDLERS["wrf-ep2"](rxn, rcs, name_to_id, ctx_for(rcs))
        actual = wrf_chem_k(kin, 298.0, c_si("M")) * c_si("OH") * c_si("NO2") * X
        km = 6.0e-31 * CGS["M"]
        expected = (1.0e-14 + km / (1 + km / 2.6e-11)) * CGS["OH"] * CGS["NO2"]
        @test actual ≈ expected rtol = 1e-10
        @test expected ≈ 9.522195e5 rtol = 1e-6     # hand anchor, k=9.522195e-12 × 1e17
        # Second T (real RHNO3-like params, all c_i active)
        rxn2 = Dict("equation" => "OH + NO2 => HNO3", "a0" => 2.4e-14, "c0" => -460.0,
                    "a2" => 2.7e-17, "c2" => -2199.0, "a3" => 6.5e-34, "c3" => -1335.0)
        kin2 = HANDLERS["wrf-ep2"](rxn2, rcs, name_to_id, ctx_for(rcs))
        T2 = 260.0
        actual2 = wrf_chem_k(kin2, T2, c_si("M")) * c_si("OH") * c_si("NO2") * X
        k0 = 2.4e-14 * exp(460.0 / T2)
        k2 = 2.7e-17 * exp(2199.0 / T2)
        k3 = 6.5e-34 * exp(1335.0 / T2) * CGS["M"]
        @test actual2 ≈ (k0 + k2 * k3 / (k2 + k3)) * CGS["OH"] * CGS["NO2"] rtol = 1e-10
    end

    @testset "4 WRF_Chem_EP3 — named bath pins the @ord / @ord+1 split of a1/a2" begin
        rxn = Dict("equation" => "HO2 + HO2 => H2O2 + O2", "a1" => 3.0e-13, "b1" => 0.0,
                   "c1" => 0.0, "a2" => 1.0e-33, "b2" => 0.0, "c2" => 0.0, "bath" => "O2")
        rcs = Dict{SpeciesID,Float64}(sid("HO2") => 2.0)
        kin = HANDLERS["wrf-ep3"](rxn, rcs, name_to_id, ctx_for(rcs))
        actual = wrf_chem_k(kin, 298.0, c_si("O2")) * c_si("HO2")^2 * X
        expected = (3.0e-13 + 1.0e-33 * CGS["O2"]) * CGS["HO2"]^2
        @test actual ≈ expected rtol = 1e-10
        @test expected ≈ 3.05e3 rtol = 1e-6         # hand anchor, k=3.05e-13 × 1e16
        # Second T (b1, c1, c2 active)
        rxn2 = merge(rxn, Dict("b1" => -2.0, "c1" => 250.0, "c2" => -500.0))
        kin2 = HANDLERS["wrf-ep3"](rxn2, rcs, name_to_id, ctx_for(rcs))
        T2 = 260.0
        actual2 = wrf_chem_k(kin2, T2, c_si("O2")) * c_si("HO2")^2 * X
        expected2 = (3.0e-13 * (T2 / 300.0)^(-2.0) * exp(-250.0 / T2) +
                     1.0e-33 * exp(500.0 / T2) * CGS["O2"]) * CGS["HO2"]^2
        @test actual2 ≈ expected2 rtol = 1e-10
    end

    @testset "5 WRF_Chem_Peroxy — declared Σν+1 order drives the a-diag conversion" begin
        xnames = ["HO2", "CH3O2", "CO", "NO2", "O3", "H2O2", "CH4", "NO", "OH", "HNO3"]
        rxn = Dict("equation" => "XO2 => HO2", "row" => 1)
        for (j, nm) in enumerate(xnames)
            rxn["x$j"] = nm
        end
        rxn["a-diag"] = [2.0e-13, 1.0e-12, 1.0e-13, 1.0e-13, 1.0e-13,
                         1.0e-13, 1.0e-13, 1.0e-13, 1.0e-13, 1.0e-13]
        rxn["b-diag"] = zeros(10)
        rcs = Dict{SpeciesID,Float64}(sid("HO2") => 1.0)      # unimolecular row
        # Σν = 1 → the row declares effective order 2 ({HO2: 2.0}, as the converter
        # emits on every wrf-peroxy row): the a-diag converts at the DECLARED order.
        kin = HANDLERS["wrf-peroxy"](rxn, rcs, name_to_id, mkctx(2))
        c_state = Dict{SpeciesID,Float64}(
            sid(nm) => (nm == "HO2" ? CGS["HO2"] :
                        nm == "CH3O2" ? CGS["CH3O2"] : 0.0) / X for nm in xnames)
        actual = wrf_chem_k(kin, 298.0; c = c_state) * c_si("HO2") * X
        factor_hand = 2.0e-13 * CGS["HO2"] +
                      2.0 * sqrt(2.0e-13 * 1.0e-12) * CGS["CH3O2"]
        expected = factor_hand * CGS["HO2"]
        @test actual ≈ expected rtol = 1e-10
        @test expected ≈ 1.988854e4 rtol = 1e-6     # hand anchor, factor=1.988854e-4 × 1e8
        # Guard: the declaration must account for the factor's one concentration.
        # An undeclared row (effective = Σν) is off by exactly one power of X;
        # so is a bimolecular row without its Σν+1 = 3 declaration.
        @test_throws ErrorException HANDLERS["wrf-peroxy"](rxn, rcs, name_to_id, mkctx(1))
        rcs2 = Dict{SpeciesID,Float64}(sid("HO2") => 1.0, sid("CH3O2") => 1.0)
        @test_throws ErrorException HANDLERS["wrf-peroxy"](rxn, rcs2, name_to_id, mkctx(2))
        # Bimolecular row WITH its {HO2: 2.0} declaration (N = Σν+1 = 3): loads,
        # a-diag converts at order 3, and the flux still pins against the inline
        # Fortran form (factor × [HO2][CH3O2]) — the X-exponent audit holds at any N.
        kin2 = HANDLERS["wrf-peroxy"](rxn, rcs2, name_to_id, mkctx(3))
        actual2 = wrf_chem_k(kin2, 298.0; c = c_state) * c_si("HO2") * c_si("CH3O2") * X
        @test actual2 ≈ factor_hand * CGS["HO2"] * CGS["CH3O2"] rtol = 1e-10
        # Second T (negative activation b-diag, cross-term gets the mean b)
        rxn_b = copy(rxn)
        rxn_b["b-diag"] = [190.0, 0.0, 500.0, 0.0, 0.0, 1980.0, 1000.0, 1000.0, 1000.0, 1000.0]
        kin_b = HANDLERS["wrf-peroxy"](rxn_b, rcs, name_to_id, mkctx(2))
        T2 = 260.0
        actual_b = wrf_chem_k(kin_b, T2; c = c_state) * c_si("HO2") * X
        fb = 2.0e-13 * exp(190.0 / T2) * CGS["HO2"] +
             2.0 * sqrt(2.0e-13 * 1.0e-12) * exp(0.5 * (190.0 + 0.0) / T2) * CGS["CH3O2"]
        @test actual_b ≈ fb * CGS["HO2"] rtol = 1e-10
    end

    @testset "6 WRF_Chem_Keff — NUME/DEN branching weight" begin
        rxn = Dict("equation" => "ISOP + OH => ISOP + OH", "A0" => 1.0e-11, "B0" => 0.0,
                   "C0" => 0.0, "y1" => 0.9, "y2" => 0.1, "nume" => "NUME", "den" => "DEN")
        rcs = Dict{SpeciesID,Float64}(sid("ISOP") => 1.0, sid("OH") => 1.0)
        kin = HANDLERS["wrf-keff"](rxn, rcs, name_to_id, ctx_for(rcs))
        c_nd = Dict{SpeciesID,Float64}(sid("NUME") => c_si("NUME"), sid("DEN") => c_si("DEN"))
        actual = wrf_chem_k(kin, 298.0; c = c_nd) * c_si("ISOP") * c_si("OH") * X
        w = 2.0e8 / (2.0e8 + 2.0e8 + 1.0e-38)
        expected = 1.0e-11 * (0.9 * w + 0.1 * (1 - w)) * CGS["ISOP"] * CGS["OH"]
        @test actual ≈ expected rtol = 1e-10
        @test expected ≈ 5.0e4 rtol = 1e-6          # hand anchor, k=5e-12 × 1e16
        # Second T (real mozart S003 params, B0/C0 active)
        rxn2 = merge(rxn, Dict("A0" => 2.5e-11, "B0" => -408.0, "C0" => -1.5,
                               "y1" => 0.0104, "y2" => 0.0078))
        kin2 = HANDLERS["wrf-keff"](rxn2, rcs, name_to_id, ctx_for(rcs))
        T2 = 260.0
        actual2 = wrf_chem_k(kin2, T2; c = c_nd) * c_si("ISOP") * c_si("OH") * X
        expected2 = 2.5e-11 * exp(408.0 / T2) * (T2 / 300.0)^(-1.5) *
                    (0.0104 * w + 0.0078 * (1 - w)) * CGS["ISOP"] * CGS["OH"]
        @test actual2 ≈ expected2 rtol = 1e-10
    end

    @testset "7 WRF_Chem_Keff2 — T-free branch weight" begin
        rxn = Dict("equation" => "ISOP + OH => ISOP + OH", "C0" => 1.0e-11, "y1" => 0.7,
                   "y2" => 0.3, "nume" => "NUME", "den" => "DEN")
        rcs = Dict{SpeciesID,Float64}(sid("ISOP") => 1.0, sid("OH") => 1.0)
        kin = HANDLERS["wrf-keff2"](rxn, rcs, name_to_id, ctx_for(rcs))
        c_nd = Dict{SpeciesID,Float64}(sid("NUME") => c_si("NUME"), sid("DEN") => c_si("DEN"))
        actual = wrf_chem_k(kin, 298.0; c = c_nd) * c_si("ISOP") * c_si("OH") * X
        w = 2.0e8 / (2.0e8 + 2.0e8 + 1.0e-38)
        expected = 1.0e-11 * (0.7 * w + 0.3 * (1 - w)) * CGS["ISOP"] * CGS["OH"]
        @test actual ≈ expected rtol = 1e-10
        @test expected ≈ 5.0e4 rtol = 1e-6          # hand anchor, k=5e-12 × 1e16
    end

    @testset "8 WRF_Chem_VbsYield — T-free (0 rows in current mechanisms; regression)" begin
        rxn = Dict("equation" => "ISOP + OH => ISOP + OH", "prefactor" => 1.0e-11,
                   "alpha-hi" => 1.3, "alpha-lo" => 0.7, "mw-ratio" => 1.0,
                   "nume" => "NUME", "den" => "DEN")
        rcs = Dict{SpeciesID,Float64}(sid("ISOP") => 1.0, sid("OH") => 1.0)
        kin = HANDLERS["wrf-vbs-yield"](rxn, rcs, name_to_id, ctx_for(rcs))
        c_nd = Dict{SpeciesID,Float64}(sid("NUME") => c_si("NUME"), sid("DEN") => c_si("DEN"))
        actual = wrf_chem_k(kin, 298.0; c = c_nd) * c_si("ISOP") * c_si("OH") * X
        w = 2.0e8 / (2.0e8 + 2.0e8 + 1.0e-38)
        expected = 1.0e-11 * (1.3 * w + 0.7 * (1 - w)) * 1.0 * CGS["ISOP"] * CGS["OH"]
        @test actual ≈ expected rtol = 1e-10
        @test expected ≈ 1.0e5 rtol = 1e-6          # hand anchor, k=1e-11 × 1e16
    end

    @testset "9 WRF_Chem_Usr9H2O — real mozart row (EXTERNAL-ENV H2O; order-3 row)" begin
        rxn = Dict("equation" => "2 HO2 + H2O => H2O2", "ko" => 2.3e-13,
                   "ko-ea" => -600.0, "kinf" => 1.7e-33, "kinf-ea" => -1000.0,
                   "fc" => 1.4e-21, "fc-ea" => -2200.0, "h2o" => "H2O")
        rcs = Dict{SpeciesID,Float64}(sid("HO2") => 2.0, sid("H2O") => 1.0)
        kin = HANDLERS["wrf-usr9"](rxn, rcs, name_to_id, ctx_for(rcs))
        c_h2o = Dict{SpeciesID,Float64}(sid("H2O") => c_si("H2O"))
        actual = wrf_chem_k(kin, 298.0; M = c_si("M"), c = c_h2o) *
                 c_si("HO2")^2 * c_si("H2O") * X
        ko = 2.3e-13 * exp(600.0 / 298.0)
        kinf = 1.7e-33 * exp(1000.0 / 298.0) * CGS["M"]
        fc = 1 / CGS["H2O"] + 1.4e-21 * exp(2200.0 / 298.0)
        expected = (ko + kinf) * fc * CGS["HO2"]^2 * CGS["H2O"]
        @test actual ≈ expected rtol = 1e-10
        @test expected ≈ 4.926417e4 rtol = 1e-6     # hand anchor (probe saw 4.89e4)
        # Second T (all three Ea active)
        actual2 = wrf_chem_k(kin, 260.0; M = c_si("M"), c = c_h2o) *
                  c_si("HO2")^2 * c_si("H2O") * X
        ko2 = 2.3e-13 * exp(600.0 / 260.0)
        kinf2 = 1.7e-33 * exp(1000.0 / 260.0) * CGS["M"]
        fc2 = 1 / CGS["H2O"] + 1.4e-21 * exp(2200.0 / 260.0)
        @test actual2 ≈ (ko2 + kinf2) * fc2 * CGS["HO2"]^2 * CGS["H2O"] rtol = 1e-10
    end

    @testset "10 WRF_Chem_Ho2Ho2H2O — (rx1 + rx2·M)(1 + rx3·[H2O])" begin
        rxn = Dict("equation" => "2 HO2 => H2O2 + O2", "rx1" => 3.0e-13, "rx1-ea" => 0.0,
                   "rx2" => 2.0e-33, "rx2-ea" => 0.0, "rx3" => 1.4e-21, "rx3-ea" => 0.0,
                   "h2o" => "H2O")
        rcs = Dict{SpeciesID,Float64}(sid("HO2") => 2.0)
        kin = HANDLERS["wrf-ho2ho2-h2o"](rxn, rcs, name_to_id, ctx_for(rcs))
        c_h2o = Dict{SpeciesID,Float64}(sid("H2O") => c_si("H2O"))
        actual = wrf_chem_k(kin, 298.0; M = c_si("M"), c = c_h2o) * c_si("HO2")^2 * X
        expected = (3.0e-13 + 2.0e-33 * CGS["M"]) * (1 + 1.4e-21 * CGS["H2O"]) *
                   CGS["HO2"]^2
        @test actual ≈ expected rtol = 1e-10
        @test expected ≈ 3.50147e3 rtol = 1e-6      # hand anchor, k=3.501470e-13 × 1e16
        # Second T (real nmhc9 usr_HO2_HO2 eas on all three terms)
        rxn2 = merge(rxn, Dict("rx1" => 1.5e-12, "rx1-ea" => -19.0,
                               "rx2-ea" => -1000.0, "rx3-ea" => -2200.0))
        kin2 = HANDLERS["wrf-ho2ho2-h2o"](rxn2, rcs, name_to_id, ctx_for(rcs))
        T2 = 260.0
        actual2 = wrf_chem_k(kin2, T2; M = c_si("M"), c = c_h2o) * c_si("HO2")^2 * X
        expected2 = (1.5e-12 * exp(19.0 / T2) + 2.0e-33 * exp(1000.0 / T2) * CGS["M"]) *
                    (1 + 1.4e-21 * exp(2200.0 / T2) * CGS["H2O"]) * CGS["HO2"]^2
        @test actual2 ≈ expected2 rtol = 1e-10
    end

    @testset "11 WRF_Chem_K46 — rational Arrhenius k0 + k2·k3/(k2+k3)" begin
        rxn = Dict("equation" => "OH + ISOP => products", "k0" => 1.0e-12, "k0-ea" => 0.0,
                   "k2" => 2.0e-12, "k2-ea" => 0.0, "k3" => 3.0e-12, "k3-ea" => 0.0)
        rcs = Dict{SpeciesID,Float64}(sid("OH") => 1.0, sid("ISOP") => 1.0)
        kin = HANDLERS["wrf-k46"](rxn, rcs, name_to_id, ctx_for(rcs))
        actual = wrf_chem_k(kin, 298.0) * c_si("OH") * c_si("ISOP") * X
        expected = (1.0e-12 + (2.0e-12 * 3.0e-12) / (2.0e-12 + 3.0e-12)) *
                   CGS["OH"] * CGS["ISOP"]
        @test actual ≈ expected rtol = 1e-10
        @test expected ≈ 2.2e4 rtol = 1e-6          # hand anchor, k=2.2e-12 × 1e16
        # Second T (all three Ea active)
        rxn2 = merge(rxn, Dict("k0-ea" => -785.0, "k2-ea" => -1440.0, "k3-ea" => -725.0))
        kin2 = HANDLERS["wrf-k46"](rxn2, rcs, name_to_id, ctx_for(rcs))
        T2 = 260.0
        actual2 = wrf_chem_k(kin2, T2) * c_si("OH") * c_si("ISOP") * X
        k0 = 1.0e-12 * exp(785.0 / T2)
        k2 = 2.0e-12 * exp(1440.0 / T2)
        k3 = 3.0e-12 * exp(725.0 / T2)
        @test actual2 ≈ (k0 + k2 * k3 / (k2 + k3)) * CGS["OH"] * CGS["ISOP"] rtol = 1e-10
    end

    @testset "12 SigmoidBranching — σ branch and is_complement" begin
        mk(comp) = Dict("equation" => "OH + ISOP => products", "A" => 1.0e-12, "B" => 0.0,
                        "C" => 2.0, "D" => 600.0, "is_complement" => comp)
        rcs = Dict{SpeciesID,Float64}(sid("OH") => 1.0, sid("ISOP") => 1.0)
        sig(T) = 1 / (1 + 2.0 * exp(600.0 / T))
        for comp in (false, true)
            kin = HANDLERS["sigmoid-branching"](mk(comp), rcs, name_to_id, ctx_for(rcs))
            actual = wrf_chem_k(kin, 298.0) * c_si("OH") * c_si("ISOP") * X
            expected = (comp ? 1 - sig(298.0) : sig(298.0)) * 1.0e-12 *
                       CGS["OH"] * CGS["ISOP"]
            @test actual ≈ expected rtol = 1e-10
        end
        @test 1.0e-12 * sig(298.0) ≈ 6.258679e-14 rtol = 1e-6        # hand anchors
        @test 1.0e-12 * (1 - sig(298.0)) ≈ 9.374132e-13 rtol = 1e-6
        # Second T
        kin = HANDLERS["sigmoid-branching"](mk(false), rcs, name_to_id, ctx_for(rcs))
        actual2 = wrf_chem_k(kin, 260.0) * c_si("OH") * c_si("ISOP") * X
        @test actual2 ≈ sig(260.0) * 1.0e-12 * CGS["OH"] * CGS["ISOP"] rtol = 1e-10
    end

    @testset "13 Photolysis — scenario J channels with cap (unit-free)" begin
        rxn = Dict("equation" => "H2O2 => 2 OH",
                   "channels" => [Dict("name" => "j1", "scale" => 2.0)], "cap" => 1.0e-4)
        rcs = Dict{SpeciesID,Float64}(sid("H2O2") => 1.0)
        kin = HANDLERS["wrf-photolysis"](rxn, rcs, name_to_id, ctx_for(rcs))
        @test kin isa Photolysis
        # Photolysis lowers through the library default symbolic_rate (it consumes
        # rate_powers), so a declaration would change the EVALUATED rate — the WRF
        # wrapper must reject it like every other mass-action law.
        @test_throws ErrorException HANDLERS["wrf-photolysis"](rxn, rcs, name_to_id, mkctx(2))
        @test kin.A == 0.0 && kin.cap == 1.0e-4 && kin.channels == ["j1" => 2.0]
        jrate(k, J) = begin                          # mirrors the audit's evaluator
            jv = sum(s * J for (_, s) in k.channels)
            isnan(k.cap) ? jv : min(jv, k.cap)
        end
        for J in (3.0e-5, 1.0e-3)
            actual = jrate(kin, J) * c_si("H2O2") * X
            @test actual ≈ min(2.0 * J, 1.0e-4) * CGS["H2O2"] rtol = 1e-12
        end
        @test jrate(kin, 3.0e-5) ≈ 6.0e-5 rtol = 1e-12    # hand anchors
        @test jrate(kin, 1.0e-3) ≈ 1.0e-4 rtol = 1e-12    # (cap trims)
    end

    @testset "CONVENTION diagnostic — _meff composition vs WRF cair (F4 gate; NOT pass/fail)" begin
        csv = joinpath(@__DIR__, "..", "output", "data", "mozart_mosaic_4bin", "box_states_diurnal.csv")
        if isfile(csv)
            lines = readlines(csv)
            hdr = strip.(split(first(lines), ","))
            row = split(lines[2], ",")
            c = Dict(hdr[i] => parse(Float64, row[i]) for i in 2:length(hdr))  # mol/m³
            meff = sum(values(c))
            cair = get(c, "AIR", NaN)
            msg = ("CONVENTION: M_eff(composition) = $(meff) mol/m3, cair = $(cair) mol/m3, " *
                   "M_eff/cair = $(meff/cair) — the +22% M-boost on _meff-composition rows " *
                   "(fix-spec F4). All M-boosted pins above stay green either way because " *
                   "they pass M explicitly; F4 adoption is a separately pinned decision.")
            println(msg)
            @info "F4 gate diagnostic" meff cair ratio = meff / cair
        else
            println("CONVENTION: mozart trajectory not found — diagnostic skipped")
        end
    end

end
println("test_wrf_rates_pins.jl: DONE")

@testset "14 WRF_Chem_VbsYield — dimensionless channel weight (prefactor 1.0)" begin
    # mozart_aq's bare vbs_yield callsites carry coef = 1.0: a pure
    # dimensionless channel weight. Folding it as an order-2 rate constant
    # inflated it by X = 6.022e17 and gated the mozart_aq titration basin.
    rxn = Dict("equation" => "BIGENE + OH => BIGENE + OH + CVASOA4",
               "prefactor" => 1.0, "alpha-hi" => 0.075, "alpha-lo" => 0.0,
               "mw-ratio" => 120.0 / 250.0,
               "nume" => "NUME", "den" => "DEN")
    reactants = Dict(sid("BIGENE") => 1.0, sid("OH") => 1.0)
    kin = HANDLERS["wrf-vbs-yield"](rxn, reactants, name_to_id, ctx_for(reactants))
    @test kin.prefactor == 1.0                     # dimensionless: no X-fold
    rxn["prefactor"] = 5.4e-11                     # dimensional rate constant
    kin2 = HANDLERS["wrf-vbs-yield"](rxn, reactants, name_to_id, ctx_for(reactants))
    @test kin2.prefactor ≈ 5.4e-11 * X             # order-2 fold applies
end

@testset "15 WRF_Chem_ChemAct — Troe + chemical activation (racm_soa_vbs k57 CO+OH)" begin
    # racm_soa_vbs.def k57 == racm_soa_vbs_het.def k63 (byte-identical bodies):
    # troe limb k0 = 5.9e-33*(300/T)^1.4*M, kinf = 1.1e-12*(300/T)^-1.3, Fc = 0.6;
    # chem-act limb kact/(1+Pr_a)*F(Pr_a) with kact = 1.5e-13*(300/T)^-0.6 and
    # Pr_a = kact*M/(2.9e9*(300/T)^-6.1) — the activation numerator carries NO [M]
    # (the Fortran divides kinf_act by C_M), unlike the textbook k0[M]/(1+Pr) form.
    rxn = Dict("equation" => "CO + OH => HO2",
               "k0" => 5.9e-33, "n0" => 1.4, "kinf" => 1.1e-12, "ninf" => -1.3,
               "Fc" => 0.6, "kact" => 1.5e-13, "nact" => -0.6,
               "kinf_act" => 2.9e9, "ninf_act" => -6.1)
    rcs = Dict{SpeciesID,Float64}(sid("CO") => 1.0, sid("OH") => 1.0)
    kin = HANDLERS["wrf-chem-act"](rxn, rcs, name_to_id, ctx_for(rcs))
    k57(T, M) = begin
        zt = 300.0 / T
        k0 = 5.9e-33 * zt^1.4 * M
        kinf = 1.1e-12 * zt^-1.3
        Pr = k0 / kinf
        troe = k0 / (1 + Pr) * 0.6^(1 / (1 + log10(Pr)^2))
        kact = 1.5e-13 * zt^-0.6
        Pr_a = kact * M / (2.9e9 * zt^-6.1)
        cact = kact / (1 + Pr_a) * 0.6^(1 / (1 + log10(Pr_a)^2))
        troe + cact
    end
    # hand-computed anchors vs the Fortran formulas (task W2 pins)
    @test k57(298.0, 2.46e19) ≈ 2.378375e-13 rtol = 1e-6
    @test k57(298.0, 1.0e16) ≈ 1.475761e-13 rtol = 1e-6
    for (T, M) in ((298.0, 2.46e19), (298.0, 1.0e16), (260.0, 2.46e19))
        actual = wrf_chem_k(kin, T, M / X) * c_si("CO") * c_si("OH") * X
        @test actual ≈ k57(T, M) * CGS["CO"] * CGS["OH"] rtol = 1e-10
    end
end
