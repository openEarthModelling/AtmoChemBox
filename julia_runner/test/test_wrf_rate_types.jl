# WRF-Chem rate-law family tests — standalone, against an UNMODIFIED ChemMechSim
# plus the WRF_Chem extension module from this repository (julia_runner/src/WRF_Chem/WRF_Chem.jl).
#
# Numeric formulas are pinned against the original WRF Fortran bodies
# (WRFUserRateLaws.f90 + the nmhc9/cbmz_bb/mozart_mosaic_4bin INLINE blocks);
# the handler-wiring set covers YAML loading, the default-efficiency override
# parsers, and symbolic lowering + simulation of the species-referencing laws.

using Test
using ChemMechSim
using OrdinaryDiffEq
using SciMLBase
using ModelingToolkit

include(joinpath(@__DIR__, "..", "src", "Photolysis.jl"))
include(joinpath(@__DIR__, "..", "src", "WRF_Chem", "WRF_Chem.jl"))
using .WRF_Chem

@testset "WRF_Chem_TroeFc: RJPL body (nmhc9 r31) pinned" begin
    # RJPL(1.8D-31, 3.2, 4.7D-12, 1.4, M, TEMP) at T=298, M=2.46e19 (file units)
    T, M = 298.0, 2.46e19
    k0 = 1.8e-31 * (T / 300.0)^(-3.2) * M
    kinf = 4.7e-12 * (T / 300.0)^(-1.4)
    Pr = k0 / kinf
    expected = kinf * (Pr / (1 + Pr)) * 0.6^(1 / (1 + log10(Pr)^2))
    NA = 6.02214076e23
    conc_f = 1e6 / NA
    # canonical SI: order-3 A ×(1e-2)^6·N_A², order-2 A ×(1e-2)^3·N_A; M → mol/m³
    low = WRF_Chem_ArrLimit(1.8e-31 * (1e-2)^(6) * NA^2, -3.2, 0.0)
    high = WRF_Chem_ArrLimit(4.7e-12 * (1e-2)^(3) * NA, -1.4, 0.0)
    kin = WRF_Chem_TroeFc(low, high, 0.6, 1.0)
    @test wrf_chem_k(kin, T, M * conc_f) ≈ expected * (1e-2)^(3) * NA rtol = 1e-12
end

@testset "WRF_Chem_TroeFc: TROEE outer-Arrhenius absorption is exact" begin
    T, M = 250.0, 2.4e19
    A, B = 4.76e26, 10900.0
    k0 = 1.8e-31 * (300 / T)^(3.2) * M
    kinf = 4.7e-12 * (300 / T)^(1.4)
    direct = A * exp(-B / T) * (kinf * (k0 / kinf) / (1 + k0 / kinf) *
                                0.6^(1 / (1 + log10(k0 / kinf)^2)))
    NA = 6.02214076e23
    conc_f = 1e6 / NA
    low = WRF_Chem_ArrLimit(1.8e-31 * A * (1e-2)^(6) * NA^2, -3.2, B)
    high = WRF_Chem_ArrLimit(4.7e-12 * A * (1e-2)^(3) * NA, -1.4, B)
    @test wrf_chem_k(WRF_Chem_TroeFc(low, high, 0.6, 1.0), T, M * conc_f) ≈ direct * (1e-2)^(3) * NA rtol = 1e-10
end

@testset "WRF_Chem_ChemAct: k57/k63 CO+OH chemical activation (racm_soa_vbs) pinned" begin
    # racm_soa_vbs.def k57 == racm_soa_vbs_het.def k63 (byte-identical bodies):
    # troe limb k0 = 5.9e-33*(300/T)^1.4*M, kinf = 1.1e-12*(300/T)^-1.3, Fc = 0.6;
    # chem-act limb kact = 1.5e-13*(300/T)^-0.6/(1+Pr_a)*F(Pr_a) with
    # Pr_a = kact*M/(2.9e9*(300/T)^-6.1) — the numerator carries NO M.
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
    NA = 6.02214076e23
    conc_f = 1e6 / NA
    # canonical SI: order-3 A ×(1e-2)^6·NA², order-2 A ×(1e-2)^3·NA, order-1 A ×1
    low = WRF_Chem_ArrLimit(5.9e-33 * (1e-2)^(6) * NA^2, -1.4, 0.0)
    high = WRF_Chem_ArrLimit(1.1e-12 * (1e-2)^(3) * NA, 1.3, 0.0)
    act = WRF_Chem_ArrLimit(1.5e-13 * (1e-2)^(3) * NA, 0.6, 0.0)
    actkinf = WRF_Chem_ArrLimit(2.9e9, 6.1, 0.0)
    kin = WRF_Chem_ChemAct(low, high, 0.6, act, actkinf, 1.0)
    for (T, M) in ((298.0, 2.46e19), (298.0, 1.0e16), (260.0, 2.46e19))
        @test wrf_chem_k(kin, T, M * conc_f) ≈ k57(T, M) * (1e-2)^(3) * NA rtol = 1e-10
    end
    @test k57(298.0, 2.46e19) ≈ 2.378375e-13 rtol = 1e-6    # hand anchor, tropopause M
    @test k57(298.0, 1.0e16) ≈ 1.475761e-13 rtol = 1e-6     # hand anchor, low-M (act-dominated)
end

@testset "WRF_Chem_Dransfield: TROE2 body (nmhc9 r30) pinned" begin
    T, M = 298.0, 2.46e19
    beta, k0, k0e, kinf, Tc = 0.933, 2.85e-30, -2.67, 3.13e-11, 363.0
    k0t = k0 * (T / 300.0)^k0e
    bcrit = beta * M * k0t / kinf
    Trat = T / Tc
    dN = (1 - bcrit >= 0 ? 1 : -1) * abs(0.1 - 0.2605766891419492 * Trat)
    N = 0.75 + 0.5515539920171264 * Trat
    Bx = (log10(bcrit) - 0.12) / (N + dN)
    expected = k0t * (beta * M / (1 + bcrit)) * exp(-Trat / (1 + Bx^2))
    NA = 6.02214076e23
    conc_f = 1e6 / NA
    kin = WRF_Chem_Dransfield(beta, k0 * (1e-2)^(6) * NA^2, k0e, kinf * (1e-2)^(3) * NA, Tc)
    @test wrf_chem_k(kin, T, M * conc_f) ≈ expected * (1e-2)^(3) * NA rtol = 1e-12
end

@testset "WRF_Chem_Usr9H2O / WRF_Chem_Ho2Ho2H2O: water-dependent bodies pinned" begin
    T = 298.0
    M_file, h2o_file = 2.46e19, 3.9e17       # molec/cm³ (file units)
    ko = 2.3e-13 * exp(600 / T)
    kinf = 1.7e-33 * exp(1000 / T) * M_file
    fc = 1 / h2o_file + 1.4e-21 * exp(2200 / T)
    expected_usr9 = (ko + kinf) * fc
    NA = 6.02214076e23
    conc_f = 1e6 / NA
    h2o_id = SpeciesID(1)
    kin9 = WRF_Chem_Usr9H2O(2.3e-13 * NA / 1e6, -600.0, 1.7e-33 * NA^2 / 1e12, -1000.0,
                      1.4e-21 * NA / 1e6, -2200.0, h2o_id)
    got9 = wrf_chem_k(kin9, T; M=M_file * conc_f, c=Dict(h2o_id => h2o_file * conc_f))
    @test got9 ≈ expected_usr9 / conc_f^2 rtol = 1e-10

    rx1 = 1.5e-12 * exp(19 / T)
    rx2 = 1.7e-33 * exp(1000 / T) * M_file
    rx3 = 1.4e-21 * exp(2200 / T) * h2o_file
    expected_rho = (rx1 + rx2) * (1 + rx3)
    kinrho = WRF_Chem_Ho2Ho2H2O(1.5e-12 * NA / 1e6, -19.0, 1.7e-33 * NA^2 / 1e12, -1000.0,
                          1.4e-21 * NA / 1e6, -2200.0, h2o_id)
    gotrho = wrf_chem_k(kinrho, T; M=M_file * conc_f, c=Dict(h2o_id => h2o_file * conc_f))
    @test gotrho ≈ expected_rho / conc_f rtol = 1e-10
end

@testset "WRF_Chem_Keff / WRF_Chem_Peroxy / WRF_Chem_K46 / WRF_Chem_EP2 / WRF_Chem_EP3 bodies pinned" begin
    T = 298.0
    NA = 6.02214076e23
    conc_f = 1e6 / NA
    nume, den = 3.0e6, 7.0e6
    w = nume / (nume + den + 1e-35)
    expected_keff = 2.5e-11 * exp(408 / T) * (0.0104 * w + 0.0078 * (1 - w))
    n_id, d_id = SpeciesID(1), SpeciesID(2)
    kinkeff = WRF_Chem_Keff(2.5e-11 * NA / 1e6, -408.0, 0.0, 0.0104, 0.0078, n_id, d_id)
    @test wrf_chem_k(kinkeff, T; c=Dict(n_id => nume * conc_f, d_id => den * conc_f)) ≈
          expected_keff / conc_f rtol = 1e-10

    adiag = [2.5e-13, 6.8e-14, 2.9e-12, 8.0e-12, 1.0e-12, 5.3e-16, 3.1e-14, 3.1e-14, 3.1e-14, 3.1e-14]
    bdiag = [190.0, 0.0, 500.0, 0.0, 0.0, 1980.0, 1000.0, 1000.0, 1000.0, 1000.0]
    sids = [SpeciesID(i) for i in 1:10]
    cvec = Dict(sid => 1.0e5 * conc_f for sid in sids)
    a13 = 1.3e-12; b13 = 640.0
    factor = 0.0
    for J in 1:10
        aij = (J == 3) ? a13 : (J == 1 ? adiag[1] : 2.0 * sqrt(adiag[1] * adiag[J]))
        bij = (J == 3) ? b13 : (J == 1 ? bdiag[1] : 0.5 * (bdiag[1] + bdiag[J]))
        factor += aij * exp(bij / T) * 1.0e5
    end
    kinp = WRF_Chem_Peroxy(1, sids, adiag .* NA ./ 1e6, bdiag, a13 * NA / 1e6, b13)
    # a_can·c_can = a_file·c_file (order-2 A and conc conversion factors cancel).
    @test wrf_chem_k(kinp, T; c=cvec) ≈ factor rtol = 1e-10

    k0 = 7.2e-15 * exp(785 / T); k2 = 4.1e-16 * exp(1440 / T); k3 = 1.9e-33 * exp(725 / T)
    kink46 = WRF_Chem_K46(7.2e-15 * NA / 1e6, -785.0, 4.1e-16 * NA / 1e6, -1440.0,
                    1.9e-33 * NA / 1e6, -725.0)
    @test wrf_chem_k(kink46, T) ≈ (k0 + k2 * k3 / (k2 + k3)) * NA / 1e6 rtol = 1e-12

    M = 2.46e19
    kinep3 = WRF_Chem_EP3(1.5e-13 * NA / 1e6, 0.0, 0.0,
                    1.5e-13 * 8.18e-23 * 300.0 * NA^2 / 1e12, 1.0, 0.0, nothing)
    @test wrf_chem_k(kinep3, T, M * conc_f) ≈ 1.5e-13 * (1 + 8.18e-23 * T * M) * NA / 1e6 rtol = 1e-10

    k0r = 2.4e-14 * exp(460 / T); k2r = 2.7e-17 * exp(2199 / T); k3r = 6.5e-34 * exp(1335 / T) * M
    kinep2 = WRF_Chem_EP2(2.4e-14 * NA / 1e6, -460.0, 2.7e-17 * NA / 1e6, -2199.0,
                    6.5e-34 * NA^2 / 1e12, -1335.0)
    @test wrf_chem_k(kinep2, T, M * conc_f) ≈ (k0r + k2r * k3r / (k2r + k3r)) / conc_f rtol = 1e-10
end

@testset "Photolysis + SigmoidBranching ride the generic paramspec protocol" begin
    kin = Photolysis(["Pj_no2" => 3.7], NaN, 0.0)
    @test needs_T(kin) == false
    spec = ChemMechSim.paramspec(kin)
    @test length(spec) == 1 && spec[1][1] == :A && spec[1][2] isa ChemMechSim.AFactor
    @test ChemMechSim.body(kin)(3.7e-2, 298.0) == 3.7e-2

    sig = SigmoidBranching(3.8e-13, 780.0, 498.0, -1160.0, false)
    T0 = 298.0
    σ = 1 / (1 + 498.0 * exp(-1160.0 / T0))
    @test wrf_chem_k(sig, T0) ≈ 3.8e-13 * exp(780.0 / T0) * σ rtol = 1e-12
end

@testset "WRF handler wiring through load_mechanism (incl. overrides)" begin
    yaml = """
    units: {length: cm, time: s, quantity: molec, activation-energy: K}
    phases:
      - name: gas
        thermo: ideal-gas
        species: [HO2, H2O, H2O2, M, NUME, DEN, ISOP, OH, O1D_CB4, CO]
        reactions: all
    species:
      - {name: HO2,  composition: {Ar: 1}, thermo: {model: constant-cp, h0: 0, s0: 0, cp0: 0}}
      - {name: H2O,  composition: {Ar: 1}, thermo: {model: constant-cp, h0: 0, s0: 0, cp0: 0}}
      - {name: H2O2, composition: {Ar: 1}, thermo: {model: constant-cp, h0: 0, s0: 0, cp0: 0}}
      - {name: M,    composition: {Ar: 1}, thermo: {model: constant-cp, h0: 0, s0: 0, cp0: 0}}
      - {name: NUME, composition: {Ar: 1}, thermo: {model: constant-cp, h0: 0, s0: 0, cp0: 0}}
      - {name: DEN,  composition: {Ar: 1}, thermo: {model: constant-cp, h0: 0, s0: 0, cp0: 0}}
      - {name: ISOP, composition: {Ar: 1}, thermo: {model: constant-cp, h0: 0, s0: 0, cp0: 0}}
      - {name: OH,   composition: {Ar: 1}, thermo: {model: constant-cp, h0: 0, s0: 0, cp0: 0}}
      - {name: O1D_CB4, composition: {Ar: 1}, thermo: {model: constant-cp, h0: 0, s0: 0, cp0: 0}}
      - {name: CO,   composition: {Ar: 1}, thermo: {model: constant-cp, h0: 0, s0: 0, cp0: 0}}
    reactions:
      - {equation: "2 HO2 => H2O2", type: wrf-ho2ho2-h2o,
         rx1: 1.5e-12, rx1-ea: -19.0, rx2: 1.7e-33, rx2-ea: -1000.0,
         rx3: 1.4e-21, rx3-ea: -2200.0, h2o: H2O}
      # Keff catalytic equation (mozart_mosaic_4bin S003)
      - {equation: "ISOP + OH => ISOP + OH", type: wrf-keff,
         A0: 2.50e-11, B0: -408.0, C0: 0.0, y1: 0.0104, y2: 0.0078, nume: NUME, den: DEN}
      - {equation: "OH + HO2 => H2O2", type: wrf-dransfield,
         beta: 0.933, k0: 2.85e-30, k0-b: -2.67, kinf: 3.13e-11, Tc: 363.0}
      - {equation: "H2O2 => 2 OH", type: wrf-photolysis,
         channels: [{name: Pj_no2, scale: 3.7}]}
      # WRF underscore species name (O1D_CB4) exercises the _parse_terms override
      - {equation: "O1D_CB4 + M => O1D_CB4 + M", type: three-body,
         rate-constant: {A: 3.3e-12, b: 0.0, Ea: 0.0},
         efficiencies: {M: 1.0}, default-efficiency: 0.0}
      # racm_soa_vbs k57: Troe + chemical activation (symbolic lowering exercised)
      - {equation: "CO + OH => HO2", type: wrf-chem-act,
         k0: 5.9e-33, n0: 1.4, kinf: 1.1e-12, ninf: -1.3, Fc: 0.6,
         kact: 1.5e-13, nact: -0.6, kinf_act: 2.9e9, ninf_act: -6.1}
    """
    path = tempname() * ".yaml"
    write(path, yaml)
    mech = load_mechanism(path; rate_type_handlers = wrf_chem_handlers())
    @test length(mech.reactions) == 6
    @test mech.reactions[1].kinetics isa WRF_Chem_Ho2Ho2H2O
    keff = mech.reactions[2].kinetics
    @test keff isa WRF_Chem_Keff
    @test keff.A0 ≈ 2.5e-11 * (1e-2)^3 * 6.02214076e23 rtol = 1e-12
    @test keff.y1 == 0.0104
    @test mech.reactions[3].kinetics isa WRF_Chem_Dransfield
    photo = mech.reactions[4].kinetics
    @test photo isa Photolysis && photo.channels == ["Pj_no2" => 3.7]
    chemact = mech.reactions[6].kinetics
    @test chemact isa WRF_Chem_ChemAct
    @test chemact.low.A ≈ 5.9e-33 * (1e-2)^6 * 6.02214076e23^2 rtol = 1e-12
    @test chemact.high.A ≈ 1.1e-12 * (1e-2)^3 * 6.02214076e23 rtol = 1e-12
    @test chemact.act.A ≈ 1.5e-13 * (1e-2)^3 * 6.02214076e23 rtol = 1e-12
    @test chemact.act_kinf.A == 2.9e9        # order-1: X^0 fold, unchanged
    @test chemact.act_kinf.b == 6.1          # (300/T)^-6.1 -> (T/300)^+6.1

    # species-referencing laws must LOWER and simulate (the Keff catalytic reaction
    # and the default-efficiency three-body O1D_CB4 quench both lower symbolically).
    NA = 6.02214076e23
    conc = x -> x * 1e6 / NA        # molec/cm³ → mol/m³
    u0 = Dict("HO2" => conc(1e8), "H2O2" => conc(1e8), "H2O" => conc(3.9e17),
              "M" => conc(2.46e19), "NUME" => conc(3e6), "DEN" => conc(7e6),
              "ISOP" => conc(1e10), "OH" => conc(1e6), "O1D_CB4" => conc(1e3),
              "CO" => conc(2.4e10))
    phase = ChemMechSim.ChemPhaseSystem(mech)
    sys = ChemMechSim.extract_system(phase)
    ps = ModelingToolkit.parameters(sys)
    Tparam = ps[findfirst(p -> String(ModelingToolkit.getname(p)) == "T", ps)]
    sol = ChemMechSim.simulate(phase, (0.0, 60.0); u0=u0, params=[Tparam => 298.0],
                               solver=Rodas5P(), reltol=1e-7, abstol=1e-3)
    @test SciMLBase.successful_retcode(sol)
end
