# MCM isoprene TUV-x hosting — Task 2 wiring tests: the TunnelingArrhenius rate
# handler (WRF_Chem), the loader census over mechanisms/mcm_isoprene_tuvx.yaml
# (Task-1 output, 308 zenith rows hosted on the WRF TUV-x table), diurnal-table
# channel coverage, the sigmoid pair, and the species-crosswalk sync rows the box
# driver's startup check enforces.
#
#   srun -c 4 --mem=8G julia --threads 4 \
#     --project=/home/zhangfan/Project/20260529_ChemSim/ChemMechSim.jl \
#     julia_runner/test_mcm_tuvx_rates.jl

using Test
using ChemMechSim

include(joinpath(@__DIR__, "..", "src", "Photolysis.jl"))
include(joinpath(@__DIR__, "..", "src", "WRF_Chem", "WRF_Chem.jl"))
using .WRF_Chem

@testset "TunnelingArrhenius: MCM 1580 CISOPAO2 => C5HPALD1 + HO2 pinned" begin
    # MCM: 8.14E9*EXP(-8591./TEMP)*EXP(1.00E8/TEMP**(3.))*0.5 → A=4.07e9, b=0,
    # Ea=8591 K, C=1e8 K³. Order-1 A crosses CGS→SI unchanged (X⁰ fold).
    kin = TunnelingArrhenius(4.07e9, 0.0, 8591.0, 1.0e8)
    expected = 4.07e9 * 298.0^0.0 * exp(-8591.0 / 298.0) * exp(1.0e8 / 298.0^3)
    @test wrf_chem_k(kin, 298.0) ≈ expected rtol = 1e-12
    # Hand anchor (the task brief's "≈5.44e-2" is 1.2% off its own A/Ea/C —
    # the formula-exact value is 5.376279e-2 s⁻¹).
    @test wrf_chem_k(kin, 298.0) ≈ 5.376279e-2 rtol = 1e-3
    @test needs_T(kin) == true
    spec = ChemMechSim.paramspec(kin)
    @test length(spec) == 4 && spec[1][1] == :A && spec[1][2] isa ChemMechSim.AFactor
    @test ChemMechSim.body(kin)(4.07e9, 0.0, 8591.0, 1.0e8, 298.0) ≈ expected rtol = 1e-12
    # T=250 K: the tunneling factor exp(C/T³) grows 2500× vs 298 K — the law must
    # track the full body, not a plain Arrhenius.
    @test wrf_chem_k(kin, 250.0) ≈ 4.07e9 * exp(-8591.0 / 250.0) * exp(1.0e8 / 250.0^3) rtol = 1e-12
end

const MCM_YAML = joinpath(@__DIR__, "..", "..", "mechanisms", "mcm_v3.3.1", "mcm_isoprene_tuvx.yaml")
isfile(MCM_YAML) || error("missing $MCM_YAML — regenerate: python scripts/mcm_tuvx_photolysis.py")
const MECH = load_mechanism(MCM_YAML; rate_type_handlers = wrf_chem_handlers())

@testset "mcm_isoprene_tuvx loads through wrf_chem_handlers (census)" begin
    nsp, nrx = length(MECH.species), length(MECH.reactions)
    println("mcm_isoprene_tuvx post-parse census: $nsp species, $nrx reactions")
    @test nsp == 615
    # load_mechanism SKIPS unknown rate types with a warning, so the full 1981
    # IS the zero-failure assertion: all 6 tunneling rows parsed into real laws.
    @test nrx == 1981
    photo = [rx.kinetics for rx in MECH.reactions if rx.kinetics isa Photolysis]
    tun   = [rx.kinetics for rx in MECH.reactions if rx.kinetics isa TunnelingArrhenius]
    sigs  = [rx.kinetics for rx in MECH.reactions if rx.kinetics isa SigmoidBranching]
    tb  = count(rx -> rx.kinetics isa ChemMechSim.ThirdBodyArrhenius, MECH.reactions)
    fo  = count(rx -> rx.kinetics isa ChemMechSim.AbstractFalloff, MECH.reactions)
    arr = count(rx -> rx.kinetics isa ChemMechSim.ElementaryArrhenius, MECH.reactions)
    @test length(photo) == 308
    @test length(tun) == 6
    @test length(sigs) == 2
    @test tb == 321
    @test fo == 111
    @test arr == 1233
    @test 308 + 6 + 2 + tb + fo + arr == nrx   # census closes: no strays

    # crosswalk sync (the wrf_box.jl startup check, mcm rows only): every
    # species_crosswalk.csv row naming this mech must resolve to a real species.
    names = Set(String(sp.name) for sp in MECH.species)
    n_xw = 0
    for (i, ln) in enumerate(eachline(joinpath(@__DIR__, "..", "data", "species_crosswalk.csv")))
        (i == 1 || isempty(strip(ln))) && continue    # header / blank
        concept, m, sp = String.(strip.(split(ln, ",")))
        if m == "mcm_isoprene_tuvx"
            n_xw += 1
            @test sp in names
        end
    end
    println("crosswalk: $n_xw mcm_isoprene_tuvx rows, all resolve")
    @test n_xw == 15

    # the 6 tunneling rows are the MCM unimolecular H-shifts (order 1)
    @test all(kin -> kin.A > 0, tun)
    @test all(kin -> kin.Ea > 0 && kin.C > 0, tun)
end

@testset "every Photolysis channel exists in the diurnal TUV-x table" begin
    plines = filter(!isempty, readlines(joinpath(@__DIR__, "..", "data", "photolysis_j_diurnal.csv")))
    header = String.(strip.(split(replace(first(plines), "t_s," => ""), ",")))
    pchans = Set(header)
    println("diurnal table: ", length(pchans), " channels")
    missing_ch = String[]
    for rx in MECH.reactions
        rx.kinetics isa Photolysis || continue
        for (ch, _) in rx.kinetics.channels
            ch in pchans || push!(missing_ch, ch)
        end
    end
    isempty(missing_ch) || println("missing channels: ", join(unique(missing_ch), ", "))
    @test isempty(missing_ch)
end

@testset "sigmoid-branching pair parses (MCM CH3O2 + HO2 channels)" begin
    # MCM 3.8E-13*EXP(780/T)·σ pair: the σ channel (=> HCHO) carries A=+3.8e-13;
    # the (1−σ) channel (=> CH3OOH, duplicate of its plain-arrhenius partner row)
    # carries A=−3.8e-13 BY CONSTRUCTION — the +3.8e-13·exp(780/T) part of
    # (1−σ) lives in that partner. So one k(298) is positive and the other is its
    # exact negation (the brief's "k(298) > 0" holds for the pair sum, not each row).
    sigs = [rx.kinetics for rx in MECH.reactions if rx.kinetics isa SigmoidBranching]
    @test length(sigs) == 2
    T = 298.0
    NA = 6.02214076e23
    k_file = 3.8e-13 * exp(780.0 / T) / (1 + 498.0 * exp(-1160.0 / T))   # CGS order-2
    for kin in sigs
        @test isfinite(wrf_chem_k(kin, T)) && !iszero(wrf_chem_k(kin, T))
        @test wrf_chem_k(kin, T) ≈ (kin.A > 0 ? 1 : -1) * k_file * NA / 1e6 rtol = 1e-10
    end
    @test count(kin -> wrf_chem_k(kin, T) > 0, sigs) == 1
    @test count(kin -> wrf_chem_k(kin, T) < 0, sigs) == 1
end
