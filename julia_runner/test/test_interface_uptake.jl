module InterfaceUptakeTests

using Test
using ChemMechSim
const SRC = joinpath(@__DIR__, "..", "src")
const GEOS = joinpath(SRC, "GEOS_Chem")
include(joinpath(SRC, "BoxCore.jl"))
include(joinpath(SRC, "Photolysis.jl"))
include(joinpath(GEOS, "GEOS_Chem_Gas.jl"))
include(joinpath(GEOS, "GEOS_Chem_Het.jl"))
include(joinpath(GEOS, "host.jl"))
include(joinpath(GEOS, "interfaces", "GEOS_Chem_Interfaces.jl"))
import .GEOS_Chem_Interfaces as GI
import .GEOS_Chem_Het as RefHet
using .GEOS_Chem_Interfaces.GEOS_Chem_State: so2mp_scenario, with_overrides

function check_terms(path)
    rows = filter(r -> r.law isa GI.UptakeLaw, GI.inventory(path).rows)
    legacy = load_mechanism(path; rate_type_handlers=het_box_handlers())
    sc = so2mp_scenario()
    c = Dict(s.name=>1e9 for s in legacy.species)
    merge!(c, sc.educt_conc)
    active = Set{Tuple{Int,Int}}()
    for env in (sc, with_overrides(sc; stratBox=true, natSurface=true, T=230.0),
                with_overrides(sc; SSC_is_Acid=true, SSC_is_Alk=true, phCloud=0.0),
                with_overrides(sc; RELHUM=34.0, SUNCOS=-1.0, aLiq=0.0, aIce=0.0))
        cache = Dict{Symbol,Any}()
        areas = Dict{Symbol,Float64}()
        for row in rows
            ref = legacy.reactions[row.yaml_index].kinetics
            result = GI.coefficient(row.law, env, c, cache)
            @test result.k ≈ RefHet.geos_chem_het_k(ref, env, c) rtol=1e-10
            @test allunique(p -> p.id, result.parts)
            for p in result.parts
                p.kind == :cloud && continue
                @test p.area * p.velocity ≈ p.frequency rtol=1e-12
                @test get!(areas, GI.geometry(row.law, p), p.area) == p.area
            end
            for (i, term) in enumerate(ref.terms)
                expected = RefHet._gates_on(ref, env) ? RefHet._term_k(term, env, c, ref.mw) : 0.0
                k = sum(p.frequency for p in result.parts if p.term_id == i)
                @test k ≈ expected rtol=1e-10
                k > 0 && push!(active, (row.yaml_index, i))
            end
        end
    end
    @test length(active) == sum(r -> length(r.law.terms), rows)
    return Dict(r.yaml_index=>r.law for r in rows)
end

const STANDARD = "geoschem_fullchem_het_1480"
const RETAINED = STANDARD * "_unstripped"
const LAWS = Dict{String,Dict{Int,GI.UptakeLaw}}()
@testset "Per-term frequencies and shared areas, $name" for name in
        (STANDARD, RETAINED, "geoschem_fullchem_het")
    LAWS[name] = check_terms(BoxCore.find_mech_yaml(name))
end

function rate(j, sc, c=Dict{String,Float64}(); variant=STANDARD, cache=Dict{Symbol,Any}())
    return GI.coefficient(LAWS[variant][j], sc, c, cache)
end

function ars(sc, area, radius, gamma, mw)
    D = 9.45e17 * sqrt(sc.T * (3.472e-2 + inv(mw))) / sc.NUMDEN
    return area / (radius / D + 2.749064e-4 * sqrt(mw / sc.T) / gamma)
end

@testset "G1 R783 and R827 use the original bins and molecular weights" begin
    sc = with_overrides(so2mp_scenario(); xArea=1e-7 .* (1:14), xRadi=1e-5 .* (1:14))
    for (row, bins, gamma, mw) in ((803, 1:12, sc.gamma_HO2, 33.01), (849, (8, 13), 0.1, 127.91))
        result = rate(row, sc)
        @test length(result.parts) == length(bins)
        @test result.k ≈ sum(ars(sc, sc.xArea[i], sc.xRadi[i], gamma, mw) for i in bins) rtol=1e-12
    end
    day = with_overrides(sc; RELHUM=35.0)
    @test iszero(rate(880, with_overrides(day; RELHUM=prevfloat(35.0))).k)
    @test only(rate(880, day).parts).gamma == 4.4e-3
    @test only(rate(880, with_overrides(day; SUNCOS=0.0)).parts).gamma == 8e-6
end

@testset "G1b effective velocities and the zero-volume limit" begin
    sc = with_overrides(so2mp_scenario(); H_PLUS=1e-3)
    for (j, mw, scale) in ((882, 106.14, 1.0), (892, 102.1, 1/30))
        p = only(rate(j, sc).parts)
        r = sc.xRadi[8]
        speed = sqrt(2.117e8 * sc.T / mw)
        k = sc.H_PLUS * (0.036 + 2e-4 * (sc.NO3_molal + sc.SO4_molal)) + 7.3e-4 * sc.HSO4_molal
        gamma = scale / (r * speed / 0.4 + 10 + 3speed / (4 * 0.08206 * sc.T * r * 1.7e7 * k))
        @test p.parameterization == :EpoxUptkGamma_Ars_L1k
        @test p.gamma ≈ gamma rtol=1e-12
        @test p.frequency ≈ ars(sc, sc.xArea[8], r, gamma, mw) rtol=1e-12
    end
    dry = with_overrides(sc; xArea=zeros(14), xVol=zeros(14), aClVol=0.0, aClArea=0.0,
                         aIce=0.0, aLiq=0.0)
    @test all(j -> iszero(rate(j, dry).k), keys(LAWS[STANDARD]))
    @test last(rate(845, sc).parts).parameterization == :Gamma_O3_Br_Ars_L1k
end

@testset "G2 complementary pathways split one capture per geometry" begin
    sc = so2mp_scenario()
    c = Dict("N2O5"=>1e8, "NIT"=>1e9, "NITs"=>2e8, "SALACL"=>3e7, "SALCCL"=>4e8)
    cache = Dict{Symbol,Any}()
    hydrolysis = rate(808, sc, c; cache)
    for (id, j, scale, water, chloride) in
        ((:SNA_ORG, 811, 0.25, sc.xH2O[8] + sc.xH2O[10], c["SALACL"]),
         (:SSC, 812, 1.0, sc.xH2O[12], c["SALCCL"]))
        h = only(p for p in hydrolysis.parts if p.id === id)
        cl = only(rate(j, sc, c; cache).parts)
        y = inv(1 + water * 6.022140857e23 / (18 * 450 * chloride))
        @test 0 < cl.branch ≈ scale * y < 1
        @test h.branch + cl.branch ≈ 1
        volume = id == :SSC ? sc.xVol[12] : sc.aClVol + sc.xVol[10]
        radius = 3 * volume * sc.ClearFr / (h.area * 0.01)
        capture = ars(sc, h.area * 0.01, radius, h.gamma, 108.02)
        @test h.frequency + cl.frequency ≈ capture rtol=1e-12
        @test iszero(rate(j, with_overrides(sc; stratBox=true), c).k)
    end
    @test iszero(rate(809, sc, c).k)
    sla = first(rate(809, with_overrides(sc; stratBox=true), c).parts)
    @test sla.frequency == sc.xArea[13] * sc.KHETI_SLA[2]
    limited = rate(808, with_overrides(sc; educt_conc=Dict("H2O"=>1.0)), Dict("N2O5"=>1e15))
    @test count(p -> p.frequency > 1e-12, limited.parts) > 1
    @test limited.k ≈ 1e-12 rtol=1e-12
end

@testset "G3 area fractions, pH, educt ownership, tails and limit order" begin
    sc = so2mp_scenario()
    acid = last(rate(838, sc).parts)
    @test acid.area ≈ sc.aClArea * 100 * sc.ClearFr * sc.f_Acid_SSA
    @test acid.branch + last(rate(840, sc).parts).branch ≈ 1
    @test iszero(last(rate(838, with_overrides(sc; SSA_is_Acid=false)).parts).frequency)
    @test last(rate(824, with_overrides(sc; phSSA1=prevfloat(2.0))).parts).frequency > 0
    @test iszero(last(rate(824, with_overrides(sc; phSSA1=2.0)).parts).frequency)
    for x in (0.0, prevfloat(1.0), 1.0, 1e8)
        c = Dict("N2O5"=>0.0, "SALACL"=>x, "NIT"=>1e8)
        bath = with_overrides(sc; educt_conc=Dict("SALACL"=>x))
        k1 = rate(811, bath, c).k
        k2 = rate(811, sc, c; variant=RETAINED).k
        @test k1 ≈ k2 * x
        @test (x < 1.0 ? iszero(k2) : k2 > 0)
    end
    for (j, tail) in ((834, sc.HSO3m), (835, sc.SO3mm))
        c = Dict("HOCl"=>1e14, "SO2"=>1.0)
        r = rate(j, sc, c)
        @test only(r.parts).frequency > 1e-11
        @test r.k ≈ 1e-11 * tail rtol=1e-12
    end
end

@testset "G4 RH threshold and educt-limiting order" begin
    sc = with_overrides(so2mp_scenario(); RELHUM=50.0)
    dry = with_overrides(sc; RELHUM=prevfloat(50.0))
    for (j, educt) in ((906, "H2O2"), (907, "O3"), (909, "NO2"), (910, "CH2O"))
        c = Dict("SO2"=>1e10, educt=>0.5)
        r = rate(j, sc, c)
        @test r.k > 0
        @test r.k * c["SO2"] ≈ sum(p.frequency for p in r.parts)
        @test iszero(rate(j, dry, c).k)
        @test iszero(rate(j, sc, Dict("SO2"=>0.5, educt=>1e10)).k)
    end
    @test rate(908, sc).k > 0
    @test iszero(rate(908, dry).k)
end

end
