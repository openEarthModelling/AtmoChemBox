module InterfaceVolumeTests

using Test
include(joinpath(@__DIR__, "..", "src", "BoxCore.jl"))
include(joinpath(@__DIR__, "..", "src", "Photolysis.jl"))
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "GEOS_Chem_Gas.jl"))
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "interfaces", "GEOS_Chem_Interfaces.jl"))
import .GEOS_Chem_Interfaces as GI

const MARINE = GI.HetScenario(T=288.0, NUMDEN=2.46e19, P_atm=1.0, LWC=3e-7, CldFr=0.2,
    phCloud=4.0, MnII=1e-7, FeIII=2e-7, KaqHMS=3e-7, KaqHMS2=1.08e-21,
    educt_conc=Dict("SALAAL"=>4e8, "SALCAL"=>1e9),
    xArea=[zeros(10); 1e-8; 3e-8; 0.0; 0.0], xRadi=[zeros(10); 1e-5; 2e-5; 0.0; 0.0])
const GAS = Dict("SO2"=>8e9, "O3"=>1e12, "HCl"=>2.5e9, "HNO3"=>5e9, "CH2O"=>1e9, "MDL"=>2e7,
                 "SALAAL"=>4e8, "SALCAL"=>1e9)

# CGS results from compiling fullchem_SulfurAqChem and AQCHEM_SO2 (both releases)
# and Cloud_CH2O_MDL (14.8.0) from origin_mechanisms, using double precision.
const REFERENCES = (
    (sc=MARINE, c=GAS,
     mt=(2.005054129083278e-26, 1.713895181519871e-14, 7.683561509134713e-14,
         2.280987242428448e-26, 1.973433408195536e-14, 7.622569097845148e-14),
     cld=(5.315918389647300e-15, 1.648353581045984e-19, 3.304694647607508e-7,
          1.219879878604637e-18, 1.339460864657215e-8, 3.884144907208248e-22),
     mdl=1.541641342962167e-6),
    (sc=GI.with_overrides(MARINE; T=265.0, NUMDEN=1.9e19, P_atm=0.7, LWC=1e-6, CldFr=0.8,
                           phCloud=6.0, MnII=1e-5, FeIII=2e-5),
     c=merge(GAS, Dict("SO2"=>1e10, "HCl"=>1e9, "HNO3"=>3e9, "MDL"=>0.0)),
     mt=(1.947637376596351e-26, 1.659973844350748e-14, 7.739661697738437e-14,
         2.241051715010296e-26, 1.928530660993972e-14, 7.938121383092777e-14),
     cld=(8.973954420935314e-15, 1.439265468075445e-14, 1.269628578282859,
          8.737527737054215e-14, 1.827115267220789e-7, 7.909793770461539e-22),
     mdl=1.723057494141532e-5))

const X = 6.02214076e17

function rates_by_function(rows, sc, c)
    return Dict(row.rate_function => rate for (row, rate) in zip(rows, GI.snapshot(rows, sc, c)))
end

@testset "G5/G6 $name" for name in ("geoschem_fullchem_het_1480", "geoschem_fullchem_het_1480_unstripped",
                                   "geoschem_fullchem_het")
    inventory = GI.inventory(BoxCore.find_mech_yaml(name))
    rows = filter(r -> r.batch in (:G5, :G6), inventory.rows)
    dynamic = endswith(name, "_unstripped")
    has_mdl = occursin("1480", name)
    @test length(rows) == (has_mdl ? 15 : 12)
    @testset "Fortran reference" for ref in REFERENCES
        rates = rates_by_function(rows, ref.sc, ref.c)
        for i in 1:6
            mt, cld = rates["K_MT($i)"], rates["K_CLD($i)"]
            part = only(mt.parts)
            @test part.id == (i <= 3 ? :SSA : :SSC)
            @test part.area ≈ (i <= 3 ? 1e-6 : 3e-6)
            @test part.area * part.velocity ≈ part.frequency rtol=1e-12
            reservoir = i <= 3 ? 4e8 : 1e9
            expected = ref.mt[i] * (dynamic ? 1.0 : reservoir)
            @test mt.k_cgs ≈ expected rtol=1e-12
            @test mt.k_si ≈ expected * X^(dynamic + (i in (1, 4))) rtol=1e-12
            @test part.frequency ≈ ref.mt[i] * reservoir * (i in (1, 4) ? 1e12 : 1.0) rtol=1e-12
            @test cld.k_cgs ≈ ref.cld[i] rtol=1e-12
            @test cld.k_si ≈ ref.cld[i] * X^((2, 2, 1, 2, 1, 3)[i] - 1) rtol=1e-12
            @test isempty(cld.parts)
        end
        if has_mdl
            @test rates["K_MDL"].k_si ≈ ref.mdl rtol=1e-12
            @test rates["HMSDecomp"].k_si == 3e-7
            @test rates["HMSOxidation"].k_si ≈ 1.08e-21 * X^2 rtol=1e-12
        end
    end

    @testset "alkalinity owner, lifetime floors and ozone compensation" begin
        function transfer(i; alk=4e8, o3=1e12, hcl=2.5e9, area=1e-8)
            sc = GI.with_overrides(MARINE; xArea=fill(area, 14),
                educt_conc=Dict("SALAAL"=>(dynamic ? 0.0 : alk)))
            c = Dict("SALAAL"=>(dynamic ? alk : 0.0), "SO2"=>8e9, "O3"=>o3, "HCl"=>hcl)
            return rates_by_function(rows, sc, c)["K_MT($i)"]
        end
        @test transfer(1; o3=1e10).k_cgs == 0
        @test transfer(1; o3=nextfloat(1e10)).k_cgs > 0
        @test transfer(1; o3=2e12).k_cgs * 2 ≈ transfer(1).k_cgs rtol=1e-12
        @test transfer(2; o3=0.0).k_cgs == transfer(2).k_cgs > 0
        @test transfer(2; area=0.0).k_cgs == 0
        @test only(transfer(2; alk=0.1).parts).frequency == 0
        @test only(transfer(2; alk=0.5).parts).frequency > 0
        @test transfer(2; alk=0.5).k_cgs == 0
        @test transfer(2; alk=1.0).k_cgs ≈ 1e3 / 2.5e9 rtol=1e-12
        @test transfer(2; area=5.0, hcl=1.0).k_cgs ≈ 1e3 / (dynamic ? 4e8 : 1.0) rtol=1e-12
        @test transfer(2; hcl=0.0).k_cgs == transfer(2).k_cgs
    end

    @testset "SET_SO2 gates, independent aerosol HMS" begin
        for (sc, c) in ((GI.with_overrides(MARINE; CldFr=1e-4), GAS),
                        (GI.with_overrides(MARINE; LWC=1e-20), GAS),
                        (GI.with_overrides(MARINE; phCloud=0.0), GAS),
                        (GI.with_overrides(MARINE; T=258.0), GAS),
                        (MARINE, merge(GAS, Dict("SO2"=>0.0))))
            rates = rates_by_function(rows, sc, c)
            @test all(i -> rates["K_CLD($i)"].k_cgs == 0, 1:6)
            if has_mdl
                @test rates["K_MDL"].k_cgs == 0
                @test rates["HMSDecomp"].k_cgs == 3e-7
                @test rates["HMSOxidation"].k_cgs == 1.08e-21
            end
        end
        changed = rates_by_function(rows, MARINE, merge(GAS, Dict("SO2"=>1.6e10, "MDL"=>1e12)))
        @test changed["K_CLD(6)"].k_cgs * 2 ≈ first(REFERENCES).cld[6] rtol=1e-12
        if has_mdl
            @test changed["K_MDL"].k_cgs == 0
            @test changed["HMSOxidation"].k_cgs == 1.08e-21
        end
    end
end

end
