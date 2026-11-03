# julia_runner/test/test_statechain.jl — the Gap-3 statechain SEAM: the
# scenario arity ((t, c) -> HetScenario beside the constant and t -> sc
# forms, normalized by scenario_applier), the HetScenario QL/chain_conc
# fields the SET_SO2 state-derivation chain will consume, and the
# geos_het_c_species extension (SO4/SO4s/HMS/HCl/HNO3/HCOOH/ACTA — the
# chain's box-constant tracer reads).  The chain itself lands in later
# tasks; this pins only the seam, so the constant and 1-arg scenario
# forms must behave exactly as before.
#
# Run (Slurm):
#   srun -c 2 --mem=8G julia \
#        --project=/home/zhangfan/Project/20260529_ChemSim/ChemMechSim.jl \
#        julia_runner/test/test_statechain.jl

include(joinpath(@__DIR__, "..", "src", "GeosRates.jl"))
using .GeosRates
include(joinpath(@__DIR__, "..", "src", "GeosHetRates.jl"))
using .GeosHetRates
using ChemMechSim
using Test
using .GeosHetRates: scenario_applier   # the seam under test (module-internal)

@testset "statechain seam" begin
    # arity dispatch: constant, t->sc, (t,c)->sc
    sc = HetScenario()
    f0 = scenario_applier(sc)
    @test f0(1.0, Dict("SO2"=>1.0)) === sc
    f1 = scenario_applier(t -> sc)
    @test f1(1.0, Dict("SO2"=>1.0)) === sc
    seen = Ref(0.0)
    f2 = scenario_applier((t, c) -> (seen[] = c["SO2"]; sc))
    @test f2(2.0, Dict("SO2"=>7.0)) === sc && seen[] == 7.0
    # c-species extension
    hets = []  # geos_het_c_species base list already carries O3/NIT/SALACL/NITs/SALCCL
    names = geos_het_c_species(hets)
    for nm in ("SO4","SO4s","HMS","HCl","HNO3","HCOOH","ACTA")
        @test nm in names
    end
    @test "SALCCL" in names  # still there from the base list
end
