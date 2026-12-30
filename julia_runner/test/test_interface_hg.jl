include(joinpath(@__DIR__, "..", "src", "BoxCore.jl"))
include(joinpath(@__DIR__, "..", "src", "Photolysis.jl"))
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "GEOS_Chem_Gas.jl"))
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "interfaces", "GEOS_Chem_Interfaces.jl"))

module HgInterfaceTests

using Test, YAML
import ..BoxCore
import ..GEOS_Chem_Interfaces as GI

const ORIGIN = abspath(@__DIR__, "..", "..", "origin_mechanisms", "geoschem_14.8.0")
const HG = BoxCore.find_mech_yaml("geoschem_hg")

function capture(met)
    f = clamp(met.CldFr, 0.0, 1.0)
    met.stratBox && met.T < 258 && f < 1e-3 && return 0.0
    (f < 1e-4 || met.aLiq + met.aIce <= 0) && return 0.0
    # In ice-only clouds SafeDiv returns a lifetime of 10³⁰ s.
    (met.aLiq == 0 || met.rLiq < 1e-30) && return 1e-30
    diffusion = 9.45e17 * sqrt(met.T * (0.03472 + 1 / 200.59)) / met.NUMDEN
    resistance = met.rLiq / diffusion + 2.749064e-4 * sqrt(200.59 / met.T) / 0.1
    return f / (3600 * (1 - f) + resistance / met.aLiq)
end

function fortran_rates(cases, fraction)
    mktempdir() do work
        driver = joinpath(@__DIR__, "hg_reference.F90")
        exe = joinpath(work, "hg")
        run(Cmd(`gfortran -O2 -ffree-line-length-none -I$ORIGIN $driver -o $exe`; dir=work))
        input = joinpath(work, "cases.txt")
        open(input, "w") do io
            for m in cases
                println(io, join((m.T, m.NUMDEN, !m.stratBox, m.CldFr, m.aLiq, m.rLiq, m.aIce,
                                  fraction, 0.1, sqrt(200.59)), ' '))
            end
        end
        return [parse.(Float64, split(line)) for line in readlines(pipeline(`$exe`; stdin=input))]
    end
end

@testset "Hg 14.8.0 cloud uptake" begin
    (; rows, mech) = GI.inventory(HG)
    @test (length(mech.species), length(mech.reactions), length(rows)) == (43, 94, 35)
    eqn = read(joinpath(ORIGIN, "Hg", "Hg.eqn"), String)
    calls = collect(eachmatch(r"(?m)^(\w+)\s*=\s*(Hg2ORGP|Hg2ClP)\s*:\s*(Het_HgIIP_\w+)\(", eqn))
    @test length(calls) == length(rows)
    @test [(r.equation, r.rate_function) for r in rows] ==
          [("$(m[1]) => $(m[2])", m[3]) for m in calls]
    organic = [m[2] == "Hg2ORGP" for m in calls]
    @test (count(organic), count(!, organic)) == (18, 17)
    @test [m[2] for m in calls if m[1] == "HgCl2"] == ["Hg2ORGP"]

    cases = [GI.HetScenario(; T, CldFr, stratBox=true)
             for T in (257.99, 258.0), CldFr in (9.99e-5, 1e-4, 9.99e-4, 1e-3)]
    cases = vcat(vec(cases), [
        GI.HetScenario(T=250, CldFr=1e-4),
        GI.HetScenario(CldFr=-0.1), GI.HetScenario(CldFr=1.1),
        GI.HetScenario(CldFr=1.0, NUMDEN=1.2e19, rLiq=6e-4),
        GI.HetScenario(aLiq=0, aIce=0), GI.HetScenario(aLiq=0, aIce=1e-5),
        GI.HetScenario(aLiq=1e-5, aIce=0), GI.HetScenario(rLiq=0), GI.HetScenario()
    ])
    for met in cases, f in (0.0, 0.375, 1.0)
        sc = GI.HgScenario(met; fracOrgAer=f)
        for (result, org) in zip(GI.snapshot(rows, sc, Dict{String,Float64}()), organic)
            part = only(result.parts)
            @test part.kind == :cloud && part.frequency == result.k_si == result.k_cgs
            @test part.gamma == 0.1 && part.branch == (org ? f : 1-f)
            @test result.k_si ≈ capture(met) * part.branch rtol=1e-12 atol=0
        end
    end
    @test_throws ArgumentError GI.HgScenario(fracOrgAer=1.01)
    @test_throws ArgumentError GI.HgScenario(fracOrgAer=0.5, aLiq=-1e-4)
    @test_throws ArgumentError GI.HgScenario(fracOrgAer=0.5, NUMDEN=NaN)
    row = YAML.load_file(HG)["reactions"][first(rows).yaml_index]
    for (key, value) in (("gamma", 1.01), ("mw", Inf), ("function", "unknown"),
                         ("mw-species", "HgCl2"), ("product", "inorganic"), ("unused", 0))
        bad = deepcopy(row)
        bad["het-params"][key] = value
        @test_throws ArgumentError GI.parse_hg(bad)
    end

    if "--fortran" in ARGS
        @testset "Compiled CloudHet_Hg and the swapped 14.8.0 wrappers" begin
            f = 0.375
            reference = fortran_rates(cases, f)
            @test length(reference) == length(cases)
            for (met, (k, korg, kinorg)) in zip(cases, reference)
                for wrapper in (false, true)
                    sc = GI.HgScenario(met; fracOrgAer=f, kpp_wrapper=wrapper)
                    for (result, org) in zip(GI.snapshot(rows, sc, Dict{String,Float64}()), organic)
                        expected = wrapper ? (org ? korg : kinorg) : k * (org ? f : 1-f)
                        @test result.k_si ≈ expected rtol=1e-12 atol=0
                        @test ismissing(only(result.parts).gamma) == wrapper
                    end
                end
            end
            k, korg, kinorg = last(reference)
            @info "Hg 14.8.0 loss frequency [s⁻¹]" CldFr=last(cases).CldFr direct=k wrappers=korg+kinorg
            @test korg + kinorg > k > 0
        end
    end

    if "--box" in ARGS
        @testset "Held cloud fractions, live Hg and conserved total" begin
            run = GI.load_box(HG; backend=:interfaces)
            @test isempty(run.box.hets) && length(run.model.replaced) == 35
            xinit = Dict(String(m[1]) => 1e-9 * i for (i, m) in enumerate(calls[organic]))
            xinit["N2"] = 0.79
            u0, dropped = BoxCore.build_u0(run.box, xinit, GI.C_AIR)
            @test isempty(dropped)
            met = GI.HetScenario()
            fractions = (0.375, 0.75)
            times = Float64[]
            function scenario(t)
                push!(times, t)
                return GI.HgScenario(met; fracOrgAer=t < 60 ? fractions[1] : fractions[2])
            end
            layer = GI.refresh_layer(run; scenario, temperature=met.T)
            sol = BoxCore.solve_run(run.box; u0, days=1/48, temperature=met.T,
                solver_name="tsit5", mode="frozen", j_scale=0.0, het_layer=layer,
                jtable=(ptimes=[], pvals=[], pchans=[], pcol=Dict()))
            @test times == collect(0.0:60.0:1800.0)
            final(name) = sol.u[end, findfirst(==(name), sol.names)]
            k = capture(met)
            org, inorg = 0.0, 0.0
            for m in calls[organic]
                gas = m[1]
                c = u0[gas]
                for (dt, f) in zip((60.0, 1740.0), fractions)
                    paired = gas != "HgCl2"
                    loss = -c * expm1(-dt * k * (paired ? 1.0 : f))
                    org += (paired ? f : 1.0) * loss
                    inorg += (paired ? 1-f : 0.0) * loss
                    c -= loss
                end
                @test final(gas) ≈ c rtol=1e-10
            end
            @test final("Hg2ORGP") ≈ org rtol=1e-10
            @test final("Hg2ClP") ≈ inorg rtol=1e-10
            hg = startswith.(sol.names, "Hg")
            @test sum(sol.u[1,hg]) ≈ sum(sol.u[end,hg]) rtol=1e-12
        end
    end
end

end
