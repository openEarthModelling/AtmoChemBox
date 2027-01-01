module InterfaceSourceTests

using Test
using ChemMechSim: load_mechanism
using ModelingToolkit: setp
using SciMLBase: ODEProblem, remake
using ForwardDiff: Dual, partials

const SRC = joinpath(@__DIR__, "..", "src")
const GEOS = joinpath(SRC, "GEOS_Chem")
include(joinpath(SRC, "BoxCore.jl"))
include(joinpath(SRC, "Photolysis.jl"))
include(joinpath(GEOS, "GEOS_Chem_Gas.jl"))
include(joinpath(GEOS, "GEOS_Chem_Het.jl"))
include(joinpath(GEOS, "host.jl"))
include(joinpath(GEOS, "interfaces", "GEOS_Chem_Interfaces.jl"))
import .GEOS_Chem_Interfaces as GI
import .GEOS_Chem_Het as Legacy
using .GEOS_Chem_Het: so2mp_scenario, with_overrides

function compare_sources(run, reference, sc, active; depleted=false)
    box = run.box
    names, index = box.gas.names, box.gas.index
    state = Dict(sp.id => index[sp.name] for sp in reference.species)
    c = Dict(n => get(sc.educt_conc, n, 1e9) for n in names)
    c["O3"] = 1e12
    haskey(c, "MDL") && (c["MDL"] = 1e5)
    u0 = Dict(n => v / Legacy.ODE_X for (n, v) in c)
    rates = Ref{Vector{GI.RowRate}}()
    layer = GI.refresh_layer(run; scenario=sc, temperature=sc.T,
                             on_refresh=(t, snapshot) -> rates[] = snapshot)
    initial = layer.init(u0)
    symbols, held = first.(initial), last.(initial)
    params = Dict{Any,Float64}(BoxCore.initial_pairs(box, u0))
    params[box.Tparam] = sc.T
    real_problem = ODEProblem(box.sys, params, (0.0, 60.0))
    prob = remake(real_problem; p=symbols .=> Dual.(held, 0.0))
    assign! = setp(box.sys, symbols)

    live = real_problem.u0 .* [1.1 + i / length(names) for i in eachindex(names)]
    if depleted
        for n in names
            n in ("N2", "O2", "H2O") || (live[index[n]] = 0.0)
        end
    end
    du = Dual.(live, 0.0)
    concentrations = box.gas(live)
    for (i, row) in enumerate(run.rows)
        id = GI.source_id(row)
        @testset "$id" begin
            rx = reference.reactions[row.yaml_index]
            k = Legacy.geos_chem_het_k(rx.kinetics, sc, c)
            R = k / Legacy.ODE_X * prod((concentrations[state[j]] * Legacy.ODE_X)^p for (j, p) in rx.reactants)
            R > 0 && push!(active, id)
            expected = zeros(length(names))
            for (j, n) in rx.reactants
                expected[state[j]] -= n * R
            end
            for (j, n) in rx.products
                expected[state[j]] += n * R
            end

            # The RHS is linear in each velocity and volume coefficient. Its derivative
            # under a common multiplier isolates a row without subtracting the gas background.
            values = [Dual(v, x.field !== :area && x.row == i ? v : 0.0)
                      for (x, v) in zip(run.inputs, held)]
            assign!(prob, values)
            prob.f(du, live, prob.p, 30.0)
            change = partials.(du, 1)
            actual = box.gas(change)
            @test isempty(names[.!isapprox.(actual, expected; rtol=1e-10, atol=0)])

            d = GI.source_diagnostics(run, concentrations, 30.0, rates[]; source_id=id, temperature=sc.T)
            @test d.k_cgs ≈ k rtol=1e-10 atol=0
            @test d.R ≈ R rtol=1e-10 atol=0
            report = Dict(gas.species.name => x for (gas, x) in d.νR)
            @test all(isapprox.([get(report, n, 0.0) for n in names], expected; rtol=1e-10, atol=0))
            if !isnothing(row.bath)
                ν = row.rate_function in ("K_MT(1)", "K_MT(4)") ? 2 : 1
                @test d.external[Symbol(row.bath)] ≈ -ν * R rtol=1e-10 atol=0
            elseif row.rate_function in ("K_MT(1)", "K_MT(4)")
                @test report[row.state_educt] ≈ -2R rtol=1e-10 atol=0
            end
        end
    end
end

@testset "Assembled channel RHS, $name" for name in
        ("geoschem_fullchem_het_1480", "geoschem_fullchem_het_1480_unstripped",
         "geoschem_fullchem_het")
    path = BoxCore.find_mech_yaml(name)
    run = GI.load_box(path; backend=:interfaces)
    reference = load_mechanism(path; rate_type_handlers=het_box_handlers())
    sc = so2mp_scenario()
    active = Set{Symbol}()
    cases = (
        :mixed => sc,
        :stratosphere => with_overrides(sc; stratBox=true, natSurface=true, T=230.0),
        :acid => with_overrides(sc; SSC_is_Acid=true, SSC_is_Alk=true, phCloud=0.0),
        :night => with_overrides(sc; RELHUM=34.0, SUNCOS=-1.0, aLiq=0.0, aIce=0.0),
        :ice => with_overrides(sc; T=240.0, aLiq=0.0, RELHUM=35.0),
        :liquid => with_overrides(sc; aIce=0.0, RELHUM=50.0),
        :low => with_overrides(sc; educt_conc=Dict(k => 0.5 for k in keys(sc.educt_conc))),
        :depleted => sc,
    )
    @testset "$case" for (case, env) in cases
        compare_sources(run, reference, env, active; depleted=case === :depleted)
    end
    @test isempty(setdiff(GI.source_id.(run.rows), active))
    off = with_overrides(sc; xArea=zeros(14), xVol=zeros(14), xH2O=zeros(14), aClVol=0.0,
                         aClArea=0.0, CldFr=0.0, ClearFr=1.0, aLiq=0.0, aIce=0.0,
                         KaqHMS=0.0, KaqHMS2=0.0)
    rates = GI.snapshot(run.rows, off, Dict(sp.name => 1e12 for sp in reference.species))
    @test all(r -> iszero(r.k_si), rates)
end

end
