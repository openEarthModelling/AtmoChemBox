using Test
include("run_interface_trajectory.jl")
@show Base.active_project() pathof(ChemMechSim) pkgversion(ChemMechSim)

function seasalt_run(volume)
    path = find_mech_yaml("geoschem_fullchem_het_1480")
    full = BACKEND === :legacy ? load_mechanism(path; rate_type_handlers=het_box_handlers()) :
           GEOS_Chem_Interfaces.inventory(path).mech
    names = (DEPLETE_RESERVOIRS..., "H2O", "HBr", "HCl", "SO2", "SO4", "O3")
    species = reverse(filter(sp -> sp.name in names, full.species))
    row = first(full.reactions)
    mech = Mechanism(; species, reactions=[row])
    if BACKEND === :legacy
        box = BoxCore.lower_box(mech; photo_type=Photolysis, het_type=GEOS_Chem_KMT, volume)
        return (; box)
    end
    return GEOS_Chem_Interfaces._lower(mech, [row.kinetics]; volume)
end

function depletion(volume, vector_tol)
    run = seasalt_run(volume)
    box = run.box
    xinit = Dict("SO2" => 2e-7, "O3" => 1e-6, "SALAAL" => 1e-6)
    u0, dropped = build_u0(box, xinit, 1.0)
    @test isempty(dropped)
    @test u0["SO2"] == xinit["SO2"]
    @test box.gas.volume == volume && !box.gas.normalized
    @test_throws ArgumentError BoxCore.initial_pairs(box, merge(u0, Dict("O3" => -1.0)))
    @testset "sub-ULP reservoir withdrawals" begin
        raw = [0.490736 * box.gas.scale]
        residual = zeros(1)
        increment = eps(only(raw)) / 4 / box.gas.scale
        expected = only(raw) - 5760 * increment * box.gas.scale
        for _ in 1:5760
            BoxCore.withdraw!(box.gas, raw, 1, increment, residual)
        end
        @test abs(only(raw) - expected) <= eps(expected)
        BoxCore.withdraw!(box.gas, raw, 1, 1.0, residual)
        @test only(raw) == only(residual) == 0.0
    end
    X = State.ODE_X
    seen = Dict{Float64,Vector{Float64}}()
    function scenario(t, c)
        push!(get!(seen, t, Float64[]), c["SALAAL"])
        return State.HetScenario(T=298.0, NUMDEN=2.46e19, RELHUM=55.0,
            xArea=[i == 11 ? 1e-6 : 0.0 for i in 1:14], xRadi=fill(1e-5, 14),
            educt_conc=Dict("SALAAL" => c["SALAAL"]))
    end
    layer = if BACKEND === :legacy
        base = geos_chem_het_layer(box; scenario)
        first(legacy_depletion(box, base, scenario, box.gas.index))
    else
        GEOS_Chem_Interfaces.refresh_layer(run; scenario, temperature=298.0, deplete=true)
    end
    track = track_flux(run, (; u0, layer, scenario, positive_guard=nothing))
    original = track.layer.cb
    scale = isdefined(ChemMechSim, :state_layout) ? volume : 1.0
    if isdefined(ChemMechSim, :state_layout)
        layout = ChemMechSim.state_layout(box.sys)
        @test layout.volume == layout.reference_volume == volume
        for s in layout.slots
            @test s.unit == :mol && box.gas.index[s.species] == s.index
        end
    end
    abstol = vector_tol ? collect(1:length(u0)) .* 1e-19 : 1e-19
    checked = Ref(false)
    function observe!(integ)
        if !checked[]
            @test integ.opts.abstol ≈ abstol .* scale
            for (name, idx) in box.gas.index
                @test integ.uprev[idx] ≈ u0[name] * scale rtol=1e-12
            end
            checked[] = true
        end
        original.affect!(integ)
    end
    cb = DiscreteCallback(original.condition, observe!; save_positions=(false, false))
    jt = (; ptimes=[0.0], pvals=[Float64[]], pchans=String[], pcol=Dict())
    r = solve_run(box; u0, days=60/86400, temperature=298.0, solver_name="tsit5",
                  mode="frozen", j_scale=1.0, jtable=jt, het_layer=(; track.layer..., cb),
                  positive_species=["SALAAL"], reltol=1e-10, abstol, saveat=60.0)
    @test checked[]
    @test r.t == [0.0, 60.0]
    csv = split(sprint(write_csv, r), '\n')
    header = split(csv[1], ',')
    @test parse(Float64, split(csv[2], ',')[findfirst(==("SO2"), header)]) == xinit["SO2"]
    @test Set(r.names) == Set(keys(u0))
    @test length(seen[0.0]) >= 2
    @test all(c -> isapprox(c, xinit["SALAAL"] * X; rtol=1e-12), seen[0.0])
    diffusion = (9.45e17 / 2.46e19) * sqrt(298.0) * sqrt(3.472e-2 + 1 / 64.04)
    k = 1e-6 / (1e-5 / diffusion + 2.749064e-4 * sqrt(64.04) / (0.11 * sqrt(298.0)))
    withdrawal = 2 * 60 * k * xinit["SO2"]
    @test length(seen[60.0]) >= 2
    @test all(c -> isapprox(c, (xinit["SALAAL"] - withdrawal) * X; rtol=1e-12), seen[60.0])
    @test track.withdrawn[1] ≈ withdrawal rtol=1e-12
    @test last(track.after)[1] ≈ xinit["SALAAL"] - withdrawal rtol=1e-12
    @test all(iszero, track.withdrawn[2:end])
    product = r.u[end, findfirst(==("SO4"), r.names)]
    @test 0 < product < withdrawal / 2
    @test only(track.flux) ≈ product rtol=1e-8
    @test r.u[end, findfirst(==("SO2"), r.names)] + product ≈ xinit["SO2"] rtol=1e-12
    return product
end

@testset "Fullchem R1, $BACKEND" begin
    reference = depletion(1.0, false)
    @test depletion(0.001, false) ≈ reference rtol=1e-8
    @test depletion(0.002, true) ≈ reference rtol=1e-8
    @test_throws ArgumentError seasalt_run(0.0)
end
