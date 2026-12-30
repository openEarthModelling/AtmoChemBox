# Optional comparison with the original function called at RCONST(784).
function fortran_rates(cases)
    root = abspath(@__DIR__, "..", "..", "kpp_reference_box")
    gen, mech = joinpath(root, "gen"), joinpath(root, "mech")
    files = [joinpath(gen, "gckpp_$name.F90") for name in ("Precision", "Parameters", "Global")]
    append!(files, [joinpath(mech, "rateLawUtilFuncs.F90"), joinpath(mech, "fullchem_RateLawFuncs.F90"),
                    joinpath(@__DIR__, "r784_reference.F90")])
    return mktempdir() do work
        exe = joinpath(work, "r784")
        run(Cmd(`gfortran -cpp -O2 -ffree-line-length-none -I$mech $files -o $exe`; dir=work))
        input = joinpath(work, "conditions.txt")
        open(input, "w") do io
            for sc in cases
                println(io, join((sc.T, sc.NUMDEN, sc.RELHUM, sc.CldFr, sc.ClearFr, sc.aLiq,
                                  sc.rLiq, sc.aIce, sc.rIce, sc.xArea..., sc.xRadi...), ' '))
            end
        end
        parse.(Float64, split(read(pipeline(`$exe`; stdin=input), String)))
    end
end

@testset "Compiled fullchem NO2uptk1stOrdAndCloud" begin
    cases = [CLEAR]
    for rh in (25.0, 39.99, 40.0, 55.0, 70.0, 70.01, 95.0)
        push!(cases, Het.with_overrides(CLEAR; RELHUM=rh, xArea=areas(SSA=1e-5)))
        for T in (245.0, 298.0, 310.0), f in (0.0, 9e-5, 1e-4, 0.25, 1.0), a in (0.0, 1e-6)
            push!(cases, Het.with_overrides(CLEAR; T, RELHUM=rh, CldFr=f, ClearFr=1-f, aLiq=a,
                                            aIce=1e-6, xArea=1e-7 .* (1:14), xRadi=1e-5 .* (1:14)))
        end
    end
    kpp = fortran_rates(cases)
    @test length(kpp) == length(cases)
    for path in (STANDARD, UNSTRIPPED)
        recipe = GI.load_recipe(path)
        row = load_mechanism(path; rate_type_handlers=het_box_handlers()).reactions[recipe.yaml_index]
        old = [Het.geos_chem_het_k(row.kinetics, sc, Dict{String,Float64}()) for sc in cases]
        new = [frequency(GI.contributions(recipe, sc)) for sc in cases]
        function max_error(actual, reference)
            maximum(iszero(y) ? (iszero(x) ? 0.0 : Inf) : abs(x-y)/abs(y)
                    for (x, y) in zip(actual, reference))
        end
        legacy_kpp = max_error(old, kpp)
        interfaces_kpp = max_error(new, kpp)
        interfaces_legacy = max_error(new, old)
        @info "R784 maximum relative error" recipe.variant length(cases) legacy_kpp interfaces_kpp interfaces_legacy
        @test legacy_kpp <= 1e-10
        @test interfaces_kpp <= 1e-10
        @test interfaces_legacy <= 1e-10
    end
end
