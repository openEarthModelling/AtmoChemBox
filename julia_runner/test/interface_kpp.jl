# Requires gfortran and the gen and precompute stages of kpp_reference_box/build.sh.
module InterfaceKPPTests

using Test, SHA, YAML, ChemMechSim
using ModelingToolkit: unknowns, getname

const SRC = joinpath(@__DIR__, "..", "src")
const GEOS = joinpath(SRC, "GEOS_Chem")
include(joinpath(SRC, "BoxCore.jl"))
include(joinpath(SRC, "Photolysis.jl"))
include(joinpath(GEOS, "GEOS_Chem_Gas.jl"))
include(joinpath(GEOS, "GEOS_Chem_Het.jl"))
include(joinpath(GEOS, "host.jl"))
include(joinpath(GEOS, "interfaces", "GEOS_Chem_Interfaces.jl"))
import .GEOS_Chem_Interfaces as GI
import .GEOS_Chem_Het as Het

const ROOT = abspath(@__DIR__, "..", "..", "kpp_reference_box")
const GEN = joinpath(ROOT, "gen")
const MECH = joinpath(ROOT, "mech")
const SLOTS = [1:13; 783:890]
const X = 6.02214076e17

function compile_kpp(work)
    files = [joinpath(GEN, "gckpp_$n.F90") for n in ("Precision", "Parameters", "Global")]
    append!(files, [joinpath(MECH, "rateLawUtilFuncs.F90"), joinpath(MECH, "fullchem_RateLawFuncs.F90"),
                    joinpath(GEN, "gckpp_Rates.F90"), joinpath(GEN, "gckpp_Function.F90"),
                    joinpath(@__DIR__, "interface_kpp_reference.F90")])
    @test bytes2hex(sha256(read(joinpath(GEN, "gckpp_Rates.F90")))) ==
        "b2ce34fafaa21877eaa610c12f6dc0cc980aeeca863f3c20f61121d3c1692480"
    @test bytes2hex(sha256(read(joinpath(GEN, "gckpp_Function.F90")))) ==
        "59176bb5a6a7761def4b13e879ba730559cd223dd10efc869233602e9f6077dd"
    @test YAML.load_file(joinpath(GEN, "census.json"))["het_rconst"] == SLOTS

    # The SET_SO2 host requires the transport model. Use its original reaction
    # kernels with a prescribed pH, liquid water content and metal concentrations.
    sulfur = read(joinpath(MECH, "fullchem_SulfurChemFuncs.F90"), String)
    salt = match(r"SALAAL_gt_0_1 = \( C.*?(?=END SUBROUTINE fullchem_SulfurAqChem)"s, sulfur)
    cloud = match(r"SUBROUTINE AQCHEM_SO2\(.*?END SUBROUTINE AQCHEM_SO2"s, sulfur)
    mdl = match(r"FUNCTION Cloud_CH2O_MDL\(.*?END FUNCTION Cloud_CH2O_MDL"s, sulfur)
    write(joinpath(work, "sea_salt.inc"), salt.match)
    write(joinpath(work, "aqueous.inc"), cloud.match, "\n", mdl.match, "\n")

    exe = joinpath(work, "compare")
    run(Cmd(`gfortran -cpp -O2 -ffree-line-length-none -I$MECH -I$work $files -o $exe`; dir=work))
    return exe
end

function read_species()
    fields = split.(readlines(joinpath(GEN, "species_table.csv"))[2:end], ',')
    @test parse.(Int, first.(fields)) == 1:362
    return String.(getindex.(fields, 2)), parse.(Float64, last.(fields))
end

function kpp_state(io, names, sc, c; matched=false, srhocl=0.0, srhobr=0.0)
    # The reference box and the Julia kernels round these constants differently.
    rg, rt, π0 = matched ? (0.08206, 8.31446, Float64(π)) : (0.082057, 8.3145, 3.14159265358979)
    rbar = matched ? rt / 100 : 0.083144598
    println(io, "&box")
    println(io, " TEMP=$(sc.T), NUMDEN=$(sc.NUMDEN), RELHUM=$(sc.RELHUM), SUNCOS=$(sc.SUNCOS)")
    println(io, " FOUR_R_T=$(4rbar * sc.T), FOUR_RGASLATM_T=$(4rg * sc.T)")
    println(io, " EIGHT_RSTARG_T=$(8rt * sc.T), State_Het%PI=$π0")
    println(io, " liquid=$(sc.LWC), p_atm=$(sc.P_atm), mn=$(sc.MnII), fe=$(sc.FeIII)")
    println(io, " SRHOCl=$srhocl, SRHOBr=$srhobr")
    println(io, " C=", join((c[nm] for nm in names), ", "))
    for (col, field, i) in GI.KPP_STATEHET_COLS
        key = replace(col, r"_(\d+)$" => s"(\1)")
        value = getproperty(sc, field)
        println(io, " State_Het%", key, "=", i == 0 ? value : value[i])
    end
    println(io, "/")
end

function fortran_cases(exe, names, mw, sc, c)
    input = IOBuffer()
    println(input, join(mw, ' '))
    kpp_state(input, names, sc, c)
    kpp_state(input, names, sc, c; matched=true)
    kpp_state(input, names, sc, c; srhocl=1e-16, srhobr=2e-16)
    out = readlines(pipeline(`$exe`; stdin=seekstart(input)))
    @test length(out) == 3
    return map(out) do line
        v = parse.(Float64, split(line))
        @test length(v) == length(SLOTS) + 359
        @test all(isfinite, v)
        (; progress=Dict(zip(SLOTS, v[1:length(SLOTS)])), net=Dict(zip(names[1:359], v[length(SLOTS)+1:end])))
    end
end

function fixtures(names)
    base = GI.with_overrides(GI.so2mp_scenario(); SSC_is_Acid=true, SSC_is_Alk=true)
    c = Dict(n => 1e7 * i for (i, n) in enumerate(names))
    # Gas slots 128 and 737 have constants inlined into Fun, bypassing RCONST.
    c["MEKPN"] = c["AROMCHO"] = 0.0
    merge!(c, base.educt_conc, Dict("O3"=>1e12, "SO2"=>8e9, "HNO3"=>5e9, "CH2O"=>1e9, "MDL"=>1e7))
    low = merge(base.educt_conc, Dict("SALAAL"=>0.5, "SALCAL"=>0.5))
    return [("marine", base, c),
            ("low alkalinity", GI.with_overrides(base; T=288.0, educt_conc=low), merge(c, low)),
            ("night", GI.with_overrides(base; SUNCOS=-0.2, T=275.0, phCloud=1.5, RELHUM=35.0), c),
            ("strat", GI.with_overrides(base; T=232.0, stratBox=true, natSurface=true,
                RELHUM=23.0, aLiq=0.0, aIce=1e-5), c)]
end

function check_additional_sources(refs, c)
    kpp, _, extra = refs
    # The ODE freeze omits external size-resolved cloud production.
    # A nonzero host term must be accounted for outside the two YAML channels.
    changes = Dict(814 => 1e-16 * c["HOCl"] * c["SO2"], 821 => 2e-16 * c["HOBr"] * c["SO2"])
    for slot in SLOTS
        expected = kpp.progress[slot] + get(changes, slot, 0.0)
        @test extra.progress[slot] ≈ expected rtol=1e-10 atol=0
    end
    @test extra.net["SO4"] ≈ kpp.net["SO4"] + sum(values(changes)) rtol=1e-10 atol=0
    @test extra.net["SO2"] ≈ kpp.net["SO2"] - sum(values(changes)) rtol=1e-10 atol=0
end

function errors(actual, reference)
    relative = Dict(k => (v == reference[k] ? 0.0 : abs(v - reference[k]) / abs(reference[k]))
                    for (k, v) in actual)
    peak, id = findmax(relative)
    outliers = sort!([k for (k, err) in relative if !(err <= 1e-10)])
    return (; peak, id, outliers)
end

function compare_rates(label, old, new, native, matched)
    old_kpp, new_kpp = errors(old, native), errors(new, native)
    new_old, new_matched = errors(new, old), errors(new, matched)
    @info label old_kpp.peak new_kpp.peak new_kpp.id new_old.peak new_matched.peak
    @test isempty(new_old.outliers)
    @test isempty(new_matched.outliers)
    @test new_kpp.outliers == old_kpp.outliers
end

function compare(path, cases)
    legacy = load_mechanism(path; rate_type_handlers=het_box_handlers())
    run = GI.load_box(path; backend=:interfaces)
    names = Dict(sp.id => sp.name for sp in legacy.species)
    variant = first(run.rows).variant
    slots = [parse(Int, String(r.source)[2:end]) for r in run.rows]
    @test unique(slots) == SLOTS
    @test filter(s -> count(==(s), slots) == 2, SLOTS) == [814, 821]
    @test length(slots) == 123
    active = Set{Symbol}()
    @testset "$label" for (label, sc, c, refs) in cases
        u = [get(c, String(getname(s)), 0.0) / X for s in unknowns(run.box.sys)]
        kpp, matched, _ = refs
        if label == "low alkalinity"
            @test all(iszero(kpp.progress[j]) for j in 1:6)
            @test all(c[n] > 0 for n in ("O3", "SO2", "HCl", "HNO3", "SALAAL", "SALCAL"))
        end
        old = Dict(slot => 0.0 for slot in SLOTS)
        new = copy(old)
        # KPP has seven additional family bookkeeping tracers and three fixed gases.
        old_net = Dict(n => 0.0 for n in intersect(keys(kpp.net), values(names)))
        @test length(old_net) == 352
        new_net = copy(old_net)
        rates = GI.snapshot(run.rows, sc, c)
        for (slot, row, rate) in zip(slots, run.rows, rates)
            rx = legacy.reactions[row.yaml_index]
            ma = prod(c[names[i]]^n for (i, n) in rx.reactants)
            R = Het.geos_chem_het_k(rx.kinetics, sc, c) * ma
            old[slot] += R
            for (id, n) in rx.products
                old_net[names[id]] += n * R
            end
            for (id, n) in rx.reactants
                old_net[names[id]] -= n * R
            end
            d = GI.source_diagnostics(run, u, 0.0, rates; source_id=rate.source, temperature=sc.T)
            d.R > 0 && push!(active, rate.source)
            new[slot] += d.R * X
            for (gas, r) in d.νR
                new_net[gas.species.name] += r * X
            end
            # KPP consumes even the stripped educts in its ODE. Include the
            # matching external exchange once when comparing the full budget.
            if !isnothing(row.bath)
                old_net[row.bath] -= (slot in (1, 4) ? 2 : 1) * R
                new_net[row.bath] += d.external[Symbol(row.bath)] * X
            end
        end
        compare_rates("$variant $label progress", old, new, kpp.progress, matched.progress)
        # gckpp_Function.F90 emits 0.8*A(870) with a default-real literal.
        @test matched.net["SOAIE"] ≈ sum(matched.progress[i] for i in (860, 861, 862, 875)) +
            Float64(0.8f0) * matched.progress[870] rtol=1e-12 atol=0
        aligned = copy(matched.net)
        aligned["SOAIE"] += (0.8 - Float64(0.8f0)) * matched.progress[870]
        compare_rates("$variant $label net", old_net, new_net, kpp.net, aligned)
    end
    @test isempty(setdiff(GI.source_id.(run.rows), active))
end

@testset "Fullchem KPP same-state progress and net sources" begin
    names, mw = read_species()
    cases = mktempdir() do work
        exe = compile_kpp(work)
        [(label, sc, c, fortran_cases(exe, names, mw, sc, c)) for (label, sc, c) in fixtures(names)]
    end
    for (_, _, c, refs) in cases
        check_additional_sources(refs, c)
    end
    @testset "14.8.0$suffix" for suffix in ("", "_unstripped")
        compare(BoxCore.find_mech_yaml("geoschem_fullchem_het_1480" * suffix), cases)
    end
end

end
