# flux_audit.jl — per-reaction production/loss ranking for target species.
#
#   julia --project=<CMS> julia/flux_audit.jl <mech> <states.csv> <T1,T2,...> [t0_h t1_h]
#
# Loads the converted mechanism + a wrf_box trajectory CSV (mol/m³), evaluates
# every reaction's rate along the trajectory (T = 298 K, [AIR] from the run),
# and ranks production/consumption of the target species over the time window.
# Rate units: molec cm⁻³ s⁻¹. Photolysis rates come from the J table that
# matches the run (diurnal CSV when the trajectory name says diurnal).

using ChemMechSim
using Printf

include(joinpath(@__DIR__, "WrfRates.jl"))
using .WrfRates

const NA = 6.02214076e17

get_name(sid) = try
    String(sid.name)
catch
    string(sid)
end

function load_states(path)
    lines = readlines(path)
    hdr = split(first(lines), ",")
    t = Float64[]
    rows = Vector{Dict{String,Float64}}()
    for ln in lines[2:end]
        isempty(strip(ln)) && continue
        f = split(ln, ",")
        push!(t, parse(Float64, f[1]) / 3600.0)
        # NOTE: keep the raw mol/m³ values — the loaded kinetics carry the
        # simulator's unit conversion, so rates must be evaluated in mol/m³.
        d = Dict{String,Float64}()
        for i in 2:length(hdr)
            d[hdr[i]] = parse(Float64, f[i])
        end
        push!(rows, d)
    end
    return t, rows
end

function load_jtable(path)
    lines = readlines(path)
    chans = strip.(split(replace(first(lines), "t_s," => ""), ","))
    times = Float64[]
    table = Vector{Dict{String,Float64}}()
    for ln in lines[2:end]
        isempty(strip(ln)) && continue
        f = split(ln, ",")
        push!(times, parse(Float64, f[1]))
        push!(table, Dict(chans[i] => parse(Float64, f[i]) for i in 2:length(chans)))
    end
    return times, table
end

j_at(t_s, jtimes, jtable) =
    length(jtimes) == 1 ? jtable[1] :
    jtable[clamp(searchsortedfirst(jtimes, t_s), 1, length(jtable))]

function rate_of(kin, T, M_air, cbyid, cbyname, Jrow)
    if kin isa WrfPhotolysis
        jv = 0.0
        for (ch, scale) in kin.channels
            jv += scale * get(Jrow, ch, 0.0)
        end
        return isnan(kin.cap) ? jv : min(jv, kin.cap)
    elseif kin isa ElementaryArrhenius
        return kin.A * T^kin.b * exp(-kin.Ea / T)
    elseif kin isa ThirdBodyArrhenius
        meff = M_air
        for (sid, a) in kin.efficiencies
            meff += (a - 1.0) * get(cbyid, sid, 0.0)
        end
        return kin.base.A * T^kin.base.b * exp(-kin.base.Ea / T) * meff
    elseif kin isa WrfK46 || kin isa SigmoidBranching
        return wrf_k(kin, T)
    elseif kin isa Union{WrfTroeFc, WrfDransfield, WrfEP2}
        return wrf_k(kin, T, M_air)
    elseif kin isa WrfEP3
        x = kin.bath == "" ? M_air : get(cbyname, kin.bath, M_air)
        return wrf_k(kin, T, x)
    elseif kin isa Union{WrfPeroxy, WrfKeff, WrfKeff2, WrfVbsYield}
        try
            return wrf_k(kin, T; c = cbyid)
        catch
            return wrf_k(kin, T; c = cbyname)
        end
    elseif kin isa Union{WrfUsr9H2O, WrfHo2Ho2H2O}
        return wrf_k(kin, T; M = M_air, c = cbyid)
    else
        error("flux_audit: no evaluator for $(typeof(kin))")
    end
end

function main()
    mech_name, csv = ARGS[1], ARGS[2]
    targets = String.(split(ARGS[3], ","))
    t0h, t1h = length(ARGS) >= 5 ? (parse(Float64, ARGS[4]), parse(Float64, ARGS[5])) : (-Inf, Inf)

    t, rows = load_states(csv)
    mech = ChemMechSim.load_mechanism(joinpath(@__DIR__, "mechanisms", mech_name * ".yaml");
                                      rate_type_handlers = wrf_rate_handlers())

    jpath = occursin("diurnal", csv) ? "photolysis_j_diurnal.csv" : "photolysis_j.csv"
    jtimes, jtable = load_jtable(joinpath(@__DIR__, jpath))

    id2name = Dict{Any,String}()
    for sp in mech.species
        id2name[getfield(sp, :id)] = String(sp.name)
    end

    prodacc = Dict{String,Dict{Int,Float64}}()
    loss = Dict{String,Dict{Int,Float64}}()
    n_used = 0
    for (ti, t_h) in enumerate(t)
        (t_h < t0h || t_h > t1h) && continue
        n_used += 1
        cbyname = rows[ti]
        cbyid = Dict(id => get(cbyname, nm, 0.0) for (id, nm) in id2name)
        M_air = get(cbyname, "AIR", 0.0)
        Jrow = j_at(t_h * 3600.0, jtimes, jtable)
        for (i, rx) in enumerate(mech.reactions)
            r = rate_of(rx.kinetics, 298.0, M_air, cbyid, cbyname, Jrow)
            (isfinite(r) && r > 0) || continue
            r *= prod(get(cbyname, get(id2name, sid, "?"), 0.0)^coef
                      for (sid, coef) in rx.reactants; init = 1.0)
            (isfinite(r) && r > 0) || continue
            for (sid, coef) in rx.reactants
                nm = get(id2name, sid, "?")
                if nm in targets
                    lossbook = get!(loss, nm, Dict{Int,Float64}())
                    lossbook[i] = get(lossbook, i, 0.0) + coef * r
                end
            end
            for (sid, coef) in rx.products
                nm = get(id2name, sid, "?")
                if nm in targets
                    prodbook = get!(prodacc, nm, Dict{Int,Float64}())
                    prodbook[i] = get(prodbook, i, 0.0) + coef * r
                end
            end
        end
    end

    @printf("window: %d trajectory points; %d reactions\n", n_used, length(mech.reactions))
    for tg in targets
        for (label, book) in (("PRODUCES", get(prodacc, tg, Dict{Int,Float64}())),
                              ("CONSUMES", get(loss, tg, Dict{Int,Float64}())))
            isempty(book) && continue
            total = sum(values(book))
            println("== $tg — top $label (mean rate $(@sprintf("%.3e", total / max(n_used, 1)))) ==")
            tops = sort(collect(book); by = p -> -p[2])[1:min(10, length(book))]
            for (i, v) in tops
                rx = mech.reactions[i]
                rxs = join((c > 1 ? "$c " : "") * get(id2name, k, "?") for (k, c) in rx.reactants)
                prs = join((c > 1 ? "$c " : "") * get(id2name, k, "?") for (k, c) in rx.products)
                @printf("  %6.2f%%  [%3d]  %s => %s   (%.3e)\n",
                        100 * v / total, i, rxs, prs, v / max(n_used, 1))
            end
        end
    end
end

main()
