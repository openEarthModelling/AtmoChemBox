# flux_audit.jl — per-reaction production/loss ranking + d[X]/dt calibration.
#
#   ranking     julia --project=<CMS> julia/flux_audit.jl <mech> <csv> <T1,T2> [t0_h t1_h]
#   calibrate   julia --project=<CMS> julia/flux_audit.jl --calibrate <mech> <csv> <T1,T2> [t0_h t1_h]
#
# ranking    — top production/consumption rows per target species.
# calibrate  — compare the audited net rate P−L against the trajectory's
#              d[X]/dt (both molec cm⁻³ s⁻¹). Two unit hypotheses for the WRF
#              custom-rate formulas (whose Fortran bodies are written for
#              molec/cm³ concentrations):
#                H1 — custom rows are fed molec/cm³ (WRF-native);
#                H2 — custom rows are fed mol/m³ (simulator units), result ×NA.
#              Base rows (arrhenius / three-body / photolysis) always use the
#              simulator's loaded units (raw mol/m³ with the loader-converted
#              A), rescaled to molec/cm³ s⁻¹ at the end.

using ChemMechSim
using Printf

include(joinpath(@__DIR__, "WrfRates.jl"))
using .WrfRates

const NA = 6.02214076e17

function load_states(path)
    lines = readlines(path)
    hdr = split(first(lines), ",")
    t = Float64[]
    rows = Vector{Dict{String,Float64}}()      # raw mol/m³ (simulator units)
    for ln in lines[2:end]
        isempty(strip(ln)) && continue
        f = split(ln, ",")
        push!(t, parse(Float64, f[1]) / 3600.0)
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
        # chans[i] is the i-th channel after t_s was stripped, but f still has
        # t_s at position 1 — shift by one to reach the channel column.
        push!(table, Dict(chans[i] => parse(Float64, f[i + 1]) for i in 2:length(chans)))
    end
    return times, table
end

j_at(t_s, jtimes, jtable) =
    length(jtimes) == 1 ? jtable[1] :
    jtable[clamp(searchsortedfirst(jtimes, t_s), 1, length(jtable))]

"Flux of one reaction in molec cm⁻³ s⁻¹ under the given custom-unit hypothesis."
function row_flux(rx, T, conc_sim, conc_cgs, id2name, Jrow, custom_scale)
    kin = rx.kinetics
    own(kmap) = prod(get(kmap, get(id2name, sid, "?"), 0.0)^coef
                     for (sid, coef) in rx.reactants; init = 1.0)
    if kin isa WrfPhotolysis
        jv = 0.0
        for (ch, scale) in kin.channels
            jv += scale * get(Jrow, ch, 0.0)
        end
        jv = isnan(kin.cap) ? jv : min(jv, kin.cap)
        # Photolysis is first-order in the photolyzed species (rate = J·[X],
        # J in s⁻¹ from the table) — same convention as the simulator.
        return jv * own(conc_sim) * NA
    elseif kin isa ElementaryArrhenius
        # F1: Ea is stored in J/mol (loader ea_to_J_per_mol), but the sim lowering
        # stores theta = Ea/R_GAS back in Kelvin and emits A*T^b*exp(-theta/T)
        # (src/data/kinetics.jl _arrhenius_body) — mirror that here. The plain T^b
        # is correct as-is; only the exp() denominator was wrong.
        k = kin.A * T^kin.b * exp(-kin.Ea / (R_GAS * T))
        return k * own(conc_sim) * NA
    elseif kin isa ThirdBodyArrhenius
        # F2a: ChemMechSim _meff (src/lowering/kinetics.jl) sums ALL species with
        # alpha=1 default (~49.9 mol/m3), not just AIR (~40.9) — audit was ~18% low.
        meff = sum(values(conc_sim))
        for (sid, a) in kin.efficiencies
            meff += (a - 1.0) * get(conc_sim, get(id2name, sid, "?"), 0.0)
        end
        k = kin.base.A * T^kin.base.b * exp(-kin.base.Ea / (R_GAS * T))
        return k * meff * own(conc_sim) * NA
    end
    # ---- WRF custom-rate families (unit hypothesis applies) ----
    cmap = custom_scale == 1.0 ? conc_cgs : conc_sim
    cbyid = Dict(id => get(cmap, nm, 0.0) for (id, nm) in id2name)
    M = get(cmap, "AIR", 0.0)
    k = if kin isa WrfK46 || kin isa SigmoidBranching
            wrf_k(kin, T)
        elseif kin isa Union{WrfTroeFc, WrfDransfield, WrfEP2}
            wrf_k(kin, T, M)
        elseif kin isa WrfEP3
            # F2b: bath is a SpeciesID (= Int), so `== ""` never fired and the
            # Dict{String} lookup by Int silently returned the M=AIR default even
            # for named baths (nmhc9's single bath:H2O row was over-audited ~80x).
            x = kin.bath === nothing ? M : get(cmap, id2name[kin.bath], M)
            wrf_k(kin, T, x)
        elseif kin isa Union{WrfPeroxy, WrfKeff, WrfKeff2, WrfVbsYield}
            wrf_k(kin, T; c = cbyid)
        elseif kin isa Union{WrfUsr9H2O, WrfHo2Ho2H2O}
            wrf_k(kin, T; M = M, c = cbyid)
        else
            error("flux_audit: no evaluator for $(typeof(kin))")
        end
    return k * own(cmap) * custom_scale
end

function rank(mech, csv, targets, t0h, t1h, id2name, jtimes, jtable)
    t, rows_sim = load_states(csv)
    prodacc = Dict{String,Dict{Int,Float64}}()
    lossacc = Dict{String,Dict{Int,Float64}}()
    n_used = 0
    for (ti, t_h) in enumerate(t)
        (t_h < t0h || t_h > t1h) && continue
        n_used += 1
        conc_sim = rows_sim[ti]
        conc_cgs = Dict(nm => v * NA for (nm, v) in conc_sim)
        Jrow = j_at(t_h * 3600.0, jtimes, jtable)
        for (i, rx) in enumerate(mech.reactions)
            fl = row_flux(rx, 298.0, conc_sim, conc_cgs, id2name, Jrow, 1.0)
            (isfinite(fl) && fl > 0) || continue
            for (sid, coef) in rx.reactants
                nm = get(id2name, sid, "?")
                if nm in targets
                    book = get!(lossacc, nm, Dict{Int,Float64}())
                    book[i] = get(book, i, 0.0) + coef * fl
                end
            end
            for (sid, coef) in rx.products
                nm = get(id2name, sid, "?")
                if nm in targets
                    book = get!(prodacc, nm, Dict{Int,Float64}())
                    book[i] = get(book, i, 0.0) + coef * fl
                end
            end
        end
    end
    @printf("window: %d trajectory points; %d reactions\n", n_used, length(mech.reactions))
    for tg in targets
        for (label, book) in (("PRODUCES", get(prodacc, tg, Dict{Int,Float64}())),
                              ("CONSUMES", get(lossacc, tg, Dict{Int,Float64}())))
            isempty(book) && continue
            total = sum(values(book))
            println("== $tg — top $label (mean rate $(@sprintf("%.3e", total / max(n_used, 1)))) ==")
            tops = sort(collect(book); by = p -> -p[2])[1:min(10, length(book))]
            for (i, v) in tops
                rx = mech.reactions[i]
                rxs = join((c > 1 ? "$c " : "") * get(id2name, k, "?")
                           for (k, c) in rx.reactants)
                prs = join((c > 1 ? "$c " : "") * get(id2name, k, "?")
                           for (k, c) in rx.products)
                @printf("  %6.2f%%  [%3d]  %s => %s   (%.3e)\n",
                        100 * v / total, i, rxs, prs, v / max(n_used, 1))
            end
        end
    end
end

function calibrate(mech, csv, targets, t0h, t1h, id2name, jtimes, jtable)
    t, rows_sim = load_states(csv)
    rows_cgs = [Dict(nm => v * NA for (nm, v) in r) for r in rows_sim]
    for (hname, scale) in (("H1 — customs fed molec/cm³ (WRF-native)", 1.0),
                           ("H2 — customs fed mol/m³ (simulator units)", NA))
        acc = Dict{String,Vector{Tuple{Float64,Float64}}}()
        for tg in targets
            acc[tg] = Tuple{Float64,Float64}[]
        end
        for i in 2:length(t)
            (t[i] < t0h || t[i - 1] > t1h) && continue
            dt = (t[i] - t[i - 1]) * 3600.0
            conc_sim = Dict{String,Float64}()
            conc_cgs = Dict{String,Float64}()
            for nm in keys(rows_sim[i])
                haskey(rows_sim[i - 1], nm) || continue
                conc_sim[nm] = 0.5 * (rows_sim[i][nm] + rows_sim[i - 1][nm])
                conc_cgs[nm] = conc_sim[nm] * NA
            end
            Jrow = j_at((t[i - 1] + t[i]) / 2 * 3600.0, jtimes, jtable)
            net = Dict(tg => 0.0 for tg in targets)
            for rx in mech.reactions
                fl = row_flux(rx, 298.0, conc_sim, conc_cgs, id2name, Jrow, scale)
                (isfinite(fl) && fl > 0) || continue
                for (sid, coef) in rx.reactants
                    nm = get(id2name, sid, "?")
                    haskey(net, nm) && (net[nm] -= coef * fl)
                end
                for (sid, coef) in rx.products
                    nm = get(id2name, sid, "?")
                    haskey(net, nm) && (net[nm] += coef * fl)
                end
            end
            for tg in targets
                haskey(rows_sim[i], tg) && haskey(rows_sim[i - 1], tg) || continue
                dXdt = (rows_sim[i][tg] - rows_sim[i - 1][tg]) * NA / dt
                push!(acc[tg], (dXdt, net[tg]))
            end
        end
        println("—— ", hname, " ——")
        for tg in targets
            pts = acc[tg]
            isempty(pts) && continue
            obs = first.(pts)
            aud = last.(pts)
            ratios = sort([a / o for (o, a) in zip(obs, aud) if o != 0.0])
            med = isempty(ratios) ? NaN : ratios[length(ratios) ÷ 2 + 1]
            @printf("  %-6s median d[X]/dt=%.3e  median audited net=%.3e  median ratio(aud/obs)=%.3f\n",
                    tg, sort(obs)[length(obs) ÷ 2 + 1], sort(aud)[length(aud) ÷ 2 + 1], med)
        end
    end
end

function main(argv)
    cal = !isempty(argv) && argv[1] == "--calibrate"
    cal && popfirst!(argv)
    length(argv) >= 3 || error("usage: flux_audit.jl [--calibrate] <mech> <csv> <T1,T2> [t0_h t1_h]")
    mech_name, csv = String(argv[1]), String(argv[2])
    targets = String.(split(String(argv[3]), ","))
    t0h, t1h = length(argv) >= 5 ? (parse(Float64, argv[4]), parse(Float64, argv[5])) : (-Inf, Inf)

    mech = ChemMechSim.load_mechanism(joinpath(@__DIR__, "mechanisms", mech_name * ".yaml");
                                      rate_type_handlers = wrf_rate_handlers())
    jpath = occursin("diurnal", csv) ? "photolysis_j_diurnal.csv" : "photolysis_j.csv"
    jtimes, jtable = load_jtable(joinpath(@__DIR__, jpath))
    id2name = Dict{Any,String}()
    for sp in mech.species
        id2name[getfield(sp, :id)] = String(sp.name)
    end

    if cal
        calibrate(mech, csv, targets, t0h, t1h, id2name, jtimes, jtable)
    else
        rank(mech, csv, targets, t0h, t1h, id2name, jtimes, jtable)
    end
end

# CLI entry — guarded so probe scripts can `include` this file for row_flux/
# load_states/load_jtable without triggering main().
if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
