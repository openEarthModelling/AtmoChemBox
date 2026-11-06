# flux_audit.jl — per-reaction production/loss ranking + d[X]/dt calibration.
#
#   ranking     julia --project=<CMS> julia_runner/drivers/flux_audit.jl <mech> <csv> <T1,T2> [t0_h t1_h]
#   calibrate   julia --project=<CMS> julia_runner/drivers/flux_audit.jl --calibrate <mech> <csv> <T1,T2> [t0_h t1_h]
#   selfcheck   julia --project=<CMS> julia_runner/drivers/flux_audit.jl --selfcheck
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

include(joinpath(@__DIR__, "..", "src", "Photolysis.jl"))
include(joinpath(@__DIR__, "..", "src", "WRF_Chem", "WRF_Chem.jl"))
using .WRF_Chem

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

# Linear interpolation between table nodes — matches the driver's continuous
# photolysis forcing (wrf_box.jl refreshes a linearly interpolated J on a 60 s
# grid). The old zero-order hold read J at the wrong value for every audit
# instant that fell between nodes.
j_at(t_s, jtimes, jtable) = begin
    n = length(jtimes)
    n == 1 && return jtable[1]
    i = clamp(searchsortedfirst(jtimes, t_s) - 1, 1, n - 1)
    frac = clamp((t_s - jtimes[i]) / (jtimes[i + 1] - jtimes[i]), 0.0, 1.0)
    lo, hi = jtable[i], jtable[i + 1]
    Dict(k => (1 - frac) * lo[k] + frac * get(hi, k, lo[k]) for k in keys(lo))
end

# Fcent with _troe_fcent_plan's sentinel semantics (ChemMechSim data/kinetics.jl):
# exp(-T/x) terms collapse to 0 when |x| ≤ 1e-20 and to the bare coefficient when
# |x| ≥ 1e20; exp(-x/T) collapses to 0 when |x| ≥ 1e20 and to 1.0 when |x| ≤ 1e-20;
# otherwise the raw exponential. The sentinels matter because WRF mechanisms encode
# fixed-Fc rows with T1/T2 = 1e30 sentinels in the Troe block.
function _troe_fcent(alpha, T1, T2, T3, T)
    t1 = abs(T3) <= 1e-20 ? 0.0 : abs(T3) >= 1e20 ? (1 - alpha) : (1 - alpha) * exp(-T / T3)
    t2 = abs(T1) <= 1e-20 ? 0.0 : abs(T1) >= 1e20 ? alpha : alpha * exp(-T / T1)
    t3 = abs(T2) >= 1e20 ? 0.0 : abs(T2) <= 1e-20 ? 1.0 : exp(-T2 / T)
    return t1 + t2 + t3
end

"Flux of one reaction in molec cm⁻³ s⁻¹ under the given custom-unit hypothesis."
function row_flux(rx, T, conc_sim, conc_cgs, id2name, Jrow, custom_scale)
    kin = rx.kinetics
    own(kmap) = prod(get(kmap, get(id2name, sid, "?"), 0.0)^coef
                     for (sid, coef) in rx.reactants; init = 1.0)
    if kin isa Photolysis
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
    elseif kin isa Union{TroeFalloff, LindemannFalloff}
        # Simulator-native falloff rows (`type: falloff` — CRI trio): mirror
        # symbolic_kf(::TroeFalloff/LindemannFalloff) exactly — kinf·Pr/(1+Pr)·F with
        # Pr = k0(T)·[M]_eff/kinf(T), [M]_eff = Σ αᵢ·cᵢ over all species (unlisted α=1;
        # same _meff convention the ThirdBodyArrhenius branch validated). The
        # broadening is the Cantera Fcent form, NOT a fixed-Fc/N form: the runtime
        # derives c and N from Fcent(T) via _troe_F_from_fcent (c = -0.4-0.67·lFc,
        # N = 0.75-1.27·lFc, F = 10^(lFc/(1+((lPr+c)/(N-0.14·(lPr+c)))²))). Lindemann
        # is the F≡1 special case. The 1e-30 Pr floor matches WRF_Chem_TroeFc's
        # _WRF_PR_FLOOR and only engages on degenerate (zero-concentration) states.
        meff = sum(values(conc_sim))
        for (sid, a) in kin.efficiencies
            meff += (a - 1.0) * get(conc_sim, get(id2name, sid, "?"), 0.0)
        end
        kinf = kin.high_rate.A * T^kin.high_rate.b * exp(-kin.high_rate.Ea / (R_GAS * T))
        k0 = kin.low_rate.A * T^kin.low_rate.b * exp(-kin.low_rate.Ea / (R_GAS * T))
        Pr = max(k0 * meff / kinf, 1e-30)
        F = 1.0
        if kin isa TroeFalloff
            lFc = log10(_troe_fcent(kin.troe.α, kin.troe.T1, kin.troe.T2, kin.troe.T3, T))
            lPr = log10(Pr)
            c = -0.4 - 0.67 * lFc
            N = 0.75 - 1.27 * lFc
            f1 = lPr + c
            F = 10^(lFc / (1 + (f1 / (N - 0.14 * f1))^2))
        end
        k = kinf * (Pr / (1 + Pr)) * F
        return k * own(conc_sim) * NA
    end
    # ---- WRF custom-rate families (unit hypothesis applies) ----
    cmap = custom_scale == 1.0 ? conc_cgs : conc_sim
    cbyid = Dict(id => get(cmap, nm, 0.0) for (id, nm) in id2name)
    M = get(cmap, "AIR", 0.0)
    k = if kin isa WRF_Chem_K46 || kin isa SigmoidBranching
            wrf_chem_k(kin, T)
        elseif kin isa Union{WRF_Chem_TroeFc, WRF_Chem_ChemAct, WRF_Chem_Dransfield, WRF_Chem_EP2}
            # WRF_Chem_ChemAct (racm_soa_vbs k57 / racm_soa_vbs_het k63, CO+OH) shares the
            # wrf_chem_k single definition with the runtime — equality by construction.
            wrf_chem_k(kin, T, M)
        elseif kin isa WRF_Chem_EP3
            # F2b: bath is a SpeciesID (= Int), so `== ""` never fired and the
            # Dict{String} lookup by Int silently returned the M=AIR default even
            # for named baths (nmhc9's single bath:H2O row was over-audited ~80x).
            x = kin.bath === nothing ? M : get(cmap, id2name[kin.bath], M)
            wrf_chem_k(kin, T, x)
        elseif kin isa Union{WRF_Chem_Peroxy, WRF_Chem_Keff, WRF_Chem_Keff2, WRF_Chem_VbsYield}
            wrf_chem_k(kin, T; c = cbyid)
        elseif kin isa Union{WRF_Chem_Usr9H2O, WRF_Chem_Ho2Ho2H2O}
            wrf_chem_k(kin, T; M = M, c = cbyid)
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

# --selfcheck: numeric check of the newly audited branches against independent
# transcriptions of the runtime evaluators, on real mechanism rows.
function selfcheck()
    ok = true
    T = 298.0

    # 1) TroeFalloff — crimech "OH + NO (+M) => HONO (+M)" row:
    #    low {7.4e-31, -2.4, 0}, high {3.3e-11, -0.3, 0},
    #    Troe {A: 0.0, T3: 1420, T1: 1e30, T2: 1e30}.
    troe_kin = TroeFalloff(ElementaryArrhenius(7.4e-31, -2.4, 0.0),
                           ElementaryArrhenius(3.3e-11, -0.3, 0.0),
                           Dict{Int,Float64}(), TroeParams(0.0, 1e30, 1e30, 1420.0))
    rx = ReactionData(reactants=Dict(1 => 1.0, 2 => 1.0), products=Dict(3 => 1.0),
                      kinetics=troe_kin)
    conc_sim = Dict("OH" => 1.0, "NO" => 2.0, "HONO" => 0.0, "AIR" => 40.9)
    conc_cgs = Dict(nm => v * NA for (nm, v) in conc_sim)
    id2name = Dict{Any,String}(1 => "OH", 2 => "NO", 3 => "HONO")
    fl = row_flux(rx, T, conc_sim, conc_cgs, id2name, Dict{String,Float64}(), 1.0)
    # independent transcription of symbolic_kf(::TroeFalloff):
    kinf = 3.3e-11 * T^(-0.3)
    k0 = 7.4e-31 * T^(-2.4)
    Pr = max(k0 * sum(values(conc_sim)) / kinf, 1e-30)
    lFc = log10(exp(-T / 1420.0))    # T1/T2 sentinel terms: α·1 = 0, exp(-1e30/T) = 0
    lPr = log10(Pr)
    c = -0.4 - 0.67 * lFc
    N = 0.75 - 1.27 * lFc
    f1 = lPr + c
    F = 10^(lFc / (1 + (f1 / (N - 0.14 * f1))^2))
    fl_hand = kinf * (Pr / (1 + Pr)) * F * 2.0 * NA
    ok1 = isapprox(fl, fl_hand; rtol = 1e-12)
    ok &= ok1
    @printf("selfcheck TroeFalloff (crimech OH+NO): audit=%.6e hand=%.6e rel=%.1e  %s\n",
            fl, fl_hand, abs(fl - fl_hand) / fl, ok1 ? "OK" : "FAIL")

    # 2) all-sentinel Troe has Fcent=1 → F=1, so it must equal the Lindemann branch
    #    on the same limits (exercises the sentinel plan end to end).
    lin_kin = LindemannFalloff(ElementaryArrhenius(2.0, -1.0, 0.0),
                               ElementaryArrhenius(1.0, 0.0, 0.0), Dict{Int,Float64}())
    deg_kin = TroeFalloff(ElementaryArrhenius(2.0, -1.0, 0.0),
                          ElementaryArrhenius(1.0, 0.0, 0.0), Dict{Int,Float64}(),
                          TroeParams(0.8, 1e30, 1e30, 1e30))
    rxd = ReactionData(reactants=Dict(1 => 1.0), products=Dict(3 => 1.0), kinetics=deg_kin)
    rxl = ReactionData(reactants=Dict(1 => 1.0), products=Dict(3 => 1.0), kinetics=lin_kin)
    cs = Dict("OH" => 1.0, "NO" => 2.0, "HONO" => 0.0, "AIR" => 40.9)
    cc = Dict(nm => v * NA for (nm, v) in cs)
    idn = Dict{Any,String}(1 => "OH", 2 => "NO", 3 => "HONO")
    fl_deg = row_flux(rxd, T, cs, cc, idn, Dict{String,Float64}(), 1.0)
    fl_lin = row_flux(rxl, T, cs, cc, idn, Dict{String,Float64}(), 1.0)
    ok2 = isapprox(fl_deg, fl_lin; rtol = 1e-14)
    ok &= ok2
    @printf("selfcheck Troe(sentinel)/Lindemann equivalence: %.6e vs %.6e  %s\n",
            fl_deg, fl_lin, ok2 ? "OK" : "FAIL")

    # 3) WRF_Chem_ChemAct — racm_soa_vbs k57 (CO + OH, registry values): k0=5.9e-33 n0=1.4;
    #    kinf=1.1e-12 ninf=-1.3; Fc=0.6; kact=1.5e-13 nact=-0.6; kinf_act=2.9e9
    #    ninf_act=-6.1 (registry handler maps b = -n, Ea = 0).
    chem_kin = WRF_Chem_ChemAct(WRF_Chem_ArrLimit(5.9e-33, -1.4, 0.0), WRF_Chem_ArrLimit(1.1e-12, 1.3, 0.0),
                          0.6, WRF_Chem_ArrLimit(1.5e-13, 0.6, 0.0), WRF_Chem_ArrLimit(2.9e9, 6.1, 0.0),
                          1.0)
    rxc = ReactionData(reactants=Dict(1 => 1.0, 2 => 1.0), products=Dict(3 => 1.0),
                       kinetics=chem_kin)
    ccgs = Dict("OH" => 1.0e10, "CO" => 2.0e12, "HOCO" => 0.0, "AIR" => 4.09e19)
    csim = Dict(nm => v / NA for (nm, v) in ccgs)
    idc = Dict{Any,String}(1 => "OH", 2 => "CO", 3 => "HOCO")
    fl2 = row_flux(rxc, T, csim, ccgs, idc, Dict{String,Float64}(), 1.0)
    # independent transcription of wrf_chem_k(::WRF_Chem_ChemAct, T, M):
    M = 4.09e19
    k0c = 5.9e-33 * (T / 300.0)^(-1.4)
    kinfc = 1.1e-12 * (T / 300.0)^(1.3)
    Prc = max(k0c * M / kinfc, 1e-30)
    troe = kinfc * (Prc / (1 + Prc)) * 0.6^(1 / (1 + (log10(Prc) / 1.0)^2))
    kact = 1.5e-13 * (T / 300.0)^(0.6)
    kinfa = 2.9e9 * (T / 300.0)^(6.1)
    Pra = max(kact * M / kinfa, 1e-30)
    cact = kact / (1 + Pra) * 0.6^(1 / (1 + (log10(Pra) / 1.0)^2))
    fl2_hand = (troe + cact) * (1.0e10 * 2.0e12)
    ok3 = isapprox(fl2, fl2_hand; rtol = 1e-12)
    ok &= ok3
    @printf("selfcheck WRF_Chem_ChemAct (racm_soa_vbs k57): audit=%.6e hand=%.6e rel=%.1e  %s\n",
            fl2, fl2_hand, abs(fl2 - fl2_hand) / fl2, ok3 ? "OK" : "FAIL")
    # equality with the runtime evaluator itself (the acceptance):
    fl2_wrf = wrf_chem_k(chem_kin, T, M) * 1.0e10 * 2.0e12
    ok4 = isapprox(fl2, fl2_wrf; rtol = 1e-14)
    ok &= ok4
    @printf("selfcheck WRF_Chem_ChemAct == wrf_chem_k(runtime): %.6e vs %.6e  %s\n",
            fl2, fl2_wrf, ok4 ? "OK" : "FAIL")

    ok || error("flux_audit --selfcheck FAILED")
    println("selfcheck: all audited branches match the runtime evaluators.")
    return nothing
end

function main(argv)
    !isempty(argv) && argv[1] == "--selfcheck" && return selfcheck()
    cal = !isempty(argv) && argv[1] == "--calibrate"
    cal && popfirst!(argv)
    length(argv) >= 3 || error("usage: flux_audit.jl [--calibrate] <mech> <csv> <T1,T2> [t0_h t1_h]")
    mech_name, csv = String(argv[1]), String(argv[2])
    targets = String.(split(String(argv[3]), ","))
    t0h, t1h = length(argv) >= 5 ? (parse(Float64, argv[4]), parse(Float64, argv[5])) : (-Inf, Inf)

    # Family layout: mechanisms/<family>/<mech>.yaml (stems unique repo-wide)
    src = let base = joinpath(@__DIR__, "..", "..", "mechanisms")
        hit = joinpath(base, mech_name * ".yaml")
        if !isfile(hit)
            for d in readdir(base)
                p = joinpath(base, d, mech_name * ".yaml")
                isfile(p) && (hit = p; break)
            end
        end
        isfile(hit) || error("flux_audit: no mechanism $mech_name.yaml under $base")
        hit
    end
    mech = ChemMechSim.load_mechanism(src;
                                      rate_type_handlers = wrf_chem_handlers())
    jpath = occursin("diurnal", csv) ? "photolysis_j_diurnal.csv" : "photolysis_j.csv"
    jtimes, jtable = load_jtable(joinpath(@__DIR__, "..", "data", jpath))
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
