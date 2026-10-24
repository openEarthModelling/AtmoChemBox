# WRF-Chem converted-mechanism box model driver (self-contained; lives in the
# kpp-cantera-converter_geoschem repository).
#
#   julia --project=<ChemMechSim> julia/wrf_box.jl <mech-name> [days] [solver]
#
# <mech-name> selects julia/mechanisms/<name>.yaml — converted from the WRF-Chem KPP
# sources by this repository's converter (parsers/rate_registry/wrf.py) and loaded
# through load_mechanism's rate_type_handlers with the WrfRates module (this folder).
#
# Photolysis: julia/photolysis_j.json maps WRF `Pj_*` channel names to J values [s⁻¹]
# produced by scripts/tuv_photolysis.py (TUV-x via the musica package). Each
# wrf-photolysis reaction's k_{j}_A parameter is set to min(cap, Σ scale·J).
#
# Scenario (documented inputs, NOT mechanism data):
#   * T = 298 K isothermal, P = 101325 Pa (mode :kinetic — T is a parameter, no EOS);
#   * frozen photolysis from the TUV-x table (noon);
#   * M = total air and H2O are fixed-abundance states (the WRF #DEFFIX convention);
#     the water-dependent rates (wrf-usr9, wrf-ho2ho2-h2o) read [H2O] from the state —
#     this is the external-environment input those rate laws require;
#   * Keff/Keff2/vbs_yield read the NUME/DEN NOx-branching tally species.

using ChemMechSim
using ModelingToolkit
using ModelingToolkit: getname, parameters
using OrdinaryDiffEq
using SciMLBase
using Printf

# —— scenario constants ————————————————————————————————————————————————
const T0    = 298.0        # K
const P0    = 101325.0     # Pa
const R_GAS = 8.314        # J/(mol·K)
const C_AIR = P0 / (R_GAS * T0)   # total air [mol/m³] ≈ 40.9
const H2O_MOLFRAC = 1.2e-2        # ≈ RH 40% at 298 K

# Initial conditions in mole fractions; unlisted species start at exactly 0.0
# (a FULL u0 is mandatory — partial u0 leaves arbitrary values, see mcm_box.jl).
# The WRF fixed total-air species M is renamed to AIR by the converter (Cantera
# reserves the M token for third bodies).
const PPB = 1.0e-9
const PPM = 1.0e-6
const X_INIT_COMMON = Dict{String,Float64}(
    "AIR" => 1.0, "H2O" => H2O_MOLFRAC,
    "CH4" => 1.8 * PPM, "CO" => 150 * PPB, "O3" => 40 * PPB,
    "NO" => 0.5 * PPB, "NO2" => 2.0 * PPB, "H2O2" => 1.0 * PPB,
    "HCHO" => 1.0 * PPB, "HNO3" => 0.5 * PPB, "HCOOH" => 0.2 * PPB,
)
const X_INIT = Dict{String,Dict{String,Float64}}(
    "nmhc9" => merge(X_INIT_COMMON, Dict{String,Float64}(
        "ISOP" => 2.0 * PPB, "C2H6" => 2.0 * PPB, "C3H8" => 1.0 * PPB,
        "C2H4" => 0.5 * PPB, "C3H6" => 0.3 * PPB, "C4H10" => 0.5 * PPB,
        "MeOH" => 1.0 * PPB, "ACET" => 1.0 * PPB, "MEK" => 0.3 * PPB)),
    "cbmz_bb" => merge(X_INIT_COMMON, Dict{String,Float64}(
        "ISOP" => 2.0 * PPB, "ETH" => 0.5 * PPB, "OLE" => 0.3 * PPB,
        "PAR" => 20.0 * PPB, "TOL" => 1.0 * PPB, "XYL" => 0.7 * PPB,
        "ALD2" => 0.5 * PPB, "HCHO" => 2.0 * PPB, "MeOH" => 1.0 * PPB)),
    "racm" => merge(X_INIT_COMMON, Dict{String,Float64}(
        "ISOP" => 2.0 * PPB, "ETH" => 0.5 * PPB, "ETE" => 0.3 * PPB,
        "HC3" => 5.0 * PPB, "HC5" => 5.0 * PPB, "HC8" => 1.0 * PPB,
        "TOL" => 1.0 * PPB, "XYL" => 0.7 * PPB, "ALD" => 0.5 * PPB,
        "KET" => 0.5 * PPB, "MEOH" => 1.0 * PPB)),
    "mozart_mosaic_4bin" => merge(X_INIT_COMMON, Dict{String,Float64}(
        "ISOP" => 2.0 * PPB, "C2H6" => 2.0 * PPB, "C3H8" => 1.0 * PPB,
        "C2H4" => 0.5 * PPB, "C3H6" => 0.3 * PPB, "APIN" => 0.3 * PPB,
        "LIMON" => 0.1 * PPB, "MEK" => 0.3 * PPB, "CH3COCH3" => 1.0 * PPB,
        "BIGENE" => 0.2 * PPB, "BENZ" => 0.3 * PPB, "TOLUENE" => 1.0 * PPB)),
    "mozart_mosaic_4bin_aq" => Dict{String,Float64}(),   # falls back to common below
    "saprc99_mosaic_4bin_vbs2" => merge(X_INIT_COMMON, Dict{String,Float64}(
        "ISOPRENE" => 2.0 * PPB, "ETHENE" => 0.5 * PPB, "ALK1" => 5.0 * PPB,
        "ALK2" => 2.0 * PPB, "ALK3" => 1.0 * PPB, "ALK4" => 0.5 * PPB,
        "ALK5" => 0.2 * PPB, "OLE1" => 0.3 * PPB, "OLE2" => 0.2 * PPB,
        "ARO1" => 0.5 * PPB, "ARO2" => 0.3 * PPB, "TERP" => 0.2 * PPB,
        "SESQ" => 0.05 * PPB, "MEOH" => 1.0 * PPB)),
)

# —— driver ———————————————————————————————————————————————————————————————
if abspath(PROGRAM_FILE) == @__FILE__
    usage = "usage: julia --project=<ChemMechSim> julia/wrf_box.jl <mech-name> [days] [solver]"
    isempty(ARGS) && error(usage)
    const MECH_NAME = ARGS[1]
    const DAYS = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 2.0
    const T_END = DAYS * 86400.0
    const SOLVER = length(ARGS) >= 3 ? ARGS[3] : "rodas5p"
    const SRC = joinpath(@__DIR__, "mechanisms", MECH_NAME * ".yaml")
    isfile(SRC) || error("wrf_box: no converted mechanism at $SRC")
    const OUTDIR = joinpath(@__DIR__, "output", MECH_NAME)
    mkpath(OUTDIR)

    # WrfRates: the standalone extension module (this repository).
    include(joinpath(@__DIR__, "WrfRates.jl"))
    using .WrfRates

    # Photolysis J table: TUV-x output via scripts/tuv_photolysis.py. The table is a
    # flat {"channel": value} JSON — parsed with a regex to avoid a JSON dependency
    # in the ChemMechSim project environment.
    const JFILE = joinpath(@__DIR__, "photolysis_j.json")
    isfile(JFILE) || error("wrf_box: no photolysis table at $JFILE — run scripts/tuv_photolysis.py first")
    const JTABLE = Dict{String,Float64}()
    for m in eachmatch(r"\"([^\"]+)\"\s*:\s*(-?[0-9.]+(?:[eE][+-]?[0-9]+)?)", read(JFILE, String))
        JTABLE[String(m.captures[1])] = parse(Float64, String(m.captures[2]))
    end
    isempty(JTABLE) && error("wrf_box: empty photolysis table at $JFILE")

    println("loading ", basename(SRC), " ...")
    mech = load_mechanism(SRC; rate_type_handlers = wrf_rate_handlers())
    @printf("  %d species, %d reactions\n", length(mech.species), length(mech.reactions))

    # Photolysis inventory: every channel must have a scenario J value.
    photos = [(j = j, kin = rx.kinetics) for (j, rx) in enumerate(mech.reactions)
              if rx.kinetics isa WrfRates.WrfPhotolysis]
    missing_ch = String[]
    for ph in photos, (ch, _) in ph.kin.channels
        haskey(JTABLE, ch) || push!(missing_ch, ch)
    end
    isempty(missing_ch) ||
        error("wrf_box: no TUV-x J value for channels: ", join(unique(missing_ch), ", "),
              " — extend scripts/tuv_photolysis.py's channel map")

    # Lower (checks=false: the MTK unit validator cannot fold large atmospheric
    # mechanisms in reasonable time — same rationale as mcm_box.jl).
    t_low = @elapsed r = BatchReactor(mech; mode = :kinetic, checks = false)
    @printf("  lowered in %.1f s (peak %.2f GiB)\n", t_low, Sys.maxrss() / 2^30)
    sys = extract_system(r)
    ps = parameters(sys)
    pindex = Dict(String(getname(p)) => p for p in ps)
    Tparam = pindex["T"]

    # Full explicit u0 over the species that SURVIVED mtkcompile: inert placeholder
    # species with no reactions (e.g. saprc's zero-rate PCG bins) are structurally
    # eliminated and appear only as constants — their initial value is irrelevant.
    xinit = haskey(X_INIT, MECH_NAME) && !isempty(X_INIT[MECH_NAME]) ? X_INIT[MECH_NAME] :
            merge(X_INIT_COMMON, Dict{String,Float64}("ISOP" => 2.0 * PPB))
    sysnames = Set(String.(getname.(unknowns(sys))))
    skipped = count(sp -> String(sp.name) ∉ sysnames, mech.species)
    skipped > 0 && @printf("  note: %d mechanism species were eliminated by structural simplification\n", skipped)
    u0 = Dict{String,Float64}(String(sp.name) => get(xinit, String(sp.name), 0.0) * C_AIR
                              for sp in mech.species if String(sp.name) in sysnames)

    # Photolysis parameters: k_{j}_A = min(cap, Σ scale·J), frozen; verify the handler
    # default is 0 (no J data in the KPP tree) before overwriting.
    KSET = Any[]
    t0 = @elapsed for ph in photos
        name = "k_$(ph.j)_A"
        haskey(pindex, name) ||
            error("wrf_box: no parameter $name — reaction/parameter index contract broke")
        sym = pindex[name]
        iszero(ModelingToolkit.getdefault(sym)) ||
            error("wrf_box: $name default should be 0 (no J data in KPP), got ",
                  ModelingToolkit.getdefault(sym))
        jval = 0.0
        for (ch, scale) in ph.kin.channels
            jval += scale * JTABLE[ch]
        end
        if !isnan(ph.kin.cap)
            jval = min(jval, ph.kin.cap)
        end
        # symbolic parameter (build_problem is bypassed below; MTK's ODEProblem takes
        # the combined u0+params map as a Dict — a many-entry Vector{Pair} with Any
        # keys fails its operating-point dispatch)
        push!(KSET, sym => jval)
    end
    @printf("  %d photolysis reactions set from the TUV-x J table (%.1f s)\n",
            length(KSET), t0)

    # Direct problem construction (self-contained; no ChemMechSim core edits):
    # MTK's ODEProblem requires the operating point as a symbolic MAP.
    byname = Dict(String(getname(u)) => u for u in unknowns(sys))
    pairs = vcat([byname[k] => v for (k, v) in u0], [Tparam => T0], KSET)
    prob = SciMLBase.ODEProblem(sys, Dict(pairs), (0.0, T_END))
    solver = SOLVER == "fbdf" ? FBDF() :
             SOLVER == "qndf" ? QNDF() :
             SOLVER == "rosenbrock23" ? Rosenbrock23() :
             SOLVER == "tsit5" ? Tsit5() :
             SOLVER == "rodas5p" ? Rodas5P() :
             error("wrf_box: unknown solver '$SOLVER' (rodas5p|fbdf|qndf|rosenbrock23|tsit5)")
    println("solving $(DAYS) days with $SOLVER ...")
    # Tolerances follow the mcm_box frozen-mode policy: radical night troughs sit at
    # ~1e-17 mol/m³, so abstol must be far below 1e-12 or the solver freely overshoots
    # trace species negative (and log10(Pr<0) would NaN the falloff laws).
    t_sol = @elapsed sol = solve(prob, solver; reltol = 1e-6, abstol = 1e-12,
                                 saveat = 1800.0, maxiters = 10^7)
    SciMLBase.successful_retcode(sol) || error("wrf_box: solve failed: ", sol.retcode)
    @printf("  solved in %.1f s\n", t_sol)

    # —— summary + export ————————————————————————————————————————————————
    sidx = Dict(String(getname(u)) => i for (i, u) in enumerate(unknowns(sys)))
    conc_to_molec(x) = x * 6.02214076e17          # mol/m³ → molec/cm³
    println("\n—— box summary (molec/cm³) ——")
    watch = intersect(["O3", "NO", "NO2", "OH", "HO2", "ISOP", "HCHO", "H2O2", "PAN"],
                      collect(keys(sidx)))
    println(rpad("species", 10), rpad("t=0", 12), rpad("t=12h", 12), rpad("t=end", 12))
    for name in watch
        v = [conc_to_molec(sol(t; idxs = sidx[name])) for t in (0.0, min(43200, T_END), T_END)]
        println(rpad(name, 10), rpad(@sprintf("%.3e", v[1]), 12),
                rpad(@sprintf("%.3e", v[2]), 12), rpad(@sprintf("%.3e", v[3]), 12))
    end

    csv = joinpath(OUTDIR, "box_states.csv")
    open(csv, "w") do io
        names = String.(getname.(unknowns(sys)))
        println(io, "t_s,", join(names, ","))
        for (k, t) in enumerate(sol.t)
            vals = String[@sprintf("%.6e", v) for v in sol.u[k]]
            println(io, @sprintf("%.1f", t), ",", join(vals, ","))
        end
    end
    println("\nstates written to ", csv)
end
