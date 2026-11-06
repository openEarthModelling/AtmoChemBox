# GEOS-Chem het freeze — pinned-state per-row HET rate dump (the deplete
# residual diagnostic, 2026-11-03; the Julia half of the pair whose KPP
# half is kpp_reference_box/gas_box/t0_hetrow_dump.F90).
#
#   julia --project=<ChemMechSim> julia_runner/drivers/het_row_dump.jl \
#         <mech-name> <ic_het_kpp.csv> <educt_pin_kpp.csv> <box_states.csv> <out_dir>
#
# Evaluates the DEPLETED-RUN scenario closure — the exact (t, c) -> sc
# the deplete solve's refresh layer evaluated per 60 s tick (diurnal
# base + the so2mp/statechain overrides + live educt_conc) — at the SAME
# states the KPP dump consumed (state 0 = IC + the 6 aerosol pins at t=0;
# states 1..N = every KPP box_states.csv row at its own t, name-indexed,
# CGS molec/cm3 as written), and archives per het row the pure-CGS
# Fortran-reference row rate geos_chem_het_k(kin, sc, c) — the identical
# quantity KPP's RCONST(i) carries for these rows (the second
# Update_RCONST, post-chain).
#
# Outputs (out_dir):
#   julia_hetrow_rates.csv   t_s + one column per het row, j_<Fortran
#                            function name> (the KPP side's r_<RCONST i>
#                            columns are matched to these by extracting
#                            the function names from gckpp_Rates.F90)
#   julia_hetrow_inputs.csv  t_s + the timeline-named State_Het columns
#                            of the EFFECTIVE scenario (post statechain +
#                            live educts) — the derived-vs-prescribed
#                            input table (frozen Bool gates / halide
#                            composition literals vs KPP's live-derived
#                            members)
#   julia_hetrow_rows.csv    row metadata: yaml reaction index, function
#                            name, family, second-order/state educt,
#                            K_MT index — the match table for the diff
#
# Read-compute-write only (no solve).  Mech load is heavy -> srun with
# explicit --threads/--mem.

# Library includes (2026-11-05 driver extraction: previously included
# het_box.jl as a library for the scenario machinery — that machinery now
# lives in the GEOS_Chem_Het scenarios shard (state/scenarios.jl), so this driver includes the
# modules directly).
include(joinpath(@__DIR__, "..", "src", "Photolysis.jl"))
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "GEOS_Chem_Gas.jl"))
using .GEOS_Chem_Gas          # geos_chem_gas_handlers + Photolysis (re-exported)
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "GEOS_Chem_Het.jl"))
using .GEOS_Chem_Het          # scenario machine + het laws + KPP timeline table
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "host.jl"))  # het_box_handlers
include(joinpath(@__DIR__, "..", "src", "BoxCore.jl"))
using .BoxCore            # load_and_lower / find_mech_yaml / load_solar
using Printf

const MECH_NAME = ARGS[1]
const IC_CSV = ARGS[2]
const PIN_CSV = ARGS[3]
const BS_CSV = ARGS[4]
const OUT_DIR = ARGS[5]
mkpath(OUT_DIR)

println("loading $(MECH_NAME).yaml ...")
t_low = @elapsed lb = load_and_lower(find_mech_yaml(MECH_NAME);
                                     rate_handlers = het_box_handlers(),
                                     photo_type = Photolysis,
                                     het_type = Union{GEOS_Chem_HetUptake, GEOS_Chem_KMT,
                                                      GEOS_Chem_KCld, GEOS_Chem_So2MP,
                                                      GEOS_Chem_CloudMDL})
@printf("  %d species, %d reactions (%d het rows); lowered in %.1f s\n",
        length(lb.mech.species), length(lb.mech.reactions), length(lb.hets), t_low)

# —— the deplete-run scenario closure (diurnal base + QL; the named
#    deplete_scenario constructor lives in GEOS_Chem_Het state/scenarios.jl,
#    driver-kit refactor C1 2026-11-05 — statechain + live educts; the five
#    SO2uptkBy* γ's derive per tick via statechain segment ⑥, fix ②
#    2026-11-04) ——————————————————————————————————————————————————————————
base_scen = with_overrides(prescribed_scenario(); QL = 1.0e-6)
suncos = load_solar(joinpath(@__DIR__, "..", "data"), "diurnal", MECH_NAME)
base_at = scenario_fun(base_scen, suncos)
scenario = deplete_scenario(base_at)

# —— states: KPP's exact inputs (byte-identical to what the Fortran dump
#    read) — state 0 = IC + 6 aerosol pins; states 1..N = box rows ——
# (KPP box_states values are ES13.6: gfortran drops the 'E' when the
#  3-digit exponent does not fit w=13, e.g. "6.429040-100" — Fortran
#  list-directed INPUT accepts that form, so restore the E for Julia)
_parse_f64(s) = begin
    t = String(strip(s))
    v = tryparse(Float64, t)
    v !== nothing && return v
    parse(Float64, replace(t, r"([+-]?\d*\.?\d+)([+-]\d{2,})$" => s"\1E\2"))
end
read_name_value(path) = begin
    d = Dict{String,Float64}()
    for (i, ln) in enumerate(eachline(path))
        i == 1 && continue  # header
        parts = split(ln, ',')
        length(parts) >= 3 || continue
        d[String(strip(parts[2]))] = _parse_f64(parts[3])
    end
    d
end
c0 = read_name_value(IC_CSV)
for (k, v) in read_name_value(PIN_CSV)
    k in ("HCl", "HBr", "H2O") && continue  # released (hetd classification)
    c0[k] = v
end
bs_lines = readlines(BS_CSV)
bs_names = String.(strip.(split(bs_lines[1], ',')))
bs_tcol = findfirst(==("t_s"), bs_names)
bs_t = Float64[]
bs_rows = Vector{Dict{String,Float64}}()
for ln in bs_lines[2:end]
    parts = split(ln, ',')
    push!(bs_t, _parse_f64(parts[bs_tcol]))
    push!(bs_rows, Dict(bs_names[i] => _parse_f64(parts[i])
                        for i in eachindex(bs_names) if i != bs_tcol))
end
@printf("  states: 1 pin@t0 + %d box rows\n", length(bs_rows))

# —— row metadata (match table) ——
rows_io = open(joinpath(OUT_DIR, "julia_hetrow_rows.csv"), "w")
println(rows_io, "yaml_index,function,family,second_order_educt,kmt_index")
for h in lb.hets
    kin = h.kin
    fam = kin isa GEOS_Chem_HetUptake ? "uptake" :
          kin isa GEOS_Chem_KMT ? "kmt" :
          kin isa GEOS_Chem_KCld ? "kcld" :
          kin isa GEOS_Chem_So2MP ? "so2mp" : "cloudmdl"
    ed = kin isa GEOS_Chem_HetUptake ?
         (kin.second_order === nothing ? (kin.state_second_order === nothing ? "" : kin.state_second_order * "(state)") :
          kin.second_order) :
         kin isa GEOS_Chem_KMT ? kin.educt : ""
    kmti = kin isa GEOS_Chem_KMT ? kin.index : ""
    println(rows_io, h.j, ",", kin.function_name, ",", fam, ",", ed, ",", kmti)
end
close(rows_io)

fnames = String[h.kin.function_name for h in lb.hets]
# Duplicated function names (the iodine IuptkBy*1stOrd families, K_MT ×6,
# K_CLD ×6) are VALUE-IDENTICAL across occurrences on both sides when the
# call is Func(State_Het) (no row-specific arguments); the array-backed
# K_MT(i)/K_CLD(i) occur in index order on both sides (KMT rows yaml_index
# 1..6 == kmt_index 1..6; GEOS_Chem_KCld rows are K_CLD(1..6) in YAML order —
# the export block asserts both).  Column key = (function, occurrence),
# the KPP side built the same way in RCONST-index order by the diff.
occ = Dict{String,Int}()
cols = map(fnames) do f
    occ[f] = get(occ, f, 0) + 1
    occ[f] == 1 ? f : f * "__" * string(occ[f])
end

# —— the dump loop ——
rates_io = open(joinpath(OUT_DIR, "julia_hetrow_rates.csv"), "w")
println(rates_io, join(vcat(["t_s"], ["j_" * f for f in cols]), ","))
inputs_io = open(joinpath(OUT_DIR, "julia_hetrow_inputs.csv"), "w")
println(inputs_io, join(vcat(["t_s"],
        collect(first.(GEOS_Chem_Het.KPP_STATEHET_COLS))), ","))

dump_state(t, c) = begin
    sc = scenario(t, c)
    print(rates_io, t)
    for h in lb.hets
        print(rates_io, ",", geos_chem_het_k(h.kin, sc, c))
    end
    println(rates_io)
    print(inputs_io, t)
    for (_, f, i) in GEOS_Chem_Het.KPP_STATEHET_COLS
        print(inputs_io, ",", GEOS_Chem_Het._kpp_statehet_val(sc, f, i))
    end
    println(inputs_io)
    return nothing
end

dump_state(0.0, c0)
for (t, c) in zip(bs_t, bs_rows)
    dump_state(t, c)
end
close(rates_io)
close(inputs_io)
println("HETROW DUMP COMPLETE: ", length(bs_rows) + 1, " states -> ",
        joinpath(OUT_DIR, "julia_hetrow_{rates,inputs,rows}.csv"))
