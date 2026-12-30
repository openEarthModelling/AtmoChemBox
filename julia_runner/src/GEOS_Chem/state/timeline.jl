_kpp_statehet_val(sc::HetScenario, f::Symbol, i::Int) =
    i == 0 ? Float64(getproperty(sc, f)) : getproperty(sc, f)[i]

"""Derived header (prefix + State_Het table + K fallback) — must equal the
KPP_TIMELINE_HEADER literal (drift = the table and the literal diverged)."""
_kpp_derived_header() = join(vcat(["t_s", "suncos", "relhum", "temp", "numden",
                                   "h2o"],
                                  collect(first.(KPP_STATEHET_COLS)),
                                  ["k_cld_1", "k_cld_2", "k_cld_3", "k_cld_4",
                                   "k_cld_5", "k_cld_6", "k_mdl"]), ",")

"""Append one timeline row.  Monotonic-tick guard: the explicit t=0 dump,
the per-tick callback rows and the explicit final t_end row bookend the
grid exactly once each (a repeated/zero-length callback step must not
double-dump)."""
function write_timeline!(io, last_t::Base.RefValue{Float64}, t::Float64,
                       sc::HetScenario, c::Dict{String,Float64},
                       h2o_cgs::Float64, kclds, mdl_kin, rate)
    t <= last_t[] && return nothing
    last_t[] = t
    print(io, repr(round(Int, t)), ',', sc.SUNCOS, ',', sc.RELHUM, ',',
          sc.T, ',', sc.NUMDEN, ',', h2o_cgs)
    for (_, f, i) in KPP_STATEHET_COLS
        print(io, ',', _kpp_statehet_val(sc, f, i))
    end
    for kin in kclds
        print(io, ',', rate(kin, sc, c))
    end
    println(io, ',', rate(mdl_kin, sc, c))
    return nothing
end
