# julia_runner/test_geos_rates.jl — golden tests for the six GEOS-Chem custom-rate
# classes hosted by julia_runner/src/GEOS_Chem/GEOS_Chem_Gas.jl (mechanism geoschem_fullchem_tuvx).
#
# Run (Slurm):
#   srun -c 8 --mem=16G julia --threads 8 \
#        --project=/home/zhangfan/Project/20260529_ChemSim/ChemMechSim.jl \
#        julia_runner/test_geos_rates.jl
#
# Independence contract (mirrors julia_runner/test_wrf_rate_types.jl and
# julia_runner/test_mcm_tuvx_rates.jl): every reference formula below is a
# transcription of the ORIGINAL FORTRAN —
# origin_mechanisms/geoschem_14.5.0/fullchem_RateLawFuncs.F90 (CGS: TEMP, NUMDEN, H2O)
# — written from the Fortran source, never by calling GEOS_Chem_Gas.  Two layers:
#
#   * sweep    — every gc-* row of the frozen YAML, read as raw YAML dicts
#                (YAML.jl), evaluated at pinned states against geos_chem_k on the
#                LOADED structs: T ∈ {200, 250, 298.15, 320} K, bath [M] ∈
#                {0, 2.46e19} molec/cm3, [H2O] ∈ {0, 1e17, 3.9e17} for
#                gc-ho2ho2, plus T = 150 K on the T-only classes (fires the
#                clamp-num branches of GLYCOH/HACOH and the TUNPLUS max(.,0)).
#   * anchors  — the hand-copied KPP literals from fullchem_gas.eqn evaluated
#                through the same Fortran transcriptions, validating the
#                registry extraction end-to-end: the pre-folded GC_NIT/GC_ALK
#                low limit 2e-22·exp(n), the GC_RO2NO fold
#                1.94e-22·exp(0.97·a1), the pre-expanded GC_PAN N key
#                (0.75 − 1.27·log10(Fc)), and the 0.67 scale on GC_PAN_abab.
#
# Tolerance: rtol 1e-12 with an absolute floor of 1e-12 (canonical SI).  The
# floor absorbs (i) GEOS_Chem_Gas' Pr floor 1e-30 artifact at [M] = 0 — the
# Fortran transcription gives exactly 0 there while GEOS_Chem_Gas returns
# high·1e-30·Fc^… ≤ 6e-14 SI for the largest high-A (GC_PAN_abab 1.9e17 s^-1)
# — and (ii) the GC_PAN_abab T = 200 K column where the physical k itself is
# ~5e-14 s^-1.  Everything else compares at strict relative 1e-12.

# Both-families session shape (the worker's 2026-11-06 preload contract): the
# shared photolysis core first, then WRF_Chem AND GEOS_Chem_Gas side by side —
# one type identity per session. The three-body fallback equivalence testset
# at the bottom needs wrf_chem_handlers() from WRF_Chem.
include(joinpath(@__DIR__, "..", "src", "Photolysis.jl"))
include(joinpath(@__DIR__, "..", "src", "WRF_Chem", "WRF_Chem.jl"))
using .WRF_Chem
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "GEOS_Chem_Gas.jl"))
using .GEOS_Chem_Gas
using ChemMechSim
using YAML
using Test

# wrf_box.jl top-level definitions (scenario constants + X_INIT); its driver
# block is @__FILE__-guarded so include() defines X_INIT and nothing else.
include(joinpath(@__DIR__, "..", "drivers", "wrf_box.jl"))

const SRC   = joinpath(@__DIR__, "..", "..", "mechanisms", "geoschem_14.5.0", "geoschem_fullchem_tuvx.yaml")
const XCONV = 6.02214076e17          # N_A/1e6: k_CGS·X^(order-1) -> SI (m3/mol/s)
const M_CGS = 2.46e19                # bath [M], molec/cm3
const TS        = (200.0, 250.0, 298.15, 320.0)
const TS_CLAMP  = (150.0, 200.0, 250.0, 298.15, 320.0)   # 150 K fires clamps

println("loading ", basename(SRC), " ...")
const MECH  = load_mechanism(SRC; rate_type_handlers = geos_chem_gas_handlers())
const YROWS = YAML.load_file(SRC)["reactions"]
@assert length(YROWS) == length(MECH.reactions)

const SPECIES_NAMES = Set(String(sp.name) for sp in MECH.species)

yf(r, k)    = Float64(r[k])
yf(r, k, d) = haskey(r, k) ? Float64(r[k]) : d
order(r)    = Int(r["order"])
toSI(kcgs, r) = kcgs * XCONV^(order(r) - 1)

# check counter + max strict-relative error over comparisons with |ref| > atol
const NCHECK = Ref(0)
const MAXREL = Ref(0.0)
const NZERO  = Ref(0)    # ref == 0 columns (Pr-floor at M=0, or clamped rows)

function kcheck(label::String, got::Float64, ref::Float64;
                rtol::Float64 = 1.0e-12, atol::Float64 = 1.0e-12)
    NCHECK[] += 1
    isfinite(got) || @error "non-finite k" label got ref
    @test isfinite(got)
    if ref == 0.0
        NZERO[] += 1
        ok = abs(got) <= atol          # M = 0 Pr-floor artifact / clamped zero
        ok || @error "golden mismatch (ref == 0)" label got
        @test ok
        return
    end
    ok = abs(got - ref) <= max(rtol * abs(ref), atol)
    ok || @error "golden mismatch" label got ref
    @test ok
    abs(ref) > atol &&
        (MAXREL[] = max(MAXREL[], abs(got - ref) / abs(ref)))
    return
end

# locate a YAML row / loaded kinetics pair: equation prefix + kinetics type,
# exactly one hit (loader appends reactions 1:1 in YAML file order).
function locate(prefix::String, ::Type{T}) where {T}
    hits = Int[]
    for (i, r) in enumerate(YROWS)
        startswith(String(r["equation"]), prefix) &&
            MECH.reactions[i].kinetics isa T && push!(hits, i)
    end
    length(hits) == 1 ||
        error("locator \"$prefix\" ($(string(T))): $(length(hits)) hits")
    return MECH.reactions[hits[1]].kinetics
end
yrow(prefix::String) = begin
    hits = [r for r in YROWS if startswith(String(r["equation"]), prefix)]
    length(hits) == 1 || error("yaml locator \"$prefix\": $(length(hits)) hits")
    return hits[1]
end

# ============================================================================
# Reference implementations — verbatim transcriptions of
# origin_mechanisms/geoschem_14.5.0/fullchem_RateLawFuncs.F90 (CGS: TEMP, NUMDEN,
# H2O).  NOTHING below calls GEOS_Chem_Gas.
# ============================================================================

# GCJPLPR_aa (F90 ~662-666), _aba (~694-698), _abab (~736-740), _abcabc
# (~776-782) share this tail (N hardcoded to 1 in the Fortran):
#     xyrat = rlow/rhigh;  blog = LOG10(xyrat);  fexp = 1/(1 + blog^2)
#     k     = rlow * fv^fexp / (1 + xyrat)
function f_jplpr_tail(rlow::Float64, rhigh::Float64, fv::Float64)
    xyrat = rlow / rhigh
    blog  = log10(xyrat)
    fexp  = 1.0 / (1.0 + blog * blog)
    return rlow * fv^fexp / (1.0 + xyrat)
end

f_gcjplpr_aa(a1, a2, fv, T, M) =
    f_jplpr_tail(a1 * M, a2, fv)
f_gcjplpr_aba(a1, b1, a2, fv, T, M) =
    f_jplpr_tail(a1 * (300.0 / T)^b1 * M, a2, fv)
f_gcjplpr_abab(a1, b1, a2, b2, fv, T, M) =
    f_jplpr_tail(a1 * (300.0 / T)^b1 * M, a2 * (300.0 / T)^b2, fv)
f_gcjplpr_abcabc(a1, b1, c1, a2, b2, c2, fv, T, M) =
    f_jplpr_tail(a1 * (300.0 / T)^b1 * exp(c1 / T) * M,
                 a2 * (300.0 / T)^b2 * exp(c2 / T), fv)

# GC_PAN_abab (F90 ~234-240) / GC_PAN_acac (~257-263): the N key of the
# Atkinson broadening is written out as nc = 0.75 - 1.27*LOG10(cf).
function f_pan_tail(k0::Float64, k1::Float64, cf::Float64)
    kr = k0 / k1
    nc = 0.75 - 1.27 * log10(cf)
    f  = 10.0^(log10(cf) / (1.0 + (log10(kr) / nc)^2))
    return k0 * k1 * f / (k0 + k1)
end
f_gc_pan_abab(a0, b0, a1, b1, cf, T, M) =
    f_pan_tail(a0 * exp(b0 / T) * M, a1 * exp(b1 / T), cf)
f_gc_pan_acac(a0, c0, a1, c1, cf, T, M) =
    f_pan_tail(a0 * (T / 300.0)^c0 * M, a1 * (T / 300.0)^c1, cf)

# GC_NIT (F90 ~290-299) / GC_ALK (~325-333): the low limit arrives pre-folded
# as 2e-22*EXP(n); branch selector k3 = k2/(k2+c0) (NIT) or c0/(k2+c0) (ALK);
# k = MAX(k4 * EXP(b0/TEMP) * k3, 0).
function f_gc_nitalk(a0, b0, c0, n, x0, y0, T, M, nit::Bool)
    k0 = 2.0e-22 * exp(n)
    k1 = 4.3e-1 * (T / 298.0)^(-8)
    k0 = k0 * M
    k1 = k0 / k1                                   # the Pr ratio
    k2 = (k0 / (1.0 + k1)) * 4.1e-1^(1.0 / (1.0 + log10(k1)^2))
    k3 = nit ? k2 / (k2 + c0) : c0 / (k2 + c0)
    k4 = a0 * (x0 - T * y0)
    k  = k4 * exp(b0 / T) * k3
    return max(k, 0.0)
end
f_gc_nit(a0, b0, c0, n, x0, y0, T, M) = f_gc_nitalk(a0, b0, c0, n, x0, y0, T, M, true)
f_gc_alk(a0, b0, c0, n, x0, y0, T, M) = f_gc_nitalk(a0, b0, c0, n, x0, y0, T, M, false)

# GC_RO2NO_A2/B2_aca (F90 ~573-581 / ~604-611): xxyn low limit arrives
# pre-folded as 1.94e-22*EXP(0.97*a1).
function f_gc_ro2no(a0, c0, a1, T, M, a2flag::Bool)
    k0     = a0 * exp(c0 / T)
    xxyn   = 1.94e-22 * exp(0.97 * a1) * M
    yyyn   = 0.826 * (300.0 / T)^8.1
    aaa    = log10(xxyn / yyyn)
    zzyn   = 1.0 / (1.0 + aaa * aaa)
    rarb   = (xxyn / (1.0 + xxyn / yyyn)) * 0.411^zzyn
    fyrno3 = rarb / (1.0 + rarb)
    return a2flag ? k0 * fyrno3 : k0 * (1.0 - fyrno3)
end
f_gc_ro2no_a2(a0, c0, a1, T, M) = f_gc_ro2no(a0, c0, a1, T, M, true)
f_gc_ro2no_b2(a0, c0, a1, T, M) = f_gc_ro2no(a0, c0, a1, T, M, false)

# GCJPLEQ_acabab (F90 ~636-639): k = GCJPLPR_abab(a1,b1,a2,b2,fv) / back.
f_gcjpleq(a0, c0, a1, b1, a2, b2, fv, T, M) =
    f_gcjplpr_abab(a1, b1, a2, b2, fv, T, M) / (a0 * exp(c0 / T))

# GCJPLAC_ababac (F90 ~786-791): activation vs termolecular association.
function f_gcjplac(a1, b1, a2, b2, a3, c3, fv, T, M)
    rlow  = a1 * (300.0 / T)^b1 * M
    rhigh = a2 * (300.0 / T)^b2
    xyrat = rlow / rhigh
    blog  = log10(xyrat)
    fexp  = 1.0 / (1.0 + blog * blog)
    k1    = rlow * fv^fexp / (1.0 + xyrat)
    k2    = a3 * exp(c3 / T)
    return k2 * (1.0 - k1 / rhigh)
end

# GC_EPO_a (F90 ~213-215): k1 = 1/(m1*M + 1); k = a1*EXP(e1/T)*k1.
f_gc_epo(a1, e1, m1, T, M) = a1 * exp(e1 / T) * (1.0 / (m1 * M + 1.0))

# GC_GLYXNO3_ac (F90 ~430-434): K = K1*([O2]+3.5e18)/(2[O2]+3.5e18).
f_gc_glyxno3(a0, c0, T, M) =
    (a0 * exp(c0 / T)) * (0.2095 * M + 3.5e18) / (2.0 * 0.2095 * M + 3.5e18)

# GC_DMSOH_acac (F90 ~414-415): (k0*M*0.2095)/(1 + k1*0.2095).
f_gc_dmsoh(a0, c0, a1, c1, T, M) =
    (a0 * exp(c0 / T) * M * 0.2095) / (1.0 + a1 * exp(c1 / T) * 0.2095)

# GC_ISO1/GC_ISO2 (F90 ~172-175 / ~190-193): X = k0/(k0+k1) competition with
# the 1e8/T^3 tunneling term; channels 1-c0 / c0.
function f_gc_isoX(a0, b0, c0, d0, e0, f0, g0, T, ch1::Bool)
    k0 = d0 * exp(e0 / T) * exp(1.0e8 / T^3)
    k1 = f0 * exp(g0 / T)
    k2 = c0 * k0 / (k0 + k1)
    return ch1 ? a0 * exp(b0 / T) * (1.0 - k2) : a0 * exp(b0 / T) * k2
end
f_gc_iso1(a0, b0, c0, d0, e0, f0, g0, T) = f_gc_isoX(a0, b0, c0, d0, e0, f0, g0, T, true)
f_gc_iso2(a0, b0, c0, d0, e0, f0, g0, T) = f_gc_isoX(a0, b0, c0, d0, e0, f0, g0, T, false)

# GC_TBRANCH_1_acac (F90 ~373-377): k = k0/(1 + k1), k1 verbatim a1*EXP(c1/T).
f_gc_tbranch(a0, c0, a1, c1, T) = a0 * exp(c0 / T) / (1.0 + a1 * exp(c1 / T))

# GC_GLYCOH_A/B_a (F90 ~449-453 / ~469-472): glyc_frac = MAX(1-11.0729*EXP(-T/73), 0)
f_gc_glycoh_a(a0, T) = a0 * max(1.0 - 11.0729 * exp(-T / 73.0), 0.0)
f_gc_glycoh_b(a0, T) = a0 * (1.0 - max(1.0 - 11.0729 * exp(-T / 73.0), 0.0))

# GC_HACOH_A/B_ac (F90 ~487-491 / ~507-510): same shape, 23.7 and 60 K.
f_gc_hacoh_a(a0, c0, T) = (a0 * exp(c0 / T)) * max(1.0 - 23.7 * exp(-T / 60.0), 0.0)
f_gc_hacoh_b(a0, c0, T) = (a0 * exp(c0 / T)) * (1.0 - max(1.0 - 23.7 * exp(-T / 60.0), 0.0))

# GC_HO2HO2_acac (F90 ~353-356): water enhancement hardcoded 1.4e-21 / 2200 K.
f_gc_ho2ho2(a0, c0, a1, c1, T, M, H2O) =
    (a0 * exp(c0 / T) + a1 * exp(c1 / T) * M) *
    (1.0 + 1.4e-21 * H2O * exp(2200.0 / T))

# TUNPLUS_abcde (F90 ~159-161).
f_tunplus(a0, b0, c0, d0, e0, T) =
    max(a0 * (d0 + T * e0) * exp(b0 / T) * exp(c0 / T^3), 0.0)

# ---- sweep reference: YAML row dict -> CGS k -------------------------------
# Reads the frozen YAML keys ONLY (plus the two hardcoded water constants for
# gc-ho2ho2, which are not YAML keys — they are constants in the Fortran).
function ref_k(r, T::Float64, M::Float64; H2O::Float64 = 0.0)
    t   = String(r["type"])
    fam = String(get(r, "family", ""))
    k = if t == "gc-troe-branch"
        if r["mode"] == "plain"
            if startswith(fam, "GCJPLPR")
                # YAML b = -(300/T exponent), YAML Ea = -(exp argument)
                rlow  = yf(r, "low-A") * (300.0 / T)^(-yf(r, "low-b")) *
                        exp(-yf(r, "low-Ea") / T) * M
                rhigh = yf(r, "high-A") * (300.0 / T)^(-yf(r, "high-b")) *
                        exp(-yf(r, "high-Ea") / T)
                f_jplpr_tail(rlow, rhigh, yf(r, "Fc"))
            elseif fam == "GC_PAN_abab"
                f_pan_tail(yf(r, "low-A") * exp(-yf(r, "low-Ea") / T) * M,
                           yf(r, "high-A") * exp(-yf(r, "high-Ea") / T), yf(r, "Fc"))
            elseif fam == "GC_PAN_acac"
                f_pan_tail(yf(r, "low-A") * (T / 300.0)^yf(r, "low-b") * M,
                           yf(r, "high-A") * (T / 300.0)^yf(r, "high-b"), yf(r, "Fc"))
            else
                error("unknown plain family $fam")
            end
        else  # branch
            if fam in ("GC_NIT", "GC_ALK")
                k0 = yf(r, "low-A") * M                        # 2e-22·exp(n)·M
                kd = yf(r, "high-A") * (T / yf(r, "high-Tref"))^yf(r, "high-b")  # 0.43·(T/298)^-8
                pr = k0 / kd
                k2 = (k0 / (1.0 + pr)) * yf(r, "Fc")^(1.0 / (1.0 + log10(pr)^2))
                D  = yf(r, "D")
                k3 = fam == "GC_NIT" ? k2 / (k2 + D) : D / (k2 + D)
                k4 = yf(r, "arr-A") * (yf(r, "arr-x0") - T * yf(r, "arr-y0"))
                max(k4 * exp(yf(r, "arr-c") / T) * k3, 0.0)
            elseif fam in ("GC_RO2NO_A2_aca", "GC_RO2NO_B2_aca")
                k0   = yf(r, "arr-A") * exp(yf(r, "arr-c") / T)
                xxyn = yf(r, "low-A") * M                      # 1.94e-22·exp(0.97·a1)·M
                yyyn = yf(r, "high-A") * (300.0 / T)^(-yf(r, "high-b"))
                aaa  = log10(xxyn / yyyn)
                zzyn = 1.0 / (1.0 + aaa * aaa)
                rarb = (xxyn / (1.0 + xxyn / yyyn)) * yf(r, "Fc")^zzyn
                fy   = rarb / (1.0 + rarb)
                fam == "GC_RO2NO_A2_aca" ? k0 * fy : k0 * (1.0 - fy)
            else
                error("unknown branch family $fam")
            end
        end
    elseif t == "gc-jpl"
        rlow  = yf(r, "low-A") * (300.0 / T)^(-yf(r, "low-b")) *
                exp(-yf(r, "low-Ea") / T) * M
        rhigh = yf(r, "high-A") * (300.0 / T)^(-yf(r, "high-b")) *
                exp(-yf(r, "high-Ea") / T)
        k1 = f_jplpr_tail(rlow, rhigh, yf(r, "Fc"))
        if r["mode"] == "eq"
            k1 / (yf(r, "back-A") * exp(yf(r, "back-c") / T))
        else
            yf(r, "act-A") * exp(yf(r, "act-c") / T) * (1.0 - k1 / rhigh)
        end
    elseif t == "gc-rational-M"
        # num = Σ num0·exp(num0c/T) + M·Σ num1·exp(num1c/T); den likewise
        # (slot values carry the per-family folding — see the anchors, which
        # verify them against the raw KPP literals).
        s(cs, es, hasM) = begin
            acc = 0.0
            haskey(r, cs) || return acc
            for i in eachindex(r[cs])
                acc += Float64(r[cs][i]) * exp(Float64(r[es][i]) / T)
            end
            hasM ? acc * M : acc
        end
        num = s("num0", "num0c", false) + s("num1", "num1c", true)
        den = s("den0", "den0d", false) + s("den1", "den1d", true)
        num / den
    elseif t == "gc-arr-mobius"
        Xf  = yf(r, "X-A") * exp(yf(r, "X-gamma") * T + yf(r, "X-delta") / T +
                                 yf(r, "X-eps") / T^3)
        num = yf(r, "u0") + yf(r, "u1") * Xf
        cl  = String(get(r, "clamp-num", ""))
        cl == "max0" && (num = max(num, 0.0))
        cl == "min1" && (num = min(num, 1.0))
        yf(r, "A") * exp(yf(r, "c") / T) * num / (yf(r, "v0") + yf(r, "v1") * Xf)
    elseif t == "gc-ho2ho2"
        (yf(r, "a0") * exp(yf(r, "c0") / T) + yf(r, "a1") * exp(yf(r, "c1") / T) * M) *
            (1.0 + 1.4e-21 * H2O * exp(2200.0 / T))
    elseif t == "gc-tunneling-plus"
        max(yf(r, "a0") * (yf(r, "d0") + T * yf(r, "e0")) * exp(yf(r, "b0") / T) *
            exp(yf(r, "c0") / T^3), 0.0)
    else
        error("ref_k: not a gc row ($t)")
    end
    return yf(r, "scale", 1.0) * k
end

# the rational-M reference is folded into ref_k above

# ============================================================================
# 1. census
# ============================================================================

@testset "census" begin
    @test length(MECH.species) == 357
    @test length(MECH.reactions) == 965
    counts = Dict{String,Int}()
    fams   = Dict{String,Int}()
    for rx in MECH.reactions
        t = last(split(string(typeof(rx.kinetics)), '.'))   # module-qualification-robust
        counts[t] = get(counts, t, 0) + 1
    end
    for r in YROWS
        haskey(r, "type") && r["type"] isa String || continue
        startswith(String(r["type"]), "gc-") || continue
        f = String(get(r, "family", "(")) * "|" * String(get(r, "mode", ""))
        fams[f] = get(fams, f, 0) + 1
    end
    # 2026-10-29 re-freeze (engine dialect chemmechsim): the 110 catalyst->
    # three-body conversions are gone — those rows are plain ElementaryArrhenius
    # with the catalyst kept on both sides; only the native O+O2+M row remains.
    want = Dict("ElementaryArrhenius" => 652, "ThirdBodyArrhenius" => 1,
                "Photolysis" => 177, "GcTroeBranch" => 95, "GcJpl" => 13,
                "GcRationalM" => 14, "GcArrMobius" => 10, "GcHo2ho2" => 1,
                "GcTunnelingPlus" => 2)
    for k in sort(collect(keys(want)))
        @test get(counts, k, -1) == want[k]
    end
    @test isempty(setdiff(Set(keys(counts)), Set(keys(want))))
    # family splits (the stage-2 contract)
    @test get(fams, "GC_NIT|branch", 0) == 21
    @test get(fams, "GC_ALK|branch", 0) == 21
    @test get(fams, "GC_RO2NO_A2_aca|branch", 0) == 6
    @test get(fams, "GC_RO2NO_B2_aca|branch", 0) == 6
    @test get(fams, "GCJPLPR_aa|plain", 0) == 1
    @test get(fams, "GCJPLPR_aba|plain", 0) == 7
    @test get(fams, "GCJPLPR_abab|plain", 0) == 24
    @test get(fams, "GCJPLPR_abcabc|plain", 0) == 3
    @test get(fams, "GC_PAN_abab|plain", 0) == 2
    @test get(fams, "GC_PAN_acac|plain", 0) == 4
    @test get(fams, "GCJPLEQ_acabab|eq", 0) == 9
    @test get(fams, "GCJPLAC_ababac|ac", 0) == 4
    @test get(fams, "GC_EPO_a|", 0) == 12
    @test get(fams, "GC_GLYXNO3_ac|", 0) == 1
    @test get(fams, "GC_DMSOH_acac|", 0) == 1
    @test sum(values(fams)) == 135
    # YAML row i <-> reactions[i] (kinetics type agrees on every gc row)
    tmap = Dict("gc-troe-branch" => GcTroeBranch, "gc-jpl" => GcJpl,
                "gc-rational-M" => GcRationalM, "gc-arr-mobius" => GcArrMobius,
                "gc-ho2ho2" => GcHo2ho2, "gc-tunneling-plus" => GcTunnelingPlus,
                "wrf-photolysis" => Photolysis)
    for (i, r) in enumerate(YROWS)
        haskey(r, "type") && r["type"] isa String && haskey(tmap, String(r["type"])) ||
            continue
        @test MECH.reactions[i].kinetics isa tmap[String(r["type"])]
    end
end

# ============================================================================
# 2. golden sweep — all 135 gc rows vs the Fortran transcription
# ============================================================================

@testset "golden sweep (all gc rows, pinned T/[M]/[H2O])" begin
    nsweep = 0
    for (i, r) in enumerate(YROWS)
        t = get(r, "type", nothing)
        (t isa String && startswith(String(t), "gc-")) || continue
        kin = MECH.reactions[i].kinetics
        eq  = String(r["equation"])
        if t in ("gc-troe-branch", "gc-jpl")
            for T in TS, Mcg in (0.0, M_CGS)
                got = geos_chem_k(kin, T, Mcg / XCONV)
                kcheck("$t [$eq] T=$T M=$Mcg", got, toSI(ref_k(r, T, Mcg), r))
                nsweep += 1
            end
        elseif t == "gc-rational-M"
            for T in TS, Mcg in (0.0, M_CGS)
                got = geos_chem_k(kin, T, Mcg / XCONV)
                kcheck("$t [$eq] T=$T M=$Mcg", got, toSI(ref_k(r, T, Mcg), r))
                nsweep += 1
            end
        elseif t == "gc-arr-mobius"
            for T in TS_CLAMP
                kcheck("$t [$eq] T=$T", geos_chem_k(kin, T), toSI(ref_k(r, T, 0.0), r))
                nsweep += 1
            end
        elseif t == "gc-tunneling-plus"
            for T in TS_CLAMP
                kcheck("$t [$eq] T=$T", geos_chem_k(kin, T), toSI(ref_k(r, T, 0.0), r))
                nsweep += 1
            end
        elseif t == "gc-ho2ho2"
            for T in TS, Mcg in (0.0, M_CGS), W in (0.0, 1.0e17, 3.9e17)
                got = geos_chem_k(kin, T; M = Mcg / XCONV, c = Dict(kin.h2o => W / XCONV))
                kcheck("$t [$eq] T=$T M=$Mcg H2O=$W", got,
                       toSI(ref_k(r, T, Mcg; H2O = W), r))
                nsweep += 1
            end
        end
    end
    @test nsweep == 95 * 8 + 13 * 8 + 14 * 8 + 10 * 5 + 2 * 5 + 1 * 24   # = 1060
    println("sweep: $nsweep state evaluations")
end

# ============================================================================
# 3. KPP-literal anchors — registry extraction end-to-end
#    (literal arguments hand-copied from origin_mechanisms/geoschem_14.5.0/
#     fullchem_gas.eqn, cited by line; k compared in CGS -> SI by row order)
# ============================================================================

@testset "KPP-literal anchors" begin
    # (label, YAML equation prefix, kinetics type, order, evaluator f(T, M))
    anchors = Tuple{String,String,Type,Int,Function}[
        ("GCJPLPR_aa  Cl+PRPE       eqn:844",  "Cl + PRPE => HCl",  GcTroeBranch, 2,
         (T, M) -> f_gcjplpr_aa(4.0e-28, 2.8e-10, 0.6, T, M)),
        ("GCJPLPR_aba OH+OH         eqn:410",  "2 OH => H2O2",     GcTroeBranch, 2,
         (T, M) -> f_gcjplpr_aba(6.9e-31, 1.0, 2.6e-11, 0.6, T, M)),
        ("GCJPLPR_abcabc HNO4       eqn:433",  "HNO4 => HO2 + NO2", GcTroeBranch, 1,
         (T, M) -> f_gcjplpr_abcabc(9.05e-5, 3.4, -10900.0, 1.90e15, 0.3, -10900.0,
                                    0.6, T, M)),
        ("GCJPLPR_abcabc N2O5       eqn:439",  "N2O5 => NO2 + NO3", GcTroeBranch, 1,
         (T, M) -> f_gcjplpr_abcabc(4.14e-4, 3.0, -10840.0, 2.76e14, -0.1, -10840.0,
                                    0.6, T, M)),
        ("GC_PAN_abab AROMPN x0.67  eqn:1492", "AROMPN => AROMCO3", GcTroeBranch, 1,
         (T, M) -> 0.67 * f_gc_pan_abab(1.1e-5, -10100.0, 1.9e17, -14100.0, 0.3, T, M)),
        ("GC_PAN_abab BZPAN  x0.67  eqn:1516", "BZPAN => BZCO3",    GcTroeBranch, 1,
         (T, M) -> 0.67 * f_gc_pan_abab(1.1e-5, -10100.0, 1.9e17, -14100.0, 0.3, T, M)),
        ("GC_PAN_acac MACR1OO       eqn:1383", "MACR1OO + NO2 => MPAN", GcTroeBranch, 2,
         (T, M) -> f_gc_pan_acac(2.591e-28, -6.87, 1.125e-11, -1.105, 0.3, T, M)),
        ("GC_PAN_acac AROMCO3       eqn:1491", "AROMCO3 + NO2 => AROMPN", GcTroeBranch, 2,
         (T, M) -> f_gc_pan_acac(3.28e-28, -6.87, 1.125e-11, -1.105, 0.3, T, M)),
        ("GC_PAN_acac BZCO3         eqn:1514", "BZCO3 + NO2 => BZPAN", GcTroeBranch, 2,
         (T, M) -> f_gc_pan_acac(3.28e-28, -6.87, 1.125e-11, -1.105, 0.3, T, M)),
        ("GC_NIT IHOO1->IHN2        eqn:1091", "IHOO1 + NO => IHN2", GcTroeBranch, 2,
         (T, M) -> f_gc_nit(2.7e-12, 350.0, 1.19, 6.0, 1.1644, 7.05e-4, T, M)),
        ("GC_ALK IHOO1->MVK         eqn:1092", "IHOO1 + NO => NO2 + MVK", GcTroeBranch, 2,
         (T, M) -> f_gc_alk(2.7e-12, 350.0, 1.19, 6.0, 1.1644, 7.05e-4, T, M)),
        ("GC_NIT IHOO1->IHN4        eqn:1093", "IHOO1 + NO => IHN4", GcTroeBranch, 2,
         (T, M) -> f_gc_nit(2.7e-12, 350.0, 1.421, 6.0, -0.1644, -7.05e-4, T, M)),
        ("GC_RO2NO_A2 ETO2          eqn:453",  "ETO2 + NO => ETNO3", GcTroeBranch, 2,
         (T, M) -> f_gc_ro2no_a2(2.6e-12, 365.0, 2.0, T, M)),
        ("GC_RO2NO_B2 ETO2          eqn:452",  "ETO2 + NO => ALD2", GcTroeBranch, 2,
         (T, M) -> f_gc_ro2no_b2(2.6e-12, 365.0, 2.0, T, M)),
        ("GCJPLEQ PAN               eqn:448",  "PAN => MCO3 + NO2", GcJpl, 1,
         (T, M) -> f_gcjpleq(9.0e-29, 14000.0, 7.3e-29, 4.1, 9.5e-12, 1.6, 0.6, T, M)),
        ("GCJPLEQ ClOO              eqn:818",  "ClOO => Cl + O2",   GcJpl, 1,
         (T, M) -> f_gcjpleq(6.6e-25, 2502.0, 2.2e-33, 3.1, 1.8e-10, 0.0, 0.6, T, M)),
        ("GCJPLAC OH+CO             eqn:415",  "OH + CO => HO2 + CO2", GcJpl, 2,
         (T, M) -> f_gcjplac(6.9e-33, 2.1, 1.1e-12, -1.3, 1.85e-13, -65.0, 0.6, T, M)),
        ("GCJPLAC NO2+O             eqn:732",  "NO2 + O => NO + O2", GcJpl, 2,
         (T, M) -> f_gcjplac(3.4e-31, 1.6, 2.3e-11, 0.2, 5.3e-12, 200.0, 0.6, T, M)),
        ("GC_EPO_a RIPA             eqn:1121", "RIPA + OH => 0.67 IEPOXA", GcRationalM, 2,
         (T, M) -> f_gc_epo(1.62e-11, 390.0, 4.77e-21, T, M)),
        ("GC_GLYXNO3 GLYX           eqn:624",  "GLYX + NO3 =>",     GcRationalM, 2,
         (T, M) -> f_gc_glyxno3(1.4e-12, -1860.0, T, M)),
        ("GC_DMSOH DMS              eqn:691",  "DMS + OH => 0.75 SO2", GcRationalM, 2,
         (T, M) -> f_gc_dmsoh(8.2e-39, 5376.0, 1.05e-5, 3644.0, T, M)),
        ("GC_ISO1 ch1 IHOO1         eqn:1054", "ISOP + OH => LISOPOH + IHOO1", GcArrMobius, 2,
         (T, M) -> f_gc_iso1(1.7e-11, 390.0, 9.33e-2, 5.05e15, -1.22e4, 1.79e14,
                             -8.83e3, T)),
        ("GC_ISO1 ch2 IHOO4         eqn:1055", "ISOP + OH => LISOPOH + IHOO4", GcArrMobius, 2,
         (T, M) -> f_gc_iso1(1.0e-11, 390.0, 2.26e-1, 2.22e9, -7.16e3, 1.75e14,
                             -9.054e3, T)),
        ("GC_ISO2 ch1 MCO3          eqn:1058", "ISOP + OH => 0.3 MCO3", GcArrMobius, 2,
         (T, M) -> f_gc_iso2(1.7e-11, 390.0, 9.33e-2, 5.05e15, -1.22e4, 1.79e14,
                             -8.83e3, T)),
        ("GC_TBRANCH ch1 MOH        eqn:420",  "2 MO2 => MOH + CH2O + O2", GcArrMobius, 2,
         (T, M) -> f_gc_tbranch(9.5e-14, 390.0, 26.2, -1130.0, T)),
        ("GC_TBRANCH ch2 2CH2O      eqn:421",  "2 MO2 => 2 CH2O + 2 HO2", GcArrMobius, 2,
         (T, M) -> f_gc_tbranch(9.5e-14, 390.0, 4.0e-2, 1130.0, T)),
        ("GC_GLYCOH_A               eqn:606",  "GLYC + OH => 0.732", GcArrMobius, 2,
         (T, M) -> f_gc_glycoh_a(8.0e-12, T)),
        ("GC_GLYCOH_B               eqn:607",  "GLYC + OH => HCOOH", GcArrMobius, 2,
         (T, M) -> f_gc_glycoh_b(8.0e-12, T)),
        ("GC_HACOH_A                eqn:626",  "HAC + OH => MGLY", GcArrMobius, 2,
         (T, M) -> f_gc_hacoh_a(2.0e-12, 320.0, T)),
        ("GC_HACOH_B                eqn:628",  "HAC + OH => 0.5 HCOOH", GcArrMobius, 2,
         (T, M) -> f_gc_hacoh_b(2.0e-12, 320.0, T)),
        ("GC_HO2HO2                 eqn:414",  "2 HO2 => H2O2 + O2", GcHo2ho2, 2,
         (T, M) -> f_gc_ho2ho2(3.0e-13, 460.0, 2.1e-33, 920.0, T, M, 1.0e17)),
        ("TUNPLUS IHOO1             eqn:1071", "IHOO1 => 0.15 HPALD3", GcTunnelingPlus, 1,
         (T, M) -> f_tunplus(5.05e15, -1.22e4, 1.0e8, -0.0128, 5.1242e-5, T)),
        ("TUNPLUS IHOO4             eqn:1075", "IHOO4 => 0.15 HPALD4", GcTunnelingPlus, 1,
         (T, M) -> f_tunplus(2.22e9, -7.16e3, 1.0e8, -0.0306, 1.1346e-4, T)),
    ]
    for (label, prefix, KT, ord, f) in anchors
        kin = locate(prefix, KT)
        for T in TS, Mcg in (0.0, M_CGS)
            got = kin isa GcHo2ho2 ?
                  geos_chem_k(kin, T; M = Mcg / XCONV,
                         c = Dict(kin.h2o => 1.0e17 / XCONV)) :
                  kin isa Union{GcArrMobius,GcTunnelingPlus} ? geos_chem_k(kin, T) :
                  geos_chem_k(kin, T, Mcg / XCONV)
            kcheck("anchor $label T=$T M=$Mcg", got, f(T, Mcg) * XCONV^(ord - 1))
        end
    end
    println("anchors: $(length(anchors)) rows x 8 states")
    # the pre-expanded GC_PAN N key == 0.75 - 1.27*log10(Fc) (both families)
    for r in YROWS
        String(get(r, "family", "")) in ("GC_PAN_abab", "GC_PAN_acac") || continue
        @test yf(r, "N") == 0.75 - 1.27 * log10(yf(r, "Fc"))
    end
end

# ============================================================================
# 4. pins: scale key, negative-A, clamps
# ============================================================================

@testset "scale key multiplication (GC_PAN_abab x 0.67)" begin
    for pre in ("AROMPN => AROMCO3", "BZPAN => BZCO3")
        kin = locate(pre, GcTroeBranch)
        @test kin.scale == 0.67
        for T in TS
            got     = geos_chem_k(kin, T, M_CGS / XCONV)
            unscaled = f_gc_pan_abab(1.1e-5, -10100.0, 1.9e17, -14100.0, 0.3, T, M_CGS)
            @test isapprox(got, 0.67 * unscaled; rtol = 1e-12)   # order 1: identity SI
        end
    end
end

@testset "negative-A rows load with A < 0 and evaluate negative" begin
    negrows = [(i, r) for (i, r) in enumerate(YROWS) if get(r, "negative-A", false)]
    @test length(negrows) == 16            # 16 arrhenius (re-freeze: no catalyst rows converted)
    for (i, r) in negrows
        kin = MECH.reactions[i].kinetics
        A   = kin isa ThirdBodyArrhenius ? kin.base.A : kin.A
        @test A < 0.0
    end
    # spot-check the plain arrhenius row IHOO1 + HO2 => RIPC against the YAML
    # keys in CGS: k = A*T^b*exp(-Ea/T) (Ea in K), SI = k*X.  The loaded
    # ElementaryArrhenius stores Ea in J/mol (Ea_K*8.314) and the lowering
    # divides by R_GAS = 8.314 — an exact round trip to ~1 ulp.  (R487 is a
    # 2-channel product split: two identical-prefix duplicate rows; pin the
    # first.)
    idx = findfirst(i -> startswith(String(YROWS[i]["equation"]),
                                    "IHOO1 + HO2 => RIPC") &&
                         MECH.reactions[i].kinetics isa ElementaryArrhenius,
                    eachindex(YROWS))
    kin = MECH.reactions[idx].kinetics
    rc  = YROWS[idx]["rate-constant"]
    for T in TS
        k = kin.A * T^kin.b * exp(-kin.Ea / (8.314 * T))
        @test k < 0.0
        kcheck("negative-A IHOO1+HO2 T=$T", k,
               Float64(rc["A"]) * T^Float64(rc["b"]) *
               exp(-Float64(rc["Ea"]) / T) * XCONV)
    end
end

@testset "clamp behavior" begin
    # GC_NIT/GC_ALK max(k, 0): IHN4 row has x0 = -0.1644, y0 = -7.05e-4, so
    # x0 - T*y0 < 0 for T < 233 K -> the unclamped Fortran value is negative
    # and both implementations return exactly 0.
    kin = locate("IHOO1 + NO => IHN4", GcTroeBranch)
    @test geos_chem_k(kin, 200.0, M_CGS / XCONV) == 0.0
    @test f_gc_nit(2.7e-12, 350.0, 1.421, 6.0, -0.1644, -7.05e-4, 200.0, M_CGS) == 0.0
    # the PRE-clamp value really is negative there: k4 = a0*(x0 - T*y0) < 0
    @test 2.7e-12 * (-0.1644 - 200.0 * (-7.05e-4)) < 0.0
    # GLYCOH/HACOH clamp-num at 150 K: 11.0729*exp(-150/73) = 1.42 > 1 and
    # 23.7*exp(-150/60) = 1.95 > 1 -> A channels clamp to exactly 0, B
    # channels to min1 (num = 1) -> k = A_SI*exp(c/T) (rtol 1e-12: the
    # convert_afactor X factor may differ from the XCONV literal by 1 ulp).
    @test geos_chem_k(locate("GLYC + OH => 0.732", GcArrMobius), 150.0) == 0.0
    @test isapprox(geos_chem_k(locate("GLYC + OH => HCOOH", GcArrMobius), 150.0),
                   8.0e-12 * XCONV; rtol = 1e-12)
    @test geos_chem_k(locate("HAC + OH => MGLY", GcArrMobius), 150.0) == 0.0
    @test isapprox(geos_chem_k(locate("HAC + OH => 0.5 HCOOH", GcArrMobius), 150.0),
                   2.0e-12 * XCONV * exp(320.0 / 150.0); rtol = 1e-12)
    # TUNPLUS max(k, 0): d0 + T*e0 < 0 below ~250 K (IHOO1) / ~270 K (IHOO4)
    @test geos_chem_k(locate("IHOO1 => 0.15 HPALD3", GcTunnelingPlus), 200.0) == 0.0
    @test geos_chem_k(locate("IHOO4 => 0.15 HPALD4", GcTunnelingPlus), 250.0) == 0.0
    @test -0.0128 + 200.0 * 5.1242e-5 < 0.0
    @test -0.0306 + 250.0 * 1.1346e-4 < 0.0
end

# ============================================================================
# 5. driver wiring: X_INIT keys, per-mechanism photolysis tables, crosswalk
# ============================================================================

@testset "wrf_box.jl wiring" begin
    @test haskey(X_INIT, "geoschem_fullchem_tuvx")
    keys_ = collect(keys(X_INIT["geoschem_fullchem_tuvx"]))
    @test !isempty(keys_)
    @test all(k -> k in SPECIES_NAMES, keys_)
    # GC species names: the isoprene parent is ISOP; GEOS-Chem calls
    # formaldehyde CH2O and methanol MOH — HCHO/CH3OH do not exist here.
    @test "ISOP" in keys_ && "CH2O" in keys_ && "MOH" in keys_ && "HCOOH" in keys_
    @test !("HCHO" in SPECIES_NAMES)
    @test !("CH3OH" in SPECIES_NAMES)
    # X_INIT_COMMON + X_INIT_URBAN carriers all resolve
    for k in ("N2", "H2O", "O2", "CH4", "CO", "O3", "NO", "NO2", "H2O2", "HNO3")
        @test k in SPECIES_NAMES
    end
end

@testset "photolysis tables (the _geoschem set selected by wrf_box.jl)" begin
    for (fname, nrows) in (("photolysis_j_geoschem.csv", 1),
                           ("photolysis_j_diurnal_geoschem.csv", 96))
        plines = filter(!isempty, readlines(joinpath(@__DIR__, "..", "data", fname)))
        @test length(plines) - 1 == nrows
        header = String.(strip.(split(replace(first(plines), "t_s," => ""), ",")))
        pchans = Set(header)
        miss = String[]
        for rx in MECH.reactions
            rx.kinetics isa Photolysis || continue
            for (ch, _) in rx.kinetics.channels
                ch in pchans || push!(miss, ch)
            end
        end
        isempty(miss) || println(fname, " missing channels: ", join(unique(miss), ","))
        @test isempty(miss)
        println(fname, ": ", length(pchans), " channels, ",
                length(plines) - 1, " row(s)")
    end
end

@testset "bath: N2 is an explicit state — no M_eff carrier" begin
    # Re-freeze 2026-10-29 (engine dialect chemmechsim, convert_catalysts=
    # false): R215  O1D + N2 = O + N2  stays verbatim, so N2 keeps a reactant
    # slot and survives mtk_compile as a real state (du = 0.39*rate(R218) —
    # slow N2O-destruction growth), initialized by the normal u0 path
    # (X_INIT N2 = 0.779*C_AIR).  The old freeze catalyst-converted R215 to
    # O1D + M => O + M (efficiencies {N2:1}), which left N2 with no reactant
    # slot: mtk_compile eliminated it onto a one-to-one M_eff carrier that
    # wrf_box.jl's skipped>0 block had to re-assign.  Pin the new structure.
    r = BatchReactor(MECH; mode = :kinetic, checks = false)
    sys = extract_system(r)
    sysnames = Set(String.(getname.(unknowns(sys))))
    skipped = count(sp -> String(sp.name) ∉ sysnames, MECH.species)
    @test skipped == 0                       # nothing eliminated — no carriers
    @test "N2" in sysnames
    @test !any(eq -> string(getname(eq.lhs)) == "N2", ModelingToolkit.observed(sys))
    # R215 verbatim: N2 on BOTH sides with coefficient 1
    n2 = only(sp for sp in MECH.species if String(sp.name) == "N2")
    r215 = [rx for rx in MECH.reactions if haskey(rx.reactants, n2.id)]
    @test !isempty(r215)                     # reactant slot → survives compile
    o1d = only(sp for sp in MECH.species if String(sp.name) == "O1D")
    @test any(rx -> rx.reactants == Dict(n2.id => 1.0, o1d.id => 1.0) &&
                    get(rx.products, n2.id, 0.0) == 1.0, r215)
    # The lone ThirdBodyArrhenius (O + O2 + M => O3 + M, R216) carries no
    # efficiency overrides: _meff defaults unlisted species to α=1.0, so the
    # bath [M]eff = Σ ALL species ≈ C_AIR with N2's 0.779 share via u0.
    tb = [rx for rx in MECH.reactions if rx.kinetics isa ThirdBodyArrhenius]
    @test length(tb) == 1
    @test isempty(tb[1].kinetics.efficiencies)
    println("N2: explicit state, ", length(r215), " reactant rows; bath via ",
            "default α=1.0 M_eff (no carrier)")
end

@testset "species_crosswalk.csv rows for geoschem_fullchem_tuvx resolve" begin
    xwfile = joinpath(@__DIR__, "..", "data", "species_crosswalk.csv")
    n = 0
    for (i, ln) in enumerate(eachline(xwfile))
        (i == 1 || isempty(strip(ln))) && continue
        concept, m, sp = String.(strip.(split(ln, ",")))
        m == "geoschem_fullchem_tuvx" || continue
        n += 1
        sp in SPECIES_NAMES || @error "crosswalk stale" concept sp
        @test sp in SPECIES_NAMES
    end
    @test n >= 18        # 20 concepts minus NH3 (no gas NH3 species in fullchem)
    println("crosswalk rows: $n")
end

# ============================================================================
# three-body built-in fallback equivalence (2026-11-06 photolysis de-host)
# ============================================================================
# The gc table no longer merges WRF_Chem's three-body/falloff parser overrides,
# so the GEOS family's PLAIN three-body rows (fullchem ×1/file, Hg ×5 — no
# `efficiencies`/`default-efficiency` key exists in ANY mechanisms/geoschem_*
# yaml, verified by grep) fall back to ChemMechSim's built-in parsers. The two
# parsers are equivalent on plain rows by construction:
#   * A: ChemMechSim's `_convert_A` (src/io/cantera_yaml.jl:133) is literally
#     DEFINED as `convert_afactor` (:137: `convert_afactor(A,ctx,order) =
#     _convert_A(A,ctx,order)`) — the identical function the WRF override's
#     `_wrf_arrhenius_from_rc` calls, at the identical `order + 1`;
#   * b / Ea: verbatim in both (`Ea * ctx.ea_J_per_mol`);
#   * efficiencies: for a row with no `efficiencies` key, the override's
#     default-α machinery is a no-op (`default_α == 1.0` short-circuits to the
#     empty dict), matching the built-in `_parse_efficiencies(nothing, ...)`
#     exactly — both build ThirdBodyArrhenius over an empty eff dict
#     (unlisted species bath α = 1.0 at solve time either way).
# This session loads Photolysis + WRF_Chem + GEOS_Chem_Gas side by side — the
# worker's new both-families preload shape — so it doubles as that smoke test.
@testset "three-body built-in fallback equivalence (de-host proof, 10 rows)" begin
    files = ("geoschem_14.5.0/geoschem_fullchem_tuvx.yaml",
             "geoschem_14.5.0/geoschem_fullchem_het.yaml",
             "geoschem_14.8.0/geoschem_fullchem_tuvx_1480.yaml",
             "geoschem_14.8.0/geoschem_fullchem_het_1480.yaml",
             "geoschem_14.8.0/geoschem_fullchem_het_1480_unstripped.yaml",
             "geoschem_14.8.0/geoschem_hg.yaml")
    ovr = wrf_chem_handlers()["three-body"]
    builtin = ChemMechSim.DEFAULT_RATE_PARSERS["three-body"]
    n_rows = 0
    for rel in files
        path = joinpath(@__DIR__, "..", "..", "mechanisms", rel)
        # the DE-HOSTED gc table itself: no three-body override rides along
        mech = load_mechanism(path; rate_type_handlers = geos_chem_gas_handlers())
        name_to_id = Dict(String(sp.name) => getfield(sp, :id) for sp in mech.species)
        ydict = YAML.load_file(path)
        ctx = ChemMechSim._parse_units(get(ydict, "units", nothing))
        for rxn in get(ydict, "reactions", [])
            get(rxn, "type", "elementary") == "three-body" || continue
            n_rows += 1
            # loader plumbing, replicated verbatim from _build_reaction
            parsed = ChemMechSim._parse_equation(String(rxn["equation"]))
            reactants = ChemMechSim._names_to_ids(parsed.reactants, name_to_id)
            kb = builtin(rxn, reactants, name_to_id, ctx)
            ko = ovr(rxn, reactants, name_to_id, ctx)
            @test kb isa ChemMechSim.ThirdBodyArrhenius
            @test ko isa ChemMechSim.ThirdBodyArrhenius
            @test ko.base.A == kb.base.A          # _convert_A ≡ convert_afactor
            @test ko.base.b == kb.base.b
            @test ko.base.Ea == kb.base.Ea
            @test ko.efficiencies == kb.efficiencies   # both empty on plain rows
        end
        # the load path itself produced ThirdBodyArrhenius rows (built-in ride)
        @test count(rx -> rx.kinetics isa ChemMechSim.ThirdBodyArrhenius,
                    mech.reactions) ==
              count(r -> get(r, "type", "elementary") == "three-body",
                    get(ydict, "reactions", []))
    end
    @test n_rows == 10   # fullchem ×1/file (5 freezes) + Hg ×5
end

println()
println("golden totals: ", NCHECK[], " comparisons, ", NZERO[],
        " zero-reference columns (M=0 Pr-floor / clamps), max strict rel err ",
        MAXREL[])
