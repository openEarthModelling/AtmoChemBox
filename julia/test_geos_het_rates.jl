# julia/test_geos_het_rates.jl — golden tests for the GEOS-Chem
# gc-het-uptake family hosted by julia/GeosHetRates.jl, against the REAL
# fullchem conversion rows (julia/geos_het_uptake_fixture.yaml: the 62
# gc-het-uptake rows, with the option-B second-order rewrite — the 10 educt
# reactants became prescribed HetScenario.educt_conc values, and geos_het_k
# returns s⁻¹ for every row).
#
# Run (Slurm):
#   srun -c 8 --mem=16G julia --threads 8 \
#        --project=/home/zhangfan/Project/20260529_ChemSim/ChemMechSim.jl \
#        julia/test_geos_het_rates.jl
#
# Independence contract (mirrors julia/test_geos_rates.jl): every reference
# formula below is a transcription of the ORIGINAL FORTRAN —
# examples/geoschem_fullchem/fullchem_RateLawFuncs.F90 (function bodies) and
# rateLawUtilFuncs.F90 (Ars_L1k :77 / kIIR1Ltd :98 / CloudHet :142 /
# SafeDiv :459 / ReactoDiff_Corr :434) — written from the Fortran source,
# never by calling GeosHetRates.  The 20 schema-level cases mirror
# tests/test_het_uptake_params.py (same states); the 10 kernel cases
# (NO3hypsisClonSALA/SALC, N2O5uptkByH2O/SALACl/SALCCl, O3uptkByHBr/
# BrSALA/BrSALC, IEPOXuptk1stOrd ×2) are the ones the Python suite defers
# here — they exercise gam_no3 / gam_o3_br / gam_epox / n2o5_inorgorg.
#
# Tolerance rtol 1e-9 (same as the Python suite): the fixture YAML round-trips
# the table's exact doubles, so the only slack is transcription-level.

include(joinpath(@__DIR__, "GeosRates.jl"))
using .GeosRates          # hosts WrfRates; the freeze census testset needs it
include(joinpath(@__DIR__, "GeosHetRates.jl"))
using .GeosHetRates
using ChemMechSim
using Test

# getname rides ModelingToolkit (a ChemMechSim dep; transitive `using` is
# not allowed in Julia 1.13, so reach it through the module path)
const MTK = ChemMechSim.ModelingToolkit
const getname = MTK.getname

const SRC = joinpath(@__DIR__, "geos_het_uptake_fixture.yaml")

println("loading ", basename(SRC), " ...")
const MECH = load_mechanism(SRC; rate_type_handlers = geos_het_handlers())

# —— (function, mw-species) → the loaded law ——————————————————————————————————
const KINS = Dict{Tuple{String,String},GeosHetUptake}()
for rx in MECH.reactions
    kin = rx.kinetics
    kin isa GeosHetUptake || continue
    key = (kin.function_name, kin.mw_species)
    haskey(KINS, key) && error("duplicate fixture row: ", key)
    KINS[key] = kin
end
@test length(KINS) == 62

# ═════════════════════════════════════════════════════════════════════════════
# Fortran reference kernels — INDEPENDENT of GeosHetRates (verbatim :transcripts)
# ═════════════════════════════════════════════════════════════════════════════

fexp_f(x) = x == 0.0 ? 0 : exponent(x)     # Fortran EXPONENT(0.0) == 0
safe_div_f(num, denom, alt) = denom == 0.0 ? alt : num / denom
is_safe_div_f(num, denom) = (e = fexp_f(num) - fexp_f(denom);
                             !(e < -1020 || e > 1023 || denom == 0.0))

ars_l1k_f(area, radius, gamma, srMw, st) = begin   # rateLawUtilFuncs.F90:77
    (gamma < 1.0e-30 || radius < 1.0e-30) && return 0.0
    dfkg = (9.45e17 / st["NUMDEN"]) * sqrt(st["T"]) *
           sqrt(3.472e-2 + 1.0 / (srMw * srMw))
    area / (radius / dfkg + 2.749064e-4 * srMw / (gamma * sqrt(st["T"])))
end

kiir1_ltd_f(concGas, concEduct, kI) = begin          # rateLawUtilFuncs.F90:98
    concEduct < 1.0 && return 0.0
    is_safe_div_f(concGas * kI, concEduct) || return 0.0
    kIGas = kI
    kIEduct = kIGas * concGas / concEduct
    kII = kIGas / concEduct
    if kIGas > 0.0
        lifeA = safe_div_f(1.0, kIGas, 0.0)
        lifeB = safe_div_f(1.0, kIEduct, 0.0)
        if lifeA < lifeB && lifeA < 1.0e-3
            kII = safe_div_f(1.0e3, concEduct, 0.0)
        elseif lifeB < 1.0e-3
            kII = safe_div_f(1.0e3, concGas, 0.0)
        end
    end
    kII
end

cloud_het_f(st, srMw, gamLiq, gamIce, brLiq, brIce) = begin  # :142, tauc=3600 s
    (st["CldFr"] < 1.0e-4 || st["aLiq"] + st["aIce"] <= 0.0) && return 0.0
    kI = 0.0; kIb = 0.0
    if brLiq > 0.0
        area = safe_div_f(st["aLiq"], st["CldFr"], 0.0)
        if area > 0.0
            ktmp = ars_l1k_f(area, st["rLiq"], gamLiq, srMw, st)
            kI += ktmp; kIb += ktmp * brLiq
        end
    end
    if brIce > 0.0
        area = safe_div_f(st["aIce"], st["CldFr"], 0.0)
        if area > 0.0
            ktmp = ars_l1k_f(area, st["rIce"], gamIce, srMw, st)
            kI += ktmp; kIb += ktmp * brIce
        end
    end
    branch = safe_div_f(kIb, kI, 0.0)
    (!(branch > 0.0)) && return 0.0
    kk = kI * 3600.0
    ff = min(safe_div_f(st["CldFr"], st["ClearFr"], 1.0e30), 1.0e30)
    xx = (ff - kk - 1.0) / 2.0 +
         sqrt(1.0 + ff * ff + kk * kk + 2.0ff + 2.0kk - 2.0ff * kk) / 2.0
    xx = max(xx, 0.0)
    (kI / (1.0 + safe_div_f(1.0, xx, 1.0e30))) * branch
end

coth_f(x) = (y = exp(-2.0x); (1.0 + y) / (1.0 - y))
reactodiff_f(radius, l) = begin                     # rateLawUtilFuncs.F90:434
    x = radius / l
    x > 1000.0 && return 1.0
    x < 0.1 && return x / 3.0
    coth_f(x) - 1.0 / x
end

gam_no3_f(st, aArea, aRadi, aWater, c_x) = begin     # fullchem_RateLawFuncs:2982
    vol = aArea * aRadi * 1.0e-3 / 3.0
    waterc = aWater / 18.0e12 / vol
    cavg = sqrt(8.0 * 8.31446 * st["T"] / (pi * 0.06201)) * 1.0e2  # MW(NO3)
    k_tot = 2.76e6 * c_x + 23.0 * waterc
    gamma = 0.0
    if k_tot > 0.0
        h_x = 0.6 / 1.01325
        l_r = sqrt(1.0e-5 / k_tot)
        gb = 4.0 * 0.0831446 * st["T"] * h_x * l_r * k_tot / cavg
        gb *= reactodiff_f(aRadi, l_r)
        gamma = 1.0 / (1.0 / 1.3e-2 + 1.0 / gb)
    end
    gamma
end

gam_o3_br_f(st, radius, c_br, c_o3) = begin          # fullchem_RateLawFuncs:3198
    (!(c_br > 0.0)) && return 0.0
    h_x = 1.1e-2 / 1.01325 * exp(2300.0 * (1.0 / st["T"] - 1.0 / 298.15))
    cavg = sqrt(8.0 * 8.31446 * st["T"] / (pi * 0.048)) * 100.0    # MW(O3)
    nmax, klangc, k_s = 3.0e14, 1.0e-13, 1.0e-16
    c_br_surf = min(3.41e14 * c_br, nmax)
    gs = 4.0 * k_s * c_br_surf * klangc * nmax / (cavg * (1.0 + klangc * c_o3))
    k_b = 6.3e8 * exp(-4.45e3 / st["T"])
    l_r = sqrt(8.9e-6 / (k_b * c_br))
    gb = 4.0 * 0.0831446 * st["T"] * h_x * l_r * k_b * c_br / cavg
    gb *= reactodiff_f(radius, l_r)
    gb + gs
end

epox_gamma_f(st, srMw) = begin                       # fullchem_RateLawFuncs:3311
    sul_area, sul_radi = st["xArea"]["SUL"], st["xRadi"]["SUL"]
    aervol = sul_area * sul_radi / 3.0
    xmms = sqrt(2.117e8 * st["T"] / (srMw * srMw))
    kpart = 3.6e-2 * st["H_PLUS"] +
            2.0e-4 * st["H_PLUS"] * (st["NO3_molal"] + st["SO4_molal"]) +
            7.3e-4 * st["HSO4_molal"]
    val1 = sul_radi * xmms / (4.0 * 1.0e-1)
    val2 = 1.0 / 1.0e-1
    valtmp = 0.0
    if sul_area > 0.0 && xmms > 0.0
        valtmp = 4.0 * 8.206e-2 * st["T"] * aervol * 1.7e7 * kpart /
                 (sul_area * xmms)
    end
    val3 = valtmp > 0.0 ? 1.0 / valtmp : 0.0
    gamma = 0.0
    kpart >= 1.0e-8 && (gamma = 1.0 / (val1 + val2 + val3))
    gamma < 0.0 && (gamma = 0.0)
    gamma
end

clno2_bt_f(cl, h2o) = begin                          # fullchem_RateLawFuncs:2860
    if h2o < 0.1
        return cl > 1.0e-3 ? 1.0 : 0.0
    end
    1.0 / (1.0 + (1.0 / 4.5e2) * safe_div_f(h2o, cl, 1.0e30))
end

# N2O5_InorgOrg (fullchem_RateLawFuncs:2699) → (gamma, Y_ClNO2, Rp, SA)
n2o5_inorgorg_f(st, volInorg, volOrg, h2oin, h2oorg, rcore, nit, cl) = begin
    volTotal = volInorg + volOrg
    h2oTotal = h2oin + h2oorg
    volRatioDry = safe_div_f(max(volInorg - h2oin, 0.0),
                             max(volTotal - h2oTotal, 0.0), 0.0)
    rp = safe_div_f(rcore, volRatioDry^(1.0 / 3.0), rcore)
    l = rp - rcore
    speed = sqrt(8.0 * 8.31446 * st["T"] / (pi * 0.10802))         # MW(N2O5)
    m_h2o = h2oTotal / 18.0 / volTotal * 1000.0
    m_nit = nit / volTotal / 6.022140857e23 * 1000.0
    m_cl = cl / volTotal / 6.022140857e23 * 1000.0
    ocratio = ((st["OMOC_POA"] + st["OMOC_OPOA"]) / 2.0 - 1.17) / 1.29
    eps = 1.5e-1 * ocratio + 1.6e-3 * st["RELHUM"]
    gamma_coat = 0.0
    if l > 0.0
        gamma_coat = (4.0 * 8.206e-2 * st["T"] * 1.0e-3 * eps * 5.0e3 * 1.0e-9 *
                      rcore / 100.0) / (speed * l / 100.0 * rp / 100.0)
    end
    sa = 3.0 * volTotal / rp
    if m_h2o < 0.1
        gamma_core = 0.005
    else
        speed *= 1.0e2
        a_fac = min(4.0 * volTotal / (speed * sa) * 5.1e1, 3.2e-8)
        k2f = 1.3e-1 * m_h2o < 1.0e-2 ? 1.15e6 * (1.3e-1 * m_h2o) :
                                            1.15e6 * (1.0 - exp(-1.3e-1 * m_h2o))
        gamma_core = a_fac * k2f *
            (1.0 - 1.0 / (1.0 + safe_div_f(4.0e-2 * m_h2o, m_nit, 1.0e30)))
    end
    gamma = gamma_coat <= 0.0 ? gamma_core :
            gamma_core <= 0.0 ? 0.0 : 1.0 / (1.0 / gamma_core + 1.0 / gamma_coat)
    (gamma, clno2_bt_f(m_cl, m_h2o), rp, sa)
end

# ═════════════════════════════════════════════════════════════════════════════
# Fortran reference function bodies — the 27 uptake functions used below
# ═════════════════════════════════════════════════════════════════════════════

# MW [g/mol] — transcription of HET_MW for the species the cases reference
const R_MW = Dict("HO2" => 33.01, "NO2" => 46.01, "NO3" => 62.01,
                  "N2O5" => 108.02, "OH" => 17.01, "HBr" => 80.91,
                  "O3" => 48.0, "GLYX" => 58.04, "PYAC" => 88.07,
                  "LVOC" => 154.19, "IHN2" => 147.15, "NPHEN" => 139.11,
                  "HI" => 127.91, "I2O3" => 301.8, "I2O4" => 317.8,
                  "HOI" => 143.89, "IONO2" => 188.91, "IEPOXA" => 106.14,
                  "HMML" => 102.1, "MGLY" => 72.07)
const DUST = ("DU1", "DU2", "DU3", "DU4", "DU5", "DU6", "DU7")
SR(sp) = sqrt(R_MW[sp])

ref_ho2uptk(st) =                                          # :1461
    sum(ars_l1k_f(st["xArea"][s], st["xRadi"][s], st["gamma_HO2"], SR("HO2"), st)
        for s in (DUST..., "SUL", "BKC", "ORC", "SSA", "SSC"))

ref_no2uptk(st) = begin                                    # :2928
    k = sum(ars_l1k_f(st["xArea"][s], st["xRadi"][s], 1.0e-8, SR("NO2"), st)
            for s in DUST)
    k += ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], 5.0e-6, SR("NO2"), st)
    k += ars_l1k_f(st["xArea"]["BKC"], st["xRadi"]["BKC"], 1.0e-4, SR("NO2"), st)
    k += ars_l1k_f(st["xArea"]["ORC"], st["xRadi"]["ORC"], 1.0e-6, SR("NO2"), st)
    rh = st["RELHUM"]
    g = rh < 40.0 ? 1.0e-8 : rh > 70.0 ? 1.0e-4 :
        1.0e-8 + (1.0e-4 - 1.0e-8) * (rh - 40.0) / 30.0
    k += ars_l1k_f(st["xArea"]["SSA"], st["xRadi"]["SSA"], g, SR("NO2"), st)
    k += ars_l1k_f(st["xArea"]["SSC"], st["xRadi"]["SSC"], g, SR("NO2"), st)
    k += ars_l1k_f(st["xArea"]["SLA"], st["xRadi"]["SLA"], 1.0e-4, SR("NO2"), st)
    k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"], 1.0e-4, SR("NO2"), st)
    k + cloud_het_f(st, SR("NO2"), 1.0e-8, 0.0, 1.0, 0.0)
end

ref_no3uptk(st) = begin                                    # :3017
    k = sum(ars_l1k_f(st["xArea"][s], st["xRadi"][s], 0.01, SR("NO3"), st)
            for s in DUST)
    g = st["RELHUM"] < 50.0 ? 2.0e-4 : 1.0e-3
    k += ars_l1k_f(st["xArea"]["BKC"], st["xRadi"]["BKC"], g, SR("NO3"), st)
    k += ars_l1k_f(st["xArea"]["ORC"], st["xRadi"]["ORC"], 5.0e-3, SR("NO3"), st)
    k += ars_l1k_f(st["xArea"]["SLA"], st["xRadi"]["SLA"], 0.1, SR("NO3"), st)
    k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"], 0.1, SR("NO3"), st)
    k + cloud_het_f(st, SR("NO3"), 2.0e-3, 1.0e-3, 1.0, 1.0)
end

ref_n2o5_strat_hcl(st) = begin                             # :2899
    k = 0.0
    if st["stratBox"]
        k += st["xArea"]["SLA"] * st["KHETI_SLA"][2]
        g = st["natSurface"] ? 0.003 : 0.03
        k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"], g, SR("N2O5"), st)
    end
    kiir1_ltd_f(st["C"]["N2O5"], st["C"]["HCl"], k) * st["C"]["HCl"]
end

ref_n2o5_cloud(st) = begin                                 # :2881
    gam = (0.03 / 0.019) * exp(-25.5265 + 9283.76 / st["T"]
                               - 851801.0 / st["T"]^2)
    cloud_het_f(st, SR("N2O5"), gam, 0.02, 1.0, 1.0)
end

ref_oh_uptk_salacl(st) = begin                             # :3244
    st["stratBox"] && return 0.0
    k = ars_l1k_f(st["aClArea"], st["aClRadi"], 0.04 * st["Cl_conc_SSA"],
                  SR("OH"), st)
    kiir1_ltd_f(st["C"]["OH"], st["C"]["SALACL"], k) * st["C"]["SALACL"]
end

ref_oh_uptk_salccl(st) = begin                             # :3263
    st["stratBox"] && return 0.0
    k = ars_l1k_f(st["xArea"]["SSC"], st["xRadi"]["SSC"],
                  0.04 * st["Cl_conc_SSC"], SR("OH"), st)
    kiir1_ltd_f(st["C"]["OH"], st["C"]["SALCCL"], k) * st["C"]["SALCCL"]
end

ref_hbr_uptk_sala(st) = begin                              # :1423
    st["stratBox"] && return 0.0
    ars_l1k_f(st["ClearFr"] * st["aClArea"], st["aClRadi"],
              1.3e-8 * exp(4290.0 / st["T"]), SR("HBr"), st)
end

ref_hbr_uptk_salc(st) = begin                              # :1440
    st["stratBox"] && return 0.0
    ars_l1k_f(st["ClearFr"] * st["xArea"]["SSC"], st["xRadi"]["SSC"],
              1.3e-8 * exp(4290.0 / st["T"]), SR("HBr"), st)
end

ref_i_uptk_sulf(sp, gam, st) =                            # :2371
    ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], gam, SR(sp), st) +
    ars_l1k_f(st["xArea"]["SLA"], st["xRadi"]["SLA"], gam, SR(sp), st)

ref_i_uptk_sala(sp, gam, st) = begin                      # :2388
    st["stratBox"] && return 0.0
    ars_l1k_f(st["xArea"]["SSA"], st["xRadi"]["SSA"], gam, SR(sp), st)
end

ref_i_uptk_salc(sp, gam, st) = begin                      # :2424
    st["stratBox"] && return 0.0
    ars_l1k_f(st["xArea"]["SSC"], st["xRadi"]["SSC"], gam, SR(sp), st)
end

ref_i_uptk_alksala(sp, gam, st) = begin                   # :2404
    (st["stratBox"] || !st["SSA_is_Alk"]) && return 0.0
    ars_l1k_f(st["f_Alk_SSA"] * st["xArea"]["SSA"], st["xRadi"]["SSA"],
              gam, SR(sp), st)
end

ref_i_uptk_alksalc(sp, gam, st) = begin                   # :2440
    (st["stratBox"] || !st["SSC_is_Alk"]) && return 0.0
    ars_l1k_f(st["f_Alk_SSC"] * st["xArea"]["SSC"], st["xRadi"]["SSC"],
              gam, SR(sp), st)
end

ref_iono2_uptk(st) = begin                                 # :2544
    g = max(0.0021 * st["T"] - 0.561, 0.0)
    k = ars_l1k_f(st["ClearFr"] * st["xArea"]["SUL"], st["xRadi"]["SUL"],
                  g, SR("IONO2"), st)
    k += st["xArea"]["SLA"] * st["KHETI_SLA"][6]
    g2 = st["natSurface"] ? 0.001 : 0.3
    k += ars_l1k_f(st["ClearFr"] * st["xArea"]["IIC"], st["xRadi"]["IIC"],
                   g2, SR("IONO2"), st)
    k += cloud_het_f(st, SR("IONO2"), 0.01, 0.01, 1.0, 1.0)
    kiir1_ltd_f(st["C"]["IONO2"], st["C"]["H2O"], k) * st["C"]["H2O"]
end

ref_glyx_uptk(st) = begin                                  # :3286
    st["RELHUM"] < 35.0 && return 0.0
    g = st["SUNCOS"] > 0.0 ? 4.4e-3 : 8.0e-6
    ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], g, SR("GLYX"), st)
end

ref_mgly_uptk(sp, st) = begin                              # :3412
    st["RELHUM"] < 35.0 && return 0.0
    ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], 3.6e-7, SR(sp), st)
end

ref_voc_uptk(sp, gam, st) = begin                          # :3436
    st["RELHUM"] < 35.0 && return 0.0
    sum(ars_l1k_f(st["xArea"][s], st["xRadi"][s], gam, SR(sp), st)
        for s in ("SUL", "BKC", "ORC", "SSA", "SSC", "SLA", "IIC"))
end

# —— the 10 kernel cases the Python suite defers here ————————————————————————

ref_no3_hypsis_sala(st) = begin                            # :3060
    area, radi = st["aClArea"], st["aClRadi"]
    gamma = gam_no3_f(st, area, radi, st["AWATER_FINE"], st["Cl_conc_SSA"]) * 0.01
    ars_l1k_f(st["ClearFr"] * area, radi, gamma, SR("NO3"), st)
end

ref_no3_hypsis_salc(st) = begin                            # :3081
    area, radi = st["xArea"]["SSC"], st["xRadi"]["SSC"]
    gamma = gam_no3_f(st, area, radi, st["AWATER_COARSE"], st["Cl_conc_SSC"]) * 0.01
    ars_l1k_f(st["ClearFr"] * area, radi, gamma, SR("NO3"), st)
end

ref_n2o5_h2o(st) = begin                                   # :2579
    k = sum(ars_l1k_f(st["ClearFr"] * st["xArea"][s], st["xRadi"][s], 0.02,
                      SR("N2O5"), st) for s in DUST)
    g, y, rp, sa = n2o5_inorgorg_f(st, st["aClVol"], st["xVol"]["ORC"],
                                   st["xH2O"]["SUL"], st["xH2O"]["ORC"],
                                   st["aClRadi"], st["C"]["NIT"], st["C"]["SALACL"])
    ktmp = ars_l1k_f(st["ClearFr"] * sa, rp, g, SR("N2O5"), st)
    k += ktmp - ktmp * y * 0.25
    k += ars_l1k_f(st["ClearFr"] * st["xArea"]["BKC"], st["xRadi"]["BKC"],
                   0.005, SR("N2O5"), st)
    g, y, rp, sa = n2o5_inorgorg_f(st, st["xVol"]["SSC"], 0.0,
                                   st["xH2O"]["SSC"], 0.0,
                                   st["xRadi"]["SSC"], st["C"]["NITs"],
                                   st["C"]["SALCCL"])
    ktmp = ars_l1k_f(st["ClearFr"] * sa, rp, g, SR("N2O5"), st)
    k += ktmp - ktmp * y
    k += st["xArea"]["SLA"] * st["KHETI_SLA"][1]
    k += ars_l1k_f(st["ClearFr"] * st["xArea"]["IIC"], st["xRadi"]["IIC"],
                   st["natSurface"] ? 4.0e-4 : 0.02, SR("N2O5"), st)
    kiir1_ltd_f(st["C"]["N2O5"], st["C"]["H2O"], k) * st["C"]["H2O"]
end

ref_n2o5_salacl(st) = begin                                # :2643
    k = 0.0
    if !st["stratBox"]
        g, y, rp, sa = n2o5_inorgorg_f(st, st["aClVol"], st["xVol"]["ORC"],
                                       st["xH2O"]["SUL"], st["xH2O"]["ORC"],
                                       st["aClRadi"], st["C"]["NIT"],
                                       st["C"]["SALACL"])
        k = ars_l1k_f(st["ClearFr"] * sa, rp, g, SR("N2O5"), st) * y * 0.25
    end
    kiir1_ltd_f(st["C"]["N2O5"], st["C"]["SALACL"], k) * st["C"]["SALACL"]
end

ref_n2o5_salccl(st) = begin                                # :2670
    k = 0.0
    if !st["stratBox"]
        g, y, rp, sa = n2o5_inorgorg_f(st, st["xVol"]["SSC"], 0.0,
                                       st["xH2O"]["SSC"], 0.0,
                                       st["xRadi"]["SSC"], st["C"]["NITs"],
                                       st["C"]["SALCCL"])
        k = ars_l1k_f(st["ClearFr"] * sa, rp, g, SR("N2O5"), st) * y
    end
    kiir1_ltd_f(st["C"]["N2O5"], st["C"]["SALCCL"], k) * st["C"]["SALCCL"]
end

# O3uptkByBrInTropCloud helper (:3106): stratBox → 0
o3_cloud_f(st, br_branch) =
    cloud_het_f(st, SR("O3"), gam_o3_br_f(st, st["rLiq"], st["Br_conc_Cld"],
                                          st["C"]["O3"]), 0.0, br_branch, 0.0)

ref_o3_hbr(st) =                                           # :3126
    kiir1_ltd_f(st["C"]["O3"], st["C"]["HBr"],
                st["stratBox"] ? 0.0 : o3_cloud_f(st, st["frac_Br_CldG"])) * st["C"]["HBr"]

ref_o3_brsala(st) = begin                                  # :3140
    k = 0.0
    if !st["stratBox"]
        k = o3_cloud_f(st, st["frac_Br_CldA"])
        if st["SSA_is_Acid"]
            gamma = gam_o3_br_f(st, st["aClRadi"], st["Br_conc_SSA"], st["C"]["O3"])
            k += ars_l1k_f(st["ClearFr"] * st["aClArea"] * st["f_Acid_SSA"],
                           st["aClRadi"], gamma, SR("O3"), st)
        end
    end
    kiir1_ltd_f(st["C"]["O3"], st["C"]["BrSALA"], k) * st["C"]["BrSALA"]
end

ref_o3_brsalc(st) = begin                                  # :3167
    k = 0.0
    if !st["stratBox"]
        k = o3_cloud_f(st, st["frac_Br_CldC"])
        if st["SSC_is_Acid"]
            gamma = gam_o3_br_f(st, st["xRadi"]["SSC"], st["Br_conc_SSC"],
                                st["C"]["O3"])
            k += ars_l1k_f(st["ClearFr"] * st["xArea"]["SSC"] * st["f_Acid_SSC"],
                           st["xRadi"]["SSC"], gamma, SR("O3"), st)
        end
    end
    kiir1_ltd_f(st["C"]["O3"], st["C"]["BrSALC"], k) * st["C"]["BrSALC"]
end

ref_iepox_uptk(sp, do_scale, st) = begin                   # :3382
    st["RELHUM"] < 35.0 && return 0.0
    gamma = epox_gamma_f(st, SR(sp))
    (do_scale && st["H_PLUS"] > 8.0e-5) && (gamma = gamma / 30.0)
    ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], gamma, SR(sp), st)
end

# ═════════════════════════════════════════════════════════════════════════════
# Sampled environmental states (mirrors tests/test_het_uptake_params.py, plus
# the kernel inputs: AWATER, xH2O/xVol, aClVol, OMOC, molalities, C[O3/NIT/NITs])
# ═════════════════════════════════════════════════════════════════════════════

function _base_state()
    areas = Dict("DU1" => 3.1e-10, "DU2" => 2.2e-10, "DU3" => 1.3e-9,
                 "DU4" => 4.4e-10, "DU5" => 5.5e-10, "DU6" => 6.6e-10,
                 "DU7" => 7.7e-10, "SUL" => 1.6e-7, "BKC" => 8.8e-10,
                 "ORC" => 9.9e-8, "SSA" => 2.1e-7, "SSC" => 4.3e-7,
                 "SLA" => 5.4e-8, "IIC" => 6.5e-9)
    allsurfaces = (DUST..., "SUL", "BKC", "ORC", "SSA", "SSC", "SLA", "IIC")
    radii = Dict(s => 0.8e-5 + 0.3e-5 * (i - 1) for (i, s) in enumerate(allsurfaces))
    h2o = Dict(s => 1.0e-12 for s in allsurfaces)
    vol = Dict(s => 1.0e-12 for s in allsurfaces)
    h2o["SUL"] = 1.5e-11; vol["ORC"] = 1.0e-11; h2o["ORC"] = 0.5e-11
    h2o["SSC"] = 5.0e-13
    kheti = zeros(6); kheti[1] = 1.0e-4; kheti[2] = 5.0e-5; kheti[6] = 3.0e-5
    Dict{String,Any}(
        "T" => 288.0, "NUMDEN" => 2.5e19, "SUNCOS" => 0.5, "RELHUM" => 55.0,
        "stratBox" => false, "natSurface" => false,
        "CldFr" => 0.2, "ClearFr" => 0.8,
        "aLiq" => 1.0e-6, "aIce" => 1.0e-7, "rLiq" => 1.0e-3, "rIce" => 5.0e-3,
        "xArea" => areas, "xRadi" => radii, "xH2O" => h2o, "xVol" => vol,
        "aClArea" => 3.0e-8, "aClRadi" => 1.2e-5, "aClVol" => 2.0e-11,
        "AWATER_FINE" => 2.0e-4, "AWATER_COARSE" => 2.0e-4,
        "gamma_HO2" => 0.2, "KHETI_SLA" => kheti,
        "Cl_conc_SSA" => 5.5, "Cl_conc_SSC" => 5.5,
        "Br_conc_SSA" => 0.1, "Br_conc_SSC" => 0.1, "Br_conc_Cld" => 1.0e-3,
        "frac_Br_CldA" => 0.2, "frac_Br_CldC" => 0.2, "frac_Br_CldG" => 0.6,
        "f_Acid_SSA" => 0.3, "f_Acid_SSC" => 0.4,
        "SSA_is_Acid" => true, "SSC_is_Acid" => false,
        "f_Alk_SSA" => 0.25, "f_Alk_SSC" => 0.35,
        "SSA_is_Alk" => true, "SSC_is_Alk" => false,
        "OMOC_POA" => 1.4, "OMOC_OPOA" => 2.2,
        "H_PLUS" => 1.0e-3, "NO3_molal" => 1.0, "SO4_molal" => 1.0,
        "HSO4_molal" => 1.0,
        "C" => Dict{String,Float64}(
            "H2O" => 5.0e16, "HCl" => 2.0e9, "HBr" => 2.0e9,
            "SALACL" => 4.0e8,
            "SALCCL" => 3.0e8, "BrSALA" => 1.0e6, "BrSALC" => 2.0e6,
            "OH" => 1.0e6, "N2O5" => 1.0e9, "IONO2" => 1.0e7,
            "O3" => 1.0e12, "NIT" => 1.0e10, "NITs" => 5.0e9,
            "SO2" => 1.0e10, "HNO3" => 5.0e9,          # K_MT gases
            "SALAAL" => 4.0e8, "SALCAL" => 1.0e9),     # K_MT educts (MBL)
    )
end

const STATES = Dict(
    "trop_day" => _base_state(),
    "trop_night_dry" => merge(_base_state(),
        Dict("SUNCOS" => -0.1, "RELHUM" => 30.0, "T" => 273.15,
             "NUMDEN" => 2.7e19)),
    "trop_humid" => merge(_base_state(),
        Dict("RELHUM" => 80.0, "CldFr" => 0.05, "ClearFr" => 0.95)),
    "strat_nat" => merge(_base_state(),
        Dict("stratBox" => true, "natSurface" => true, "T" => 215.0,
             "NUMDEN" => 5.0e18, "RELHUM" => 10.0, "SUNCOS" => 0.3)),
)

"`HetScenario` carrying the same numbers the reference functions read
(option B: the second-order educts ride from st[\"C\"] into educt_conc —
the references below fold the SAME value through kiir1_ltd_f)."
function to_scenario(st)
    educts = ("H2O", "HCl", "HBr", "SALACL", "SALCCL", "BrSALA", "BrSALC",
              "SALAAL", "SALCAL")
    HetScenario(;
        T=st["T"], NUMDEN=st["NUMDEN"], RELHUM=st["RELHUM"], SUNCOS=st["SUNCOS"],
        stratBox=st["stratBox"], natSurface=st["natSurface"],
        CldFr=st["CldFr"], ClearFr=st["ClearFr"],
        aLiq=st["aLiq"], aIce=st["aIce"], rLiq=st["rLiq"], rIce=st["rIce"],
        xArea=[st["xArea"][s] for s in HET_SURFACES],
        xRadi=[st["xRadi"][s] for s in HET_SURFACES],
        xH2O=[st["xH2O"][s] for s in HET_SURFACES],
        xVol=[st["xVol"][s] for s in HET_SURFACES],
        aClArea=st["aClArea"], aClRadi=st["aClRadi"], aClVol=st["aClVol"],
        AWATER_FINE=st["AWATER_FINE"], AWATER_COARSE=st["AWATER_COARSE"],
        KHETI_SLA=st["KHETI_SLA"], gamma_HO2=st["gamma_HO2"],
        Cl_conc_SSA=st["Cl_conc_SSA"], Cl_conc_SSC=st["Cl_conc_SSC"],
        Br_conc_SSA=st["Br_conc_SSA"], Br_conc_SSC=st["Br_conc_SSC"],
        Br_conc_Cld=st["Br_conc_Cld"],
        frac_Br_CldA=st["frac_Br_CldA"], frac_Br_CldC=st["frac_Br_CldC"],
        frac_Br_CldG=st["frac_Br_CldG"],
        f_Acid_SSA=st["f_Acid_SSA"], f_Acid_SSC=st["f_Acid_SSC"],
        SSA_is_Acid=st["SSA_is_Acid"], SSC_is_Acid=st["SSC_is_Acid"],
        f_Alk_SSA=st["f_Alk_SSA"], f_Alk_SSC=st["f_Alk_SSC"],
        SSA_is_Alk=st["SSA_is_Alk"], SSC_is_Alk=st["SSC_is_Alk"],
        OMOC_POA=st["OMOC_POA"], OMOC_OPOA=st["OMOC_OPOA"],
        H_PLUS=st["H_PLUS"], NO3_molal=st["NO3_molal"],
        SO4_molal=st["SO4_molal"], HSO4_molal=st["HSO4_molal"],
        educt_conc=Dict(k => st["C"][k] for k in educts))
end

# ═════════════════════════════════════════════════════════════════════════════
# (function, mw-species, reference) — recomputation at every sampled state
# ═════════════════════════════════════════════════════════════════════════════

const CASES = [
    ("HO2uptk1stOrd",       "HO2",    st -> ref_ho2uptk(st)),
    ("NO2uptk1stOrdAndCloud", "NO2",  st -> ref_no2uptk(st)),
    ("NO3uptk1stOrdAndCloud", "NO3",  st -> ref_no3uptk(st)),
    ("N2O5uptkByStratHCl",  "N2O5",   st -> ref_n2o5_strat_hcl(st)),
    ("N2O5uptkByCloud",     "N2O5",   st -> ref_n2o5_cloud(st)),
    ("OHuptkBySALACl",      "OH",     st -> ref_oh_uptk_salacl(st)),
    ("OHuptkBySALCCl",      "OH",     st -> ref_oh_uptk_salccl(st)),
    ("HBrUptkBySALA",       "HBr",    st -> ref_hbr_uptk_sala(st)),
    ("HBrUptkBySALC",       "HBr",    st -> ref_hbr_uptk_salc(st)),
    ("IONO2uptkByH2O",      "IONO2",  st -> ref_iono2_uptk(st)),
    ("GLYXuptk1stOrd",      "GLYX",   st -> ref_glyx_uptk(st)),
    ("MGLYuptk1stOrd",      "PYAC",   st -> ref_mgly_uptk("PYAC", st)),
    ("VOCuptk1stOrd",       "LVOC",   st -> ref_voc_uptk("LVOC", 1.0, st)),
    ("VOCuptk1stOrd",       "IHN2",   st -> ref_voc_uptk("IHN2", 5.0e-2, st)),
    ("VOCuptk1stOrd",       "NPHEN",  st -> ref_voc_uptk("NPHEN", 1.0e-2, st)),
    ("IuptkBySulf1stOrd",   "HI",     st -> ref_i_uptk_sulf("HI", 0.10, st)),
    ("IuptkBySALA1stOrd",   "I2O3",   st -> ref_i_uptk_sala("I2O3", 0.02, st)),
    ("IuptkBySALC1stOrd",   "I2O4",   st -> ref_i_uptk_salc("I2O4", 0.02, st)),
    ("IuptkByAlkSALA1stOrd", "HOI",   st -> ref_i_uptk_alksala("HOI", 0.01, st)),
    ("IuptkByAlkSALC1stOrd", "IONO2", st -> ref_i_uptk_alksalc("IONO2", 0.01, st)),
    # —— kernel cases (gam-no3 / gam-o3-br / epox / n2o5-inorgorg) ————————————
    ("NO3hypsisClonSALA",   "NO3",    st -> ref_no3_hypsis_sala(st)),
    ("NO3hypsisClonSALC",   "NO3",    st -> ref_no3_hypsis_salc(st)),
    ("N2O5uptkByH2O",       "N2O5",   st -> ref_n2o5_h2o(st)),
    ("N2O5uptkBySALACl",    "N2O5",   st -> ref_n2o5_salacl(st)),
    ("N2O5uptkBySALCCl",    "N2O5",   st -> ref_n2o5_salccl(st)),
    ("O3uptkByHBr",         "O3",     st -> ref_o3_hbr(st)),
    ("O3uptkByBrSALA",      "O3",     st -> ref_o3_brsala(st)),
    ("O3uptkByBrSALC",      "O3",     st -> ref_o3_brsalc(st)),
    ("IEPOXuptk1stOrd",     "IEPOXA", st -> ref_iepox_uptk("IEPOXA", false, st)),
    ("IEPOXuptk1stOrd",     "HMML",   st -> ref_iepox_uptk("HMML", true, st)),
]

const NCHECK = Ref(0)
const NZERO  = Ref(0)
const MAXREL = Ref(0.0)

function kcheck(label, got, ref; rtol=1.0e-9)
    NCHECK[] += 1
    if ref == 0.0
        NZERO[] += 1
        ok = (got == 0.0)
        ok || println("  NONZERO-vs-zero ", label, ": got=", got)
        @test ok
    else
        rel = abs(got - ref) / abs(ref)
        MAXREL[] = max(MAXREL[], rel)
        ok = rel <= rtol
        ok || println("  FAIL ", label, ": got=", got, " ref=", ref,
                      " rel=", rel)
        @test ok
    end
end

@testset "recompute vs Fortran ($(length(CASES)) cases × $(length(STATES)) states)" begin
    for (fname, sp, ref) in CASES
        kin = get(KINS, (fname, sp), nothing)
        @test kin !== nothing
        kin === nothing && continue
        # the fixture row's mw must equal the Fortran MW transcription
        @test kin.mw == R_MW[sp]
        for (sname, st) in STATES
            got = geos_het_k(kin, to_scenario(st), st["C"])
            kcheck("$fname/$sp/$sname", got, ref(st))
        end
    end
end

@testset "sweep: all 62 rows finite at every state" begin
    for (sname, st) in STATES
        sc = to_scenario(st)
        for ((fname, sp), kin) in KINS
            k = geos_het_k(kin, sc, st["C"])
            @test isfinite(k)
        end
    end
end

@testset "lowering smoke: symbolic_rate params, all default 0, T present" begin
    r = BatchReactor(MECH; mode = :kinetic, checks = false)
    sys = extract_system(r)
    params = MTK.parameters(sys)
    pnames = Set(String.(getname.(params)))
    @test length(params) > 62           # every row mints ≥ 1 named parameter
    @test "T" in pnames                 # needs_T — the resistor reads √T
    @test !any(endswith(n, "_A") for n in pnames)  # k_{j}_A protocol is gone
    # zero-perturbation guarantee: every minted parameter defaults 0 (γ=0 →
    # area/Inf = 0 reproduces the Fortran γ<1e-30 guard in float semantics)
    for p in params
        String(getname(p)) == "T" && continue
        @test iszero(MTK.getdefault(p))
    end
    # name-identity sharing: minting the same shared scenario name twice
    # yields the SAME parameter — one knob per scenario input across rows
    # (isequal, not ==: symbolic Nums equate symbolically, never return Bool)
    @test isequal(GeosHetRates._rp(:het_NUMDEN), GeosHetRates._rp(:het_NUMDEN))
    @test all(p -> isequal(GeosHetRates._rp(Symbol(getname(p))), p),
              filter(p -> startswith(String(getname(p)), "het_"), params))
    println("lowering: ", length(params), " parameters (incl. T), all default 0")
end

# ═════════════════════════════════════════════════════════════════════════════
# Decomposition invariant (direction A step 2): substituting the plan's
# refreshed values into the row's symbolic_rate expression reproduces
# geos_het_k — pins that the symbolic walk and the refresh walk are the SAME
# walk, for every row class (surface smooth-γ, branchy-γ param, kheti,
# cloud scalar, n2o5 reactor, second-order k_K1 fold, gates).
# ═════════════════════════════════════════════════════════════════════════════

@testset "decomposition: symbolic_rate × refreshed params == geos_het_k" begin
    # substitute folds arithmetic but NOT function application — sqrt(T)/
    # exp(·/T) with T→Float64 stay symbolic terms.  Walk the tree and apply
    # the operations to their folded leaves (istree covers Add/Mul/Term
    # uniformly; MTK.value unwraps Num and the float-valued leaf syms).
    numfold(y) = begin
        y = try MTK.value(y) catch; y end
        y isa Real ? y :
        MTK.istree(y) ? MTK.operation(y)(map(numfold, MTK.arguments(y))...) : y
    end
    r = BatchReactor(MECH; mode = :kinetic, checks = false)
    sys = extract_system(r)
    pindex = Dict(String(getname(p)) => p for p in MTK.parameters(sys))
    T = pindex["T"]
    ns = length(MECH.species)
    cs = only(MTK.@variables cs[1:ns])   # @variables wraps the array in a
    # 1-element vector; only() unwraps so cs[i] indexes the symbolic elements
    # symbolic concentrations keyed by SpeciesID (1.0 at comparison time —
    # mass action divided out; geos_het_k is the pure k)
    cvar = Dict(MECH.species[i].id => cs[i] for i in 1:ns)
    csub = Dict(cs[i] => 1.0 for i in 1:ns)
    nrow, worst = 0, 0.0
    for (j, rx) in enumerate(MECH.reactions)
        kin = rx.kinetics
        kin isa GeosHetUptake || continue
        nrow += 1
        ctx = ChemMechSim.RateCtx(MECH, cvar, T, j, 1.0, nothing, nothing,
                                  Dict{Int,Any}(), nothing, Any[],
                                  Dict{Vector{Float64},Any}())
        expr = ChemMechSim.symbolic_rate(kin, rx, ctx)
        for (sname, st) in STATES
            sc = to_scenario(st)
            got_ref = geos_het_k(kin, sc, st["C"])
            plan = GeosHetRates._row_plan(kin, j)
            sub = Dict(pindex[String(n)] => fn(sc, st["C"]) for (n, fn) in plan)
            sub[T] = sc.T
            val = MTK.substitute(MTK.substitute(expr, sub), csub)
            val = Float64(numfold(val))
            if got_ref == 0.0
                @test val == 0.0
            else
                rel = abs(val - got_ref) / abs(got_ref)
                worst = max(worst, rel)
                @test rel < 1.0e-12
            end
        end
    end
    @test nrow == 62
    println("decomposition: ", nrow, " rows × ", length(STATES),
            " states, worst rel err ", worst)
end

println()
println("het totals: ", NCHECK[], " comparisons, ", NZERO[],
        " zero-reference columns (gates), max strict rel err ", MAXREL[])

# —— Gap 2: driver wiring ———————————————————————————————————————————————————
# The law module's refresh layer (GeosHetRates.geos_het_layer) applied
# through BoxCore's `het_layer` kwarg on a 2-row mini mechanism: rows R781
# (HO2 => H2O) and R789 (N2O5 => ClNO2 + HNO3, second-order SALACL folded
# into k_K1 by option B) from julia/mechanisms/geoschem_fullchem_het.yaml.
# The 60 s callback refreshes the minted scenario parameters from
# (HetScenario, concentrations); the check is the analytic decay the
# zero-order-hold grid implies, computed with the SAME geos_het_k (the
# kernels themselves are pinned by the testsets above — this testset pins
# the WIRING: setp writes, c-dict assembly, callback cadence, and the
# end-to-end symbolic_rate lowering through a real solve).
include(joinpath(@__DIR__, "BoxCore.jl"))
using .BoxCore

@testset "driver wiring: 60 s het callback → analytic decay" begin
    fx = joinpath(@__DIR__, "het_analytic_fixture.yaml")
    lb = load_and_lower(fx; rate_handlers = geos_het_handlers(),
                        photo_type = Int,        # no photo rows in the fixture
                        het_type = GeosHetUptake)
    @test length(lb.hets) == 2
    @test [h.order for h in lb.hets] == [1, 1]   # option B: every row order 1
    kin_ho2  = lb.hets[1].kin                    # HO2uptk1stOrd
    kin_n2o5 = lb.hets[2].kin                    # N2O5uptkBySALACl
    # SALACL stays DECLARED but reaction-less (option B: the educt is a
    # prescribed scenario value).  The lowering keeps it as an inert state;
    # the no-drain regression (the pre-option-B state-reactant form drained
    # the zero-initialized tracer negative from t=0) runs after the solve.
    @test "SALACL" in Set(String(s.name) for s in lb.mech.species)

    # scenario: only the 12 fixture surfaces carry area (HET_SURFACES order
    # DU1-7,SUL,BKC,ORC,SSA,SSC,SLA,IIC — SLA/IIC stay 0); the N2O5 row's
    # PRESCRIBED educt (option B) replaces the old 4e-6 mixing-ratio state
    sc = HetScenario(; T = 298.0, NUMDEN = 2.46e19, RELHUM = 60.0,
                     SUNCOS = 0.5, gamma_HO2 = 0.2,
                     xArea = [fill(1.0e-7, 12); fill(0.0, 2)],
                     xRadi = fill(0.8e-5, 14),
                     aClArea = 1.0e-7, aClRadi = 1.0e-4, aClVol = 2.0e-11,
                     educt_conc = Dict("SALACL" => 9.85e13))

    c_air = 101325.0 / (8.31446 * 298.0)         # mol/m³ ≈ 40.9
    # SALACL enters u0 as a CONSTANT inert state (the option-B reading of the
    # aerosol reservoir in this fixture): the n2o5 reactor reads it from the
    # layer's c-dict, the kIIR1Ltd fold reads it from educt_conc, and the row
    # never debits it — it stays at init for the whole run (asserted below).
    xinit = Dict{String,Float64}("HO2" => 1.0e-8, "N2O5" => 1.0e-9,
                                 "SALACL" => 4.0e-6)
    u0, dropped = build_u0(lb, xinit, c_air)
    @test isempty(dropped)

    dummy_jt = (ptimes = [0.0, 3600.0], pvals = [[0.0], [0.0]],
                pchans = String[], pcol = Dict{String,Int}())

    # zero mode first: no layer → every minted parameter stays 0 → frozen
    r0 = solve_run(lb; u0 = u0, days = 0.25, temperature = 298.0,
                   solver_name = "rodas5p", mode = "diurnal", j_scale = 1.0,
                   jtable = dummy_jt)
    s0 = Dict(n => i for (i, n) in enumerate(r0.names))
    @test all(iszero, r0.u[:, s0["HO2"]] .- u0["HO2"])
    @test all(iszero, r0.u[:, s0["N2O5"]] .- u0["N2O5"])

    # direction A step 1: the layer is built by the LAW module (cspecies
    # derived from the laws themselves) and applied by BoxCore generically
    layer = geos_het_layer(lb; scenario = sc)
    @test Set(keys(layer)) == Set([:init, :cb, :tstops])
    r = solve_run(lb; u0 = u0, days = 1.0, temperature = 298.0,
                  solver_name = "rodas5p", mode = "diurnal", j_scale = 1.0,
                  jtable = dummy_jt,
                  het_layer = layer)

    # independent ZOH reference: same geos_het_k at each 60 s step start,
    # exponential advance within the step (what the piecewise-constant
    # refreshed parameters mean for these single-reactant decays).  BOTH
    # rows are first-order now — option B folds the prescribed educt into
    # k_K1, so geos_het_k returns s⁻¹ for N2O5 too (no SALACL coupling).
    XA = 6.02214076e17
    ho2, n2o5 = u0["HO2"], u0["N2O5"]                         # mol/m³
    salacl = u0["SALACL"] * XA                                  # molec/cm³, const
    ref = Dict{Float64,NTuple{2,Float64}}()
    ref[0.0] = (ho2, n2o5)
    for k in 1:(86400 ÷ 60)
        c = Dict("HO2" => ho2 * XA, "N2O5" => n2o5 * XA,
                 "SALACL" => salacl)                            # molec/cm³
        ho2 *= exp(-geos_het_k(kin_ho2, sc, c) * 60.0)
        n2o5 *= exp(-geos_het_k(kin_n2o5, sc, c) * 60.0)
        ref[float(k) * 60.0] = (ho2, n2o5)
    end

    s = Dict(n => i for (i, n) in enumerate(r.names))
    # rel-err floor ~1e6 molec/cm³ (1.66e-12 mol/m³): HO2 is fully consumed
    # early (lifetime ~420 s vs the 24 h run) and its tail sits far below any
    # meaningful concentration — the floor keeps the check on the dynamics,
    # not underflow noise.
    relerr(a, b) = abs(a - b) / max(abs(a), abs(b), 1.66e-12)
    worst = 0.0
    for (ti, t) in enumerate(r.t)
        haskey(ref, t) || continue
        eh, en = ref[t]
        for (val, expct) in ((r.u[ti, s["HO2"]], eh),
                             (r.u[ti, s["N2O5"]], en))
            e = relerr(val, expct)
            worst = max(worst, e)
            @test e < 1.0e-4
        end
    end
    println("driver wiring: ZOH agreement worst rel err ", worst,
            " over ", length(r.t), " save points")
    # the two rows actually did something (parameter wiring live, not dead
    # zeros): HO2 is gone (lifetime ~420 s); N2O5 decays at the folded
    # k_K1 ≈ kII·[SALACL_scen] — tens of percent over the 24 h run
    @test r.u[end, s["HO2"]] < 0.01 * u0["HO2"]
    @test r.u[end, s["N2O5"]] < 0.9 * u0["N2O5"]
    @test r.u[end, s["N2O5"]] < 0.5 * u0["N2O5"]
    # option-B regression: the reaction-less educt tracer never moved —
    # pinned at its init for the whole run (the state-reactant form would
    # have gone negative from the first step)
    @test all(==(u0["SALACL"]), r.u[:, s["SALACL"]])

    # Gap 2 step 3 — het_scenario as a Function t -> HetScenario
    # (time-interpolated scenario).  Two channels: gamma_HO2(t) swings ±50 %
    # hourly and enters k1 LINEARLY (ars_l1k) — a solver that ignored the
    # closure would miss the point-wise gate below by tens of percent — and
    # RELHUM(t) rides into N2O5uptkBySALACl's coating eps (in this fixture
    # regime γ is core-dominated, so k2's RH sensitivity is small; the full
    # mechanism's 26 rh>=35-gated rows are where RH bites).  The reference
    # evaluates the scenario AT EACH BLOCK START — pinning per-tick
    # evaluation and the t=0 evaluation for closures.
    rh_of_t(t) = 60.0 + 30.0 * cos(2π * (t - 4.0 * 3600.0) / 86400.0)  # 30–90 %
    gh_of_t(t) = 0.2 + 0.1 * sin(2π * t / 3600.0)                       # ±50 %
    scfields = NamedTuple{fieldnames(typeof(sc))}(
        ntuple(i -> getfield(sc, i), fieldcount(typeof(sc))))
    scf = t -> HetScenario(; merge(scfields, (gamma_HO2 = gh_of_t(t),
                                              RELHUM = rh_of_t(t)))...)
    c_probe = Dict("HO2" => 1.0e8, "N2O5" => 1.0e8, "SALACL" => 2.4e12)
    @test geos_het_k(kin_ho2, scf(0.0), c_probe) !=
          geos_het_k(kin_ho2, scf(900.0), c_probe)    # closure moves k1 (γ peak at t=900 s)

    layer_t = geos_het_layer(lb; scenario = scf)   # Function scenario → per-tick
    rt = solve_run(lb; u0 = u0, days = 1.0, temperature = 298.0,
                   solver_name = "rodas5p", mode = "diurnal", j_scale = 1.0,
                   jtable = dummy_jt,
                   het_layer = layer_t)
    ho2, n2o5 = u0["HO2"], u0["N2O5"]                         # mol/m³
    reft = Dict{Float64,NTuple{2,Float64}}()
    reft[0.0] = (ho2, n2o5)
    for k in 1:(86400 ÷ 60)
        sck = scf((k - 1) * 60.0)          # scenario AT the block start
        c = Dict("HO2" => ho2 * XA, "N2O5" => n2o5 * XA,
                 "SALACL" => salacl)                            # molec/cm³
        ho2 *= exp(-geos_het_k(kin_ho2, sck, c) * 60.0)
        n2o5 *= exp(-geos_het_k(kin_n2o5, sck, c) * 60.0)      # s⁻¹ (option B)
        reft[float(k) * 60.0] = (ho2, n2o5)
    end
    worst = 0.0
    for (ti, t) in enumerate(rt.t)
        haskey(reft, t) || continue
        eh, en = reft[t]
        for (val, expct) in ((rt.u[ti, s["HO2"]], eh),
                             (rt.u[ti, s["N2O5"]], en))
            e = relerr(val, expct)
            worst = max(worst, e)
            @test e < 1.0e-4
        end
    end
    println("driver wiring: time-interpolated ZOH agreement worst rel err ",
            worst, " over ", length(rt.t), " save points")
    # the closure's gamma swing actually flowed: at t=600 s the varying run
    # has integrated mean γ ≈ 0.25 vs the constant 0.2 — ~30 % less HO2
    ti600 = findfirst(==(600.0), rt.t)
    dh = abs(rt.u[ti600, s["HO2"]] - r.u[ti600, s["HO2"]]) /
         max(r.u[ti600, s["HO2"]], 1.66e-12)
    println("driver wiring: t=600 s HO2 shift vs constant γ: ", dh)
    @test dh > 0.05
    @test rt.u[end, s["N2O5"]] < 0.5 * u0["N2O5"]
end

# ═════════════════════════════════════════════════════════════════════════════
# K_MT (P1, 2026-10-31) — the gc-het-sulfate-seasalt family (6 rows).
# Fortran reference: fullchem_SulfurAqChem (fullchem_SulfurChemFuncs.F90
# :120-:314) transcribed INDEPENDENTLY of GeosHetRates (mirrors
# tests/test_het_k_mt_params.py — same states, same γ-cap contract).
# ═════════════════════════════════════════════════════════════════════════════

# (index, gas, γ, surface bin, educt, div-o3) — pinned from the Fortran's
# reaction-list comments (:153-:186); the surface names follow HET_SURFACES
const KMT_ROWS = [
    (1, "SO2",  0.11, "SSA", "SALAAL", true),
    (2, "HCl",  0.07, "SSA", "SALAAL", false),
    (3, "HNO3", 0.5,  "SSA", "SALAAL", false),
    (4, "SO2",  0.11, "SSC", "SALCAL", true),
    (5, "HCl",  0.07, "SSC", "SALCAL", false),
    (6, "HNO3", 0.5,  "SSC", "SALCAL", false),
]
const KMT_MW = Dict("SO2" => 64.04, "HCl" => 36.45, "HNO3" => 63.01)

kmt_kin(index::Int) = begin
    (_, gas, gamma, surf, educt, div) = KMT_ROWS[index]
    GeosKMT("K_MT", index, gas, KMT_MW[gas],
            GeosHetRates._SURF_IDX[surf], gamma, educt, div)
end

# K_MT-sampled states (mirrors the Python STATES): the shared STATES' four
# regimes hit no K_MT cap — these exercise both lifetime floors, both gates,
# and zero gas (the IEEE-vs-SafeDiv kiir1_ltd divergence case).
function _kmt_over(base; kw...)
    st = copy(base)                                          # Dict{String,Any}
    for (k, v) in kw
        st[String(k)] = (k in (:C, :xArea)) ? merge(base[String(k)], v) : v
    end
    st
end
const KMT_ST = Dict(
    "mbl"        => _base_state(),
    "cold_dense" => _kmt_over(_base_state(), T = 273.15, NUMDEN = 2.7e19),
    # gas-lifetime floor (branch 1): huge area + gas scarcer than educt
    # → k_post pinned to exactly HET_MIN_RATE = 1e3 s⁻¹
    "gas_cap"    => _kmt_over(_base_state(),
        xArea = Dict("SSA" => 2.0, "SSC" => 3.0),
        C = Dict("SALAAL" => 5.0e11, "SALCAL" => 2.0e12)),
    # educt-lifetime floor (branch 2): tiny educt, huge gas
    # → k_post = 1e3·cE/c_gas
    "educt_cap"  => _kmt_over(_base_state(),
        C = Dict("SALAAL" => 1.0e3, "SALCAL" => 2.0e3,
                 "SO2" => 1.0e12, "HCl" => 2.0e12, "HNO3" => 5.0e12)),
    # SulfurAqChem gates: [O3] ≤ 1e10 kills ONLY the SO2+O3 rows (1, 4)
    "o3_gate_off" => _kmt_over(_base_state(), C = Dict("O3" => 5.0e9)),
    # alkalinity below the 0.1 molec/cm³ guard kills the SALAAL rows (1-3)
    "educt_gate_off" => _kmt_over(_base_state(), C = Dict("SALAAL" => 0.05)),
    # zero gas: uncapped k_ex, zero flux — pins the Fortran IEEE lifetime
    # semantics (lifeB = 1/0 = Inf → both floors false → kII = k_ex/cE)
    "gas_zero"   => _kmt_over(_base_state(),
        C = Dict("SO2" => 0.0, "HCl" => 0.0, "HNO3" => 0.0)),
)

"""fullchem_SulfurAqChem transcription — the POST-STRIP row constant
(kII·[educt][/O3]): gates → Ars_L1k → kIIR1Ltd (IEEE direct division)."""
function ref_k_mt_post(index::Int, st)
    (_, gas, gamma, surf, educt, div) = KMT_ROWS[index]
    cE = st["C"][educt]
    cgas = st["C"][gas]
    cE <= 0.1 && return 0.0
    div && st["C"]["O3"] <= 1.0e10 && return 0.0
    area, radius = st["xArea"][surf], st["xRadi"][surf]
    sr = sqrt(KMT_MW[gas])
    dfkg = (9.45e17 / st["NUMDEN"]) * sqrt(st["T"]) *
           sqrt(3.472e-2 + 1.0 / (sr * sr))
    (gamma < 1.0e-30 || radius < 1.0e-30) && return 0.0
    k_ex = area / (radius / dfkg + 2.749064e-4 * sr / (gamma * sqrt(st["T"])))
    # kIIR1Ltd verbatim (rateLawUtilFuncs.F90:98) — Fortran divides directly;
    # Julia's 1.0/0.0 = Inf is the same IEEE semantics
    kII = k_ex / cE
    if k_ex > 0.0
        lifeA = 1.0 / k_ex
        lifeB = 1.0 / (k_ex * cgas / cE)
        if lifeA < lifeB && lifeA < 1.0e-3
            kII = 1.0e3 / cE
        elseif lifeB < 1.0e-3
            kII = 1.0e3 / cgas
        end
    end
    return div ? kII * cE / st["C"]["O3"] : kII * cE
end

@testset "K_MT: geos_het_k (transcription path) vs Fortran" begin
    for (sname, st) in KMT_ST
        sc = to_scenario(st)
        for r in KMT_ROWS
            got = geos_het_k(kmt_kin(r[1]), sc, st["C"])
            kcheck("K_MT($(r[1]))/$sname", got, ref_k_mt_post(r[1], st))
        end
    end
end

@testset "K_MT: γ path (tick γ_eff → resistor) == Fortran" begin
    # the RHS's own path: _kmt_gamma resolves γ_eff (gates → γ_max cap), the
    # resistor evaluates it — must equal the transcription at every state
    for (sname, st) in KMT_ST
        sc = to_scenario(st)
        for r in KMT_ROWS
            kin = kmt_kin(r[1])
            area, radius = GeosHetRates._surface(sc, kin.surface)
            k = ars_l1k(sc, area, radius,
                        GeosHetRates._kmt_gamma(kin, sc, st["C"]), sqrt(kin.mw))
            kin.div_o3 && (k = k / st["C"]["O3"])
            kcheck("K_MTγ($(r[1]))/$sname", k, ref_k_mt_post(r[1], st))
        end
    end
end

@testset "K_MT: caps and gates pin exact values" begin
    st = KMT_ST["gas_cap"]; sc = to_scenario(st)
    @test geos_het_k(kmt_kin(2), sc, st["C"]) ≈ 1.0e3 rtol = 1e-9  # branch 1
    st = KMT_ST["educt_cap"]; sc = to_scenario(st)
    cE, cgas = st["C"]["SALAAL"], st["C"]["HCl"]
    @test geos_het_k(kmt_kin(2), sc, st["C"]) ≈ 1.0e3 * cE / cgas rtol = 1e-9
    st = KMT_ST["o3_gate_off"]; sc = to_scenario(st)
    @test geos_het_k(kmt_kin(1), sc, st["C"]) == 0.0      # O3 gate, row 1
    @test geos_het_k(kmt_kin(4), sc, st["C"]) == 0.0      # O3 gate, row 4
    @test geos_het_k(kmt_kin(2), sc, st["C"]) > 0.0       # HCl rows unaffected
    st = KMT_ST["educt_gate_off"]; sc = to_scenario(st)
    @test all(i -> geos_het_k(kmt_kin(i), sc, st["C"]) == 0.0, 1:3)
    @test geos_het_k(kmt_kin(5), sc, st["C"]) > 0.0       # SALCAL rows live
    st = KMT_ST["gas_zero"]; sc = to_scenario(st)
    for r in KMT_ROWS                                      # k stays finite,
        k = geos_het_k(kmt_kin(r[1]), sc, st["C"])         # = k_ex[/O3] (IEEE
        @test isfinite(k) && k > 0.0                       # lifetime floors)
        kcheck("K_MTgz($(r[1]))", k, ref_k_mt_post(r[1], st))
    end
end

@testset "K_MT: zero-perturbation default (educt 0 → γ 0 → k 0)" begin
    st = _base_state()
    sc = to_scenario(st)
    sc.educt_conc["SALAAL"] = 0.0     # Dict field: in-place override to the
    sc.educt_conc["SALCAL"] = 0.0     # documented default — gate below 0.1
    for r in KMT_ROWS
        kin = kmt_kin(r[1])
        @test GeosHetRates._kmt_gamma(kin, sc, st["C"]) == 0.0
        @test geos_het_k(kin, sc, st["C"]) == 0.0
    end
end

@testset "K_MT: fixture loader + decomposition invariant" begin
    fx = joinpath(@__DIR__, "het_k_mt_fixture.yaml")
    lb = load_and_lower(fx; rate_handlers = geos_het_handlers(),
                        photo_type = Int,           # no photo rows in fixture
                        het_type = GeosKMT)
    @test length(lb.hets) == 6
    @test [h.order for h in lb.hets] == [2, 1, 1, 2, 1, 1]
    @test [h.kin.index for h in lb.hets] == [1, 2, 3, 4, 5, 6]
    # every minted parameter defaults 0 (zero-perturbation), names shared
    # with the uptake rows (het_xArea_11 / het_NUMDEN are one knob per input)
    sys = lb.sys
    params = MTK.parameters(sys)
    for p in params
        String(getname(p)) == "T" && continue
        @test iszero(MTK.getdefault(p))
    end
    # decomposition (same numfold machinery as the uptake testset):
    # symbolic_rate × refreshed plan values == geos_het_k, all 6 rows × states
    numfold(y) = begin
        y = try MTK.value(y) catch; y end
        y isa Real ? y :
        MTK.istree(y) ? MTK.operation(y)(map(numfold, MTK.arguments(y))...) : y
    end
    pindex = Dict(String(getname(p)) => p for p in params)
    T = pindex["T"]
    mech = lb.mech
    ns = length(mech.species)
    cs = only(MTK.@variables cs[1:ns])
    cvar = Dict(mech.species[i].id => cs[i] for i in 1:ns)
    csub = Dict(cs[i] => 1.0 for i in 1:ns)   # mass action divided out
    nrow, worst = 0, 0.0
    for (j, rx) in enumerate(mech.reactions)
        kin = rx.kinetics
        kin isa GeosKMT || continue
        nrow += 1
        ctx = ChemMechSim.RateCtx(mech, cvar, T, j,
                                  sum(values(rx.reactants)), nothing,
                                  nothing, Dict{Int,Any}(), nothing, Any[],
                                  Dict{Vector{Float64},Any}())
        expr = ChemMechSim.symbolic_rate(kin, rx, ctx)
        for (sname, st) in KMT_ST
            sc = to_scenario(st)
            got_ref = geos_het_k(kin, sc, st["C"])
            plan = GeosHetRates._row_plan(kin, j)
            sub = Dict(pindex[String(n)] => fn(sc, st["C"]) for (n, fn) in plan)
            sub[T] = sc.T
            val = Float64(numfold(MTK.substitute(MTK.substitute(expr, sub), csub)))
            if got_ref == 0.0
                @test val == 0.0
            else
                rel = abs(val - got_ref) / abs(got_ref)
                worst = max(worst, rel)
                @test rel < 1.0e-12
            end
        end
    end
    @test nrow == 6
    println("K_MT decomposition: ", nrow, " rows × ", length(KMT_ST),
            " states, worst rel err ", worst)
end

@testset "K_MT: full freeze loads (68 het rows, census)" begin
    # the COMPLETE freeze (gas gc-* + photo + uptake + K_MT rows) parses
    # under the merged handler table the driver uses
    mech = load_mechanism(joinpath(@__DIR__, "mechanisms",
                                   "geoschem_fullchem_het.yaml");
                          rate_type_handlers = merge(geos_rate_handlers(),
                                                     geos_het_handlers()))
    n_kmt = count(rx.kinetics isa GeosKMT for rx in mech.reactions)
    n_upt = count(rx.kinetics isa GeosHetUptake for rx in mech.reactions)
    @test (n_kmt, n_upt) == (6, 62)
    @test length(mech.reactions) == 1033
end
