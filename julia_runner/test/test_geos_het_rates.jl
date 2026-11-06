# julia_runner/test/test_geos_het_rates.jl — golden tests for the GEOS-Chem heterogeneous
# families hosted by julia_runner/src/GEOS_Chem_Het.jl, against the REAL fullchem
# conversion rows: gc-het-uptake (julia_runner/geos_het_uptake_fixture.yaml: the 62
# rows, with the option-B second-order rewrite — the 10 educt reactants
# became prescribed HetScenario.educt_conc values, and geos_chem_het_k returns
# s⁻¹ for every row), gc-het-sulfate-seasalt/K_MT (julia_runner/het_k_mt_fixture.yaml
# + the full freeze), gc-het-halide-uptake (P2, 2026-10-31: the 41 rows
# of the full freeze + julia_runner/het_halide_fixture.yaml), and gc-het-aqueous/
# K_CLD (P3, 2026-10-31: the 6 rows of the full freeze + julia_runner/
# het_k_cld_fixture.yaml — fullchem_SulfurChemFuncs.F90 AQCHEM_SO2), and
# the 14.8.0 families (P4, 2026-11-01: gc-het-so2-mp HMSDecomp/HMSOxidation,
# gc-het-cloud-mdl K_MDL, and the 5 SO2uptkby* gc-het-uptake rows —
# rh>=50 gate + kii-limiting: educt — from the 14.8.0 freeze +
# julia_runner/fixtures/het_so2mp_fixture.yaml, mirroring
# tests/test_het_so2_mp_params.py; Fortran ground truth 14.8.0's
# fullchem_RateLawFuncs.F90/HetStateFuncs/SulfurChemFuncs), and the fix-④
# UNSTRIPPED variant (2026-11-04: the --keep-educts freeze — 6 K_MT keeper
# rows via julia_runner/fixtures/het_k_mt_keeper_fixture.yaml + the variant
# census; RCONST parity = the bare kII, gckpp_Rates :452-457).
#
# Run (Slurm):
#   srun -c 8 --mem=16G julia --threads 8 \
#        --project=/home/zhangfan/Project/20260529_ChemSim/ChemMechSim.jl \
#        julia_runner/test/test_geos_het_rates.jl
#
# Independence contract (mirrors julia_runner/test_geos_rates.jl): every reference
# formula below is a transcription of the ORIGINAL FORTRAN —
# origin_mechanisms/geoschem_14.5.0/fullchem_RateLawFuncs.F90 (function bodies) and
# rateLawUtilFuncs.F90 (Ars_L1k :77 / kIIR1Ltd :98 / CloudHet :142 /
# SafeDiv :459 / ReactoDiff_Corr :434) — written from the Fortran source,
# never by calling GEOS_Chem_Het.  The 20 schema-level cases mirror
# tests/test_het_uptake_params.py (same states); the 10 kernel cases
# (NO3hypsisClonSALA/SALC, N2O5uptkByH2O/SALACl/SALCCl, O3uptkByHBr/
# BrSALA/BrSALC, IEPOXuptk1stOrd ×2) are the ones the Python suite defers
# here — they exercise gam_no3 / gam_o3_br / gam_epox / n2o5_inorgorg.
#
# Tolerance rtol 1e-9 (same as the Python suite): the fixture YAML round-trips
# the table's exact doubles, so the only slack is transcription-level.

include(joinpath(@__DIR__, "..", "src", "Photolysis.jl"))
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "GEOS_Chem_Gas.jl"))
using .GEOS_Chem_Gas          # photolysis shared core + gas handlers
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "GEOS_Chem_Het.jl"))
using .GEOS_Chem_Het
using ChemMechSim
using Test

# getname rides ModelingToolkit (a ChemMechSim dep; transitive `using` is
# not allowed in Julia 1.13, so reach it through the module path)
const MTK = ChemMechSim.ModelingToolkit
const getname = MTK.getname

const SRC = joinpath(@__DIR__, "..", "fixtures", "geos_het_uptake_fixture.yaml")

println("loading ", basename(SRC), " ...")
const MECH = load_mechanism(SRC; rate_type_handlers = geos_chem_het_handlers())

# —— (function, mw-species) → the loaded law ——————————————————————————————————
const KINS = Dict{Tuple{String,String},GEOS_Chem_HetUptake}()
for rx in MECH.reactions
    kin = rx.kinetics
    kin isa GEOS_Chem_HetUptake || continue
    key = (kin.function_name, kin.mw_species)
    haskey(KINS, key) && error("duplicate fixture row: ", key)
    KINS[key] = kin
end
@test length(KINS) == 62

# ═════════════════════════════════════════════════════════════════════════════
# Fortran reference kernels — INDEPENDENT of GEOS_Chem_Het (verbatim :transcripts)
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
    kheti = zeros(11)                         # P2 widened 6 → 11 (halide 7-11)
    kheti[1] = 1.0e-4; kheti[2] = 5.0e-5; kheti[3] = 4.0e-4
    kheti[4] = 2.0e-4;  kheti[5] = 6.0e-4;  kheti[6] = 3.0e-5
    kheti[7] = 7.0e-5;  kheti[8] = 8.0e-5;  kheti[9] = 9.0e-5
    kheti[10] = 1.05e-4; kheti[11] = 1.1e-4
    Dict{String,Any}(
        "T" => 288.0, "NUMDEN" => 2.5e19, "SUNCOS" => 0.5, "RELHUM" => 55.0,
        "stratBox" => false, "natSurface" => false,
        "CldFr" => 0.2, "ClearFr" => 0.8,
        "aLiq" => 1.0e-6, "aIce" => 1.0e-7, "rLiq" => 1.0e-3, "rIce" => 5.0e-3,
        "xArea" => areas, "xRadi" => radii, "xH2O" => h2o, "xVol" => vol,
        "aClArea" => 3.0e-8, "aClRadi" => 1.2e-5, "aClVol" => 2.0e-11,
        "AWATER_FINE" => 2.0e-4, "AWATER_COARSE" => 2.0e-4,
        "gamma_HO2" => 0.2, "KHETI_SLA" => kheti,
        "Cl_conc_SSA" => 5.5, "Cl_conc_SSC" => 5.5, "Cl_conc_Cld" => 2.0e-3,
        "Br_conc_SSA" => 0.02, "Br_conc_SSC" => 0.01, "Br_conc_Cld" => 8.0e-4,
        "frac_Br_CldA" => 0.45, "frac_Br_CldC" => 0.30, "frac_Br_CldG" => 0.25,
        "frac_Cl_CldA" => 0.35, "frac_Cl_CldC" => 0.25, "frac_Cl_CldG" => 0.40,
        "f_Acid_SSA" => 0.3, "f_Acid_SSC" => 0.4,
        "SSA_is_Acid" => true, "SSC_is_Acid" => false,
        "f_Alk_SSA" => 0.25, "f_Alk_SSC" => 0.35,
        "SSA_is_Alk" => true, "SSC_is_Alk" => false,
        "OMOC_POA" => 1.4, "OMOC_OPOA" => 2.2,
        "H_PLUS" => 1.0e-3, "NO3_molal" => 1.0, "SO4_molal" => 1.0,
        "HSO4_molal" => 1.0,
        # —— P3 aqueous state (the AQCHEM_SO2 inputs; mirrors
        #    tests/test_het_aqueous_params.py).  Base state = an in-cloud
        #    box: LWC 0.3 g/m³, cloud pH 4, trace transition metals ——————
        "LWC" => 3.0e-7, "P_atm" => 1.0,
        "MnII" => 1.0e-6, "FeIII" => 5.0e-6,
        # —— P2 halide chemistry state (mirrors tests/test_het_halide_params) ————
        # ⑤b pH-VALUE semantics (the State_Chm members): phCloud 4 = the
        # comment's "cloud pH 4" (H⁺ = 1e-4 for the K_CLD chain, 10^(-4)),
        # and ≥ 2 so Gam_ClNO2's cloud Cl⁻ path is CLOSED — the physical
        # branch at real cloud pH (trop_lowph exercises the open one);
        # phSSA acidified-sea-salt pH < 2 keeps the surface Cl⁻ path open
        "phCloud" => 4.0, "phSSA1" => 1.0, "phSSA2" => 1.5,
        "H_conc_lCl" => 5.0e-5, "H_conc_SSA" => 2.0e-4, "H_conc_SSC" => 1.0e-3,
        "HSO3_aq" => 3.0e-6, "SO3_aq" => 5.0e-8, "TSO3_aq" => 1.0e-5,
        "HSO3m" => 0.7, "SO3mm" => 0.2,
        "Br_over_Cl_Cld" => 2.0e-3, "Br_over_Cl_SSA" => 4.0e-4,
        "Br_over_Cl_SSC" => 2.0e-3,
        "frac_SALACL" => 0.6, "frac_HSO3_aq" => 0.8, "frac_SO3_aq" => 0.3,
        "HCl_theta" => 0.9, "HBr_theta" => 0.05, "HNO3_theta" => 0.4,
        "C" => Dict{String,Float64}(
            "H2O" => 5.0e16, "HCl" => 2.0e9, "HBr" => 1.5e9,
            "SALACL" => 4.0e8,
            "SALCCL" => 3.0e8, "BrSALA" => 1.0e6, "BrSALC" => 2.0e6,
            "OH" => 1.0e6, "N2O5" => 1.0e9, "IONO2" => 9.0e7,
            "O3" => 1.0e12, "NIT" => 1.0e10, "NITs" => 5.0e9,
            "SO2" => 8.0e9, "HNO3" => 5.0e9,          # K_MT gases
            "SALAAL" => 4.0e8, "SALCAL" => 1.0e9,     # K_MT educts (MBL)
            "BrNO3" => 3.0e8, "ClNO3" => 4.0e8, "ClNO2" => 5.0e8,  # halide gases
            "HOCl" => 2.0e8, "HOBr" => 6.0e8,
            "IONO" => 7.0e7, "HOI" => 4.0e7),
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
        Cl_conc_Cld=st["Cl_conc_Cld"],
        Br_conc_SSA=st["Br_conc_SSA"], Br_conc_SSC=st["Br_conc_SSC"],
        Br_conc_Cld=st["Br_conc_Cld"],
        frac_Br_CldA=st["frac_Br_CldA"], frac_Br_CldC=st["frac_Br_CldC"],
        frac_Br_CldG=st["frac_Br_CldG"],
        frac_Cl_CldA=st["frac_Cl_CldA"], frac_Cl_CldC=st["frac_Cl_CldC"],
        frac_Cl_CldG=st["frac_Cl_CldG"], frac_SALACL=st["frac_SALACL"],
        phCloud=st["phCloud"], phSSA1=st["phSSA1"], phSSA2=st["phSSA2"],
        H_conc_lCl=st["H_conc_lCl"], H_conc_SSA=st["H_conc_SSA"],
        H_conc_SSC=st["H_conc_SSC"],
        HSO3_aq=st["HSO3_aq"], SO3_aq=st["SO3_aq"], TSO3_aq=st["TSO3_aq"],
        HSO3m=st["HSO3m"], SO3mm=st["SO3mm"],
        Br_over_Cl_Cld=st["Br_over_Cl_Cld"], Br_over_Cl_SSA=st["Br_over_Cl_SSA"],
        Br_over_Cl_SSC=st["Br_over_Cl_SSC"],
        frac_HSO3_aq=st["frac_HSO3_aq"], frac_SO3_aq=st["frac_SO3_aq"],
        HCl_theta=st["HCl_theta"], HBr_theta=st["HBr_theta"],
        HNO3_theta=st["HNO3_theta"],
        f_Acid_SSA=st["f_Acid_SSA"], f_Acid_SSC=st["f_Acid_SSC"],
        SSA_is_Acid=st["SSA_is_Acid"], SSC_is_Acid=st["SSC_is_Acid"],
        f_Alk_SSA=st["f_Alk_SSA"], f_Alk_SSC=st["f_Alk_SSC"],
        SSA_is_Alk=st["SSA_is_Alk"], SSC_is_Alk=st["SSC_is_Alk"],
        OMOC_POA=st["OMOC_POA"], OMOC_OPOA=st["OMOC_OPOA"],
        H_PLUS=st["H_PLUS"], NO3_molal=st["NO3_molal"],
        SO4_molal=st["SO4_molal"], HSO4_molal=st["HSO4_molal"],
        LWC=st["LWC"], P_atm=st["P_atm"], MnII=st["MnII"], FeIII=st["FeIII"],
        # P4 fields — only the P4 states carry them (get keeps every
        # pre-P4 state working)
        gamma_SO2_TMI=get(st, "gamma_SO2_TMI", 0.0),
        gamma_SO2_H2O2=get(st, "gamma_SO2_H2O2", 0.0),
        gamma_SO2_O3=get(st, "gamma_SO2_O3", 0.0),
        gamma_SO2_NO2=get(st, "gamma_SO2_NO2", 0.0),
        gamma_SO2_CH2O=get(st, "gamma_SO2_CH2O", 0.0),
        KaqHMS=get(st, "KaqHMS", 0.0), KaqHMS2=get(st, "KaqHMS2", 0.0),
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
            got = geos_chem_het_k(kin, to_scenario(st), st["C"])
            kcheck("$fname/$sp/$sname", got, ref(st))
        end
    end
end

@testset "sweep: all 62 rows finite at every state" begin
    for (sname, st) in STATES
        sc = to_scenario(st)
        for ((fname, sp), kin) in KINS
            k = geos_chem_het_k(kin, sc, st["C"])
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
    @test isequal(GEOS_Chem_Het._rp(:het_NUMDEN), GEOS_Chem_Het._rp(:het_NUMDEN))
    @test all(p -> isequal(GEOS_Chem_Het._rp(Symbol(getname(p))), p),
              filter(p -> startswith(String(getname(p)), "het_"), params))
    println("lowering: ", length(params), " parameters (incl. T), all default 0")
end

# ═════════════════════════════════════════════════════════════════════════════
# Decomposition invariant (direction A step 2): substituting the plan's
# refreshed values into the row's symbolic_rate expression reproduces
# geos_chem_het_k — pins that the symbolic walk and the refresh walk are the SAME
# walk, for every row class (surface smooth-γ, branchy-γ param, kheti,
# cloud scalar, n2o5 reactor, second-order k_K1 fold, gates).
# ═════════════════════════════════════════════════════════════════════════════

@testset "decomposition: symbolic_rate × refreshed params == geos_chem_het_k" begin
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
    # mass action divided out; geos_chem_het_k is the pure k)
    cvar = Dict(MECH.species[i].id => cs[i] for i in 1:ns)
    csub = Dict(cs[i] => 1.0 for i in 1:ns)
    nrow, worst = 0, 0.0
    for (j, rx) in enumerate(MECH.reactions)
        kin = rx.kinetics
        kin isa GEOS_Chem_HetUptake || continue
        nrow += 1
        ctx = ChemMechSim.RateCtx(MECH, cvar, T, j, 1.0, nothing, nothing,
                                  Dict{Int,Any}(), nothing, Any[],
                                  Dict{Vector{Float64},Any}())
        expr = ChemMechSim.symbolic_rate(kin, rx, ctx)
        for (sname, st) in STATES
            sc = to_scenario(st)
            got_ref = geos_chem_het_k(kin, sc, st["C"])
            plan = GEOS_Chem_Het._row_plan(kin, j)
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
# The law module's refresh layer (GEOS_Chem_Het.geos_chem_het_layer) applied
# through BoxCore's `het_layer` kwarg on a 2-row mini mechanism: rows R781
# (HO2 => H2O) and R789 (N2O5 => ClNO2 + HNO3, second-order SALACL folded
# into k_K1 by option B) from the fullchem_het freeze.
# The 60 s callback refreshes the minted scenario parameters from
# (HetScenario, concentrations); the check is the analytic decay the
# zero-order-hold grid implies, computed with the SAME geos_chem_het_k (the
# kernels themselves are pinned by the testsets above — this testset pins
# the WIRING: setp writes, c-dict assembly, callback cadence, and the
# end-to-end symbolic_rate lowering through a real solve).
include(joinpath(@__DIR__, "..", "src", "BoxCore.jl"))
using .BoxCore

@testset "driver wiring: 60 s het callback → analytic decay" begin
    fx = joinpath(@__DIR__, "..", "fixtures", "het_analytic_fixture.yaml")
    lb = load_and_lower(fx; rate_handlers = geos_chem_het_handlers(),
                        photo_type = Int,        # no photo rows in the fixture
                        het_type = GEOS_Chem_HetUptake)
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
    layer = geos_chem_het_layer(lb; scenario = sc)
    @test Set(keys(layer)) == Set([:init, :cb, :tstops])
    r = solve_run(lb; u0 = u0, days = 1.0, temperature = 298.0,
                  solver_name = "rodas5p", mode = "diurnal", j_scale = 1.0,
                  jtable = dummy_jt,
                  het_layer = layer)

    # independent ZOH reference: same geos_chem_het_k at each 60 s step start,
    # exponential advance within the step (what the piecewise-constant
    # refreshed parameters mean for these single-reactant decays).  BOTH
    # rows are first-order now — option B folds the prescribed educt into
    # k_K1, so geos_chem_het_k returns s⁻¹ for N2O5 too (no SALACL coupling).
    XA = 6.02214076e17
    ho2, n2o5 = u0["HO2"], u0["N2O5"]                         # mol/m³
    salacl = u0["SALACL"] * XA                                  # molec/cm³, const
    ref = Dict{Float64,NTuple{2,Float64}}()
    ref[0.0] = (ho2, n2o5)
    for k in 1:(86400 ÷ 60)
        c = Dict("HO2" => ho2 * XA, "N2O5" => n2o5 * XA,
                 "SALACL" => salacl)                            # molec/cm³
        ho2 *= exp(-geos_chem_het_k(kin_ho2, sc, c) * 60.0)
        n2o5 *= exp(-geos_chem_het_k(kin_n2o5, sc, c) * 60.0)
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
    @test geos_chem_het_k(kin_ho2, scf(0.0), c_probe) !=
          geos_chem_het_k(kin_ho2, scf(900.0), c_probe)    # closure moves k1 (γ peak at t=900 s)

    layer_t = geos_chem_het_layer(lb; scenario = scf)   # Function scenario → per-tick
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
        ho2 *= exp(-geos_chem_het_k(kin_ho2, sck, c) * 60.0)
        n2o5 *= exp(-geos_chem_het_k(kin_n2o5, sck, c) * 60.0)      # s⁻¹ (option B)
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
# :120-:314) transcribed INDEPENDENTLY of GEOS_Chem_Het (mirrors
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
    GEOS_Chem_KMT("K_MT", index, gas, KMT_MW[gas],
            GEOS_Chem_Het._SURF_IDX[surf], gamma, educt, div)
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

@testset "K_MT: geos_chem_het_k (transcription path) vs Fortran" begin
    for (sname, st) in KMT_ST
        sc = to_scenario(st)
        for r in KMT_ROWS
            got = geos_chem_het_k(kmt_kin(r[1]), sc, st["C"])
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
            area, radius = GEOS_Chem_Het._surface(sc, kin.surface)
            k = ars_l1k(sc, area, radius,
                        GEOS_Chem_Het._kmt_gamma(kin, sc, st["C"]), sqrt(kin.mw))
            kin.div_o3 && (k = k / st["C"]["O3"])
            kcheck("K_MTγ($(r[1]))/$sname", k, ref_k_mt_post(r[1], st))
        end
    end
end

@testset "K_MT: caps and gates pin exact values" begin
    st = KMT_ST["gas_cap"]; sc = to_scenario(st)
    @test geos_chem_het_k(kmt_kin(2), sc, st["C"]) ≈ 1.0e3 rtol = 1e-9  # branch 1
    st = KMT_ST["educt_cap"]; sc = to_scenario(st)
    cE, cgas = st["C"]["SALAAL"], st["C"]["HCl"]
    @test geos_chem_het_k(kmt_kin(2), sc, st["C"]) ≈ 1.0e3 * cE / cgas rtol = 1e-9
    st = KMT_ST["o3_gate_off"]; sc = to_scenario(st)
    @test geos_chem_het_k(kmt_kin(1), sc, st["C"]) == 0.0      # O3 gate, row 1
    @test geos_chem_het_k(kmt_kin(4), sc, st["C"]) == 0.0      # O3 gate, row 4
    @test geos_chem_het_k(kmt_kin(2), sc, st["C"]) > 0.0       # HCl rows unaffected
    st = KMT_ST["educt_gate_off"]; sc = to_scenario(st)
    @test all(i -> geos_chem_het_k(kmt_kin(i), sc, st["C"]) == 0.0, 1:3)
    @test geos_chem_het_k(kmt_kin(5), sc, st["C"]) > 0.0       # SALCAL rows live
    st = KMT_ST["gas_zero"]; sc = to_scenario(st)
    for r in KMT_ROWS                                      # k stays finite,
        k = geos_chem_het_k(kmt_kin(r[1]), sc, st["C"])         # = k_ex[/O3] (IEEE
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
        @test GEOS_Chem_Het._kmt_gamma(kin, sc, st["C"]) == 0.0
        @test geos_chem_het_k(kin, sc, st["C"]) == 0.0
    end
end

@testset "K_MT: fixture loader + decomposition invariant" begin
    fx = joinpath(@__DIR__, "..", "fixtures", "het_k_mt_fixture.yaml")
    lb = load_and_lower(fx; rate_handlers = geos_chem_het_handlers(),
                        photo_type = Int,           # no photo rows in fixture
                        het_type = GEOS_Chem_KMT)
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
    # symbolic_rate × refreshed plan values == geos_chem_het_k, all 6 rows × states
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
        kin isa GEOS_Chem_KMT || continue
        nrow += 1
        ctx = ChemMechSim.RateCtx(mech, cvar, T, j,
                                  sum(values(rx.reactants)), nothing,
                                  nothing, Dict{Int,Any}(), nothing, Any[],
                                  Dict{Vector{Float64},Any}())
        expr = ChemMechSim.symbolic_rate(kin, rx, ctx)
        for (sname, st) in KMT_ST
            sc = to_scenario(st)
            # symbolic_rate carries the ODE fold ODE_X^(order-1) (the
            # order-2 div-o3 rows); scale the CGS reference to match
            got_ref = geos_chem_het_k(kin, sc, st["C"]) *
                      GEOS_Chem_Het.ODE_X^(sum(values(rx.reactants)) - 1)
            plan = GEOS_Chem_Het._row_plan(kin, j)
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

# ═════════════════════════════════════════════════════════════════════════════
# P3 (2026-10-31) — gc-het-aqueous / GEOS_Chem_KCld: the 6 K_CLD rows of the full
# freeze (native equations 2/2/1/2/1/3, flat index shape — no het-params).
# Reference transcribed INDEPENDENTLY from fullchem_SulfurChemFuncs.F90:
# SET_SO2 entry gate (:1069, MINDAT :932, in-cloud LWC :1063), AQCHEM_SO2
# (:3272-3541) and the K_CLD assembly (:1355), mirroring
# tests/test_het_aqueous_params.py (same sampled states).  R = 0.08205 is
# AQCHEM_SO2's own :3272 parameter — NOT the module's RGASLATM = 0.08206;
# dOH = 1e-19 [M cm³/molec] (:3273); CNVFAC = 1e3·AIRMW/(AIRDEN·AVO) (:1016)
# = 1/NUMDEN.  Two doc-vs-Fortran points the transcription follows: KaqH2O2
# carries plain HCSO2 (not FHCSO2), KaqHCHO carries P·HCHCHO·XHCHOg.
# ═════════════════════════════════════════════════════════════════════════════

k_cld_kin(i) = GEOS_Chem_KCld("K_CLD", i)

const KCLD_ST = Dict(
    "incld_base"  => _base_state(),   # T 288, LWC 0.3 g/m³, cloud pH 4
    "acid"        => _kmt_over(_base_state(), phCloud = 3.0),   # H⁺ = 1e-3
    "alkaline"    => _kmt_over(_base_state(), phCloud = 6.0),   # H⁺ = 1e-6
    "cold_cloud"  => _kmt_over(_base_state(), T = 262.0, LWC = 1.0e-6,
                               NUMDEN = 2.7e19),
    "metals_rich" => _kmt_over(_base_state(), MnII = 1.0e-5, FeIII = 2.0e-5),
    "high_alt"    => _kmt_over(_base_state(), P_atm = 0.7, NUMDEN = 1.9e19),
    # gate edges — each failing condition alone takes the WHOLE family off
    "gate_fc_off"  => _kmt_over(_base_state(), CldFr = 1.0e-5),
    "gate_T_off"   => _kmt_over(_base_state(), T = 250.0),
    "gate_lwc_off" => _kmt_over(_base_state(), LWC = 1.0e-21),
    "gate_h_off"   => _kmt_over(_base_state(), phCloud = 0.0),  # SCF:1006 marker
    "gate_so2_off" => _kmt_over(_base_state(), C = Dict("SO2" => 0.1)),
)

"""fullchem_SulfurChemFuncs transcription — SET_SO2 gate (:1069, plus the
phCloud > 0 gate-off marker — the ⑤b reading of the old H⁺ > 0 guard) →
AQCHEM_SO2 intermediates → the K_CLD(index) assembly.  Row 6 divides by
[SO2] molec/cm³ as the Fortran does (the entry gate guarantees
SO2 > MINDAT)."""
function ref_k_cld(index::Int, st)
    R, dOH = 0.08205, 1.0e-19
    cnv = 1.0 / st["NUMDEN"]
    h = 10.0^(-st["phCloud"])     # H⁺ from the pH-value member (HSF:213 form)
    (st["CldFr"] > 1.0e-4 && st["T"] > 258.0 && st["LWC"] > 1.0e-20 &&
     st["phCloud"] > 0.0 && st["C"]["SO2"] * cnv > 1.0e-20) || return 0.0
    T, P, LWC, FC = st["T"], st["P_atm"], st["LWC"], st["CldFr"]
    tref = 298.15 / T - 1.0
    Ks1 = 1.30e-2 * exp(6.75 * tref)
    Ks2 = 6.31e-8 * exp(5.05 * tref)
    xso2aq = 1.0 / (1.0 + Ks1 / h + Ks1 * Ks2 / (h * h))
    xhso3  = 1.0 / (1.0 + h / Ks1 + Ks2 / h)
    xso3   = 1.0 / (1.0 + h / Ks2 + h * h / (Ks1 * Ks2))
    HCSO2  = 1.22 * exp(10.55 * tref)
    FHCSO2 = HCSO2 * (1.0 + Ks1 / h + Ks1 * Ks2 / (h * h))
    XSO2G  = 1.0 / (1.0 + FHCSO2 * R * T * LWC)
    # HSO3- + H2O2 + H+ => SO4-- (Jacob 1986) — plain HCSO2, NOT FHCSO2
    KH2O2   = 6.31e14 * exp(-4760.0 / T)
    KH1     = 2.20e-12 * exp(-12.52 * tref)
    HCH2O2  = 7.45e4 * exp(22.21 * tref)
    FHCH2O2 = HCH2O2 * (1.0 + KH1 / h)
    XH2O2G  = 1.0 / (1.0 + FHCH2O2 * R * T * LWC)
    KAQH2O2 = KH2O2 * Ks1 * FHCH2O2 * HCSO2 * XH2O2G * XSO2G * P * LWC * R * T
    KO0 = 2.40e4
    KO1 = 3.49e12 * exp(-4830.0 / T)
    KO2 = 7.32e14 * exp(-4030.0 / T)
    HCO3 = 1.13e-2 * exp(8.51 * tref)
    XO3G = 1.0 / (1.0 + HCO3 * R * T * LWC)
    KAQO3 = (KO0 * xso2aq + KO1 * xhso3 + KO2 * xso3) * FHCSO2 * XSO2G *
            P * HCO3 * XO3G * LWC * R * T
    KAQO2 = FHCSO2 * XSO2G *
            (750.0 * st["MnII"] + 2600.0 * st["FeIII"] +
             1.0e10 * st["MnII"] * st["FeIII"]) * LWC * R * T
    KHCHO1 = 7.9e2 * exp(-16.44 * tref)
    KHCHO2 = 2.5e7 * exp(-6.04 * tref)
    KHC1   = 2.53e3 * exp(13.48 * tref)
    HCHCHO = 2.5 * exp(21.6 * tref)
    XHCHOG = 1.0 / (1.0 + HCHCHO * (1.0 + KHC1) * R * T * LWC)
    KAQHCHO = (KHCHO1 * xhso3 + KHCHO2 * xso3) * FHCSO2 * XSO2G * P *
              HCHCHO * XHCHOG * LWC * R * T
    KHMS  = 3.6e3 * exp(-15.09 * tref)
    KW1   = 1.0e-14 * exp(-22.51 * tref)
    index == 1 && return KAQH2O2 * FC * cnv
    index == 2 && return KAQO3 * FC * cnv
    index == 3 && return KAQO2 * FC                    # [1/s] — no P/CNVFAC
    index == 4 && return KAQHCHO * FC * cnv
    index == 5 && return KHMS * (KW1 / h) * 0.7 * FC   # 70 % cloud-scavenged
    return 2.65e8 * exp(-5.03 * tref) * dOH * 0.7 * FC / st["C"]["SO2"]
end

@testset "K_CLD: geos_chem_het_k (transcription path) vs Fortran" begin
    for (sname, st) in KCLD_ST
        sc = to_scenario(st)
        for i in 1:6
            kcheck("K_CLD($i)/$sname", geos_chem_het_k(k_cld_kin(i), sc, st["C"]),
                   ref_k_cld(i, st))
        end
    end
end

@testset "K_CLD: gate edges + speciation pins" begin
    # every gate state: the WHOLE family is exactly 0
    for sname in ("gate_fc_off", "gate_T_off", "gate_lwc_off", "gate_h_off",
                  "gate_so2_off")
        st = KCLD_ST[sname]
        sc = to_scenario(st)
        for i in 1:6
            @test geos_chem_het_k(k_cld_kin(i), sc, st["C"]) == 0.0
        end
    end
    # zero-perturbation default: HetScenario()'s documented LWC = 0 (a
    # layerless box) zeroes the family regardless of the state
    c = _base_state()["C"]
    for i in 1:6
        @test geos_chem_het_k(k_cld_kin(i), HetScenario(), c) == 0.0
    end
    # the SO2 v/v floor: MINDAT·NUMDEN = 1e-20·2.5e19 = 0.25 molec/cm³
    st = _base_state()
    sc = to_scenario(st)
    @test geos_chem_het_k(k_cld_kin(1), sc, merge(c, Dict("SO2" => 0.3))) > 0.0
    @test geos_chem_het_k(k_cld_kin(1), sc, merge(c, Dict("SO2" => 0.2))) == 0.0
    # row-6 ÷[SO2] compensation (SDE 2023-10-21): the FLUX coefficient
    # k6·[SO2] is [SO2]-independent
    a = geos_chem_het_k(k_cld_kin(6), sc, merge(c, Dict("SO2" => 1.0e10)))
    b = geos_chem_het_k(k_cld_kin(6), sc, merge(c, Dict("SO2" => 1.0e11)))
    @test a * 1.0e10 ≈ b * 1.0e11 rtol = 1e-12
    # pH pins: row 5 (HMS + OH⁻) scales exactly ∝ 1/H⁺ at fixed T; the O3
    # channel switches HSO3⁻ → SO3²⁻ as the droplet alkalinizes (Hoffmann
    # pH switch — KO2·XSO3 overtakes KO1·XHSO3 between pH 4 and 6)
    acid = to_scenario(KCLD_ST["acid"])
    alk  = to_scenario(KCLD_ST["alkaline"])
    @test geos_chem_het_k(k_cld_kin(5), acid, c) * 10 ≈
          geos_chem_het_k(k_cld_kin(5), sc, c) rtol = 1e-12
    @test geos_chem_het_k(k_cld_kin(2), alk, c) >
          100 * geos_chem_het_k(k_cld_kin(2), acid, c)
    # speciation transcription: the three S(IV) ionization fractions sum
    # to 1 at every on-state (a denominator typo breaks the identity)
    for (sname, st) in KCLD_ST
        startswith(sname, "gate_") && continue
        T, h = st["T"], 10.0^(-st["phCloud"])
        tref = 298.15 / T - 1.0
        Ks1 = 1.30e-2 * exp(6.75 * tref)
        Ks2 = 6.31e-8 * exp(5.05 * tref)
        a0 = 1.0 / (1.0 + Ks1 / h + Ks1 * Ks2 / (h * h))
        a1 = 1.0 / (1.0 + h / Ks1 + Ks2 / h)
        a2 = 1.0 / (1.0 + h / Ks2 + h * h / (Ks1 * Ks2))
        @test a0 + a1 + a2 ≈ 1.0 atol = 1e-12
    end
end

@testset "K_CLD: fixture loader + decomposition invariant (6 rows)" begin
    fx = joinpath(@__DIR__, "..", "fixtures", "het_k_cld_fixture.yaml")
    lb = load_and_lower(fx; rate_handlers = geos_chem_het_handlers(),
                        photo_type = Int,           # no photo rows in fixture
                        het_type = GEOS_Chem_KCld)
    @test length(lb.hets) == 6
    @test [h.order for h in lb.hets] == [2, 2, 1, 2, 1, 3]
    @test [h.kin.index for h in lb.hets] == [1, 2, 3, 4, 5, 6]
    # every minted parameter defaults 0 (zero-perturbation); NO T parameter
    # — needs_T(GEOS_Chem_KCld) = false, the whole chain resolves per tick into
    # shared params (the halide-fixture precedent; uptake/K_MT keep √T in
    # the resistor and DO mint T).  29 shared chain knobs + row 6's
    # row-local k_{j}_so2inv = 30 minted names.
    sys = lb.sys
    params = MTK.parameters(sys)
    @test !any(p -> String(getname(p)) == "T", params)
    @test length(params) == 30
    for p in params
        @test iszero(MTK.getdefault(p))
    end
    # decomposition (the numfold machinery): symbolic_rate × refreshed plan
    # values == geos_chem_het_k — gate states fold exact zeros through the pure
    # product RHS, 6 rows × the 11 KCLD states
    numfold(y) = begin
        y = try MTK.value(y) catch; y end
        y isa Real ? y :
        MTK.istree(y) ? MTK.operation(y)(map(numfold, MTK.arguments(y))...) : y
    end
    pindex = Dict(String(getname(p)) => p for p in params)
    mech = lb.mech
    ns = length(mech.species)
    cs = only(MTK.@variables cs[1:ns])
    cvar = Dict(mech.species[i].id => cs[i] for i in 1:ns)
    csub = Dict(cs[i] => 1.0 for i in 1:ns)   # mass action divided out
    nrow, worst = 0, 0.0
    for (j, rx) in enumerate(mech.reactions)
        kin = rx.kinetics
        kin isa GEOS_Chem_KCld || continue
        nrow += 1
        ctx = ChemMechSim.RateCtx(mech, cvar, nothing, j,
                                  sum(values(rx.reactants)), nothing,
                                  nothing, Dict{Int,Any}(), nothing, Any[],
                                  Dict{Vector{Float64},Any}())
        expr = ChemMechSim.symbolic_rate(kin, rx, ctx)
        for (sname, st) in KCLD_ST
            sc = to_scenario(st)
            # ODE fold ODE_X^(order-1): rows 1/2/4 order 2 (×X), row 6
            # order 3 (×X²); rows 3/5 order 1 (×1)
            got_ref = geos_chem_het_k(kin, sc, st["C"]) *
                      GEOS_Chem_Het.ODE_X^(sum(values(rx.reactants)) - 1)
            plan = GEOS_Chem_Het._row_plan(kin, j)
            sub = Dict(pindex[String(n)] => fn(sc, st["C"]) for (n, fn) in plan)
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
    println("K_CLD decomposition: ", nrow, " rows × ", length(KCLD_ST),
            " states, worst rel err ", worst)
end

# ═════════════════════════════════════════════════════════════════════════════
# P2 (2026-10-31) — gc-het-halide-uptake: the 33 functions / 41 rows of the
# full freeze (mechanisms/geoschem_14.5.0/geoschem_fullchem_het.yaml), loaded through
# the merged handler table.  References transcribed INDEPENDENTLY from
# fullchem_RateLawFuncs.F90 :803-2542, mirroring tests/test_het_halide_params.py
# (same 8 Schwartz-γ template kernels, same 7 sampled states).
#
# Return semantics differ from the Python evaluator BY DESIGN on the 26
# stripped rows: geos_chem_het_k returns the option-B effective FIRST-order rate
# (kII·[educt], s⁻¹) for prescribed-educt rows, so their references append the
# SAME `* st["C"][educt]` fold the uptake references use; the 15 state rows
# (state-second-order — H2O/HCl/HBr/SO2 educts stay in the equation) return
# the bare second-order kII with the tail (HOCl SO2 rows) multiplied after
# kIIR1Ltd.  The 4 Ibrkdn functions cover all 12 real call sites
# (fullchem.eqn :1757-1768: γ per species IONO 0.02 / IONO2 0.01 / HOI 0.01,
# ratio per function 0.15/0.15/0.85/0.85).
# ═════════════════════════════════════════════════════════════════════════════

const HAL_MW = Dict("BrNO3" => 141.91, "ClNO3" => 97.45, "ClNO2" => 81.45,
                    "HOCl" => 52.45, "HOBr" => 96.91, "IONO" => 172.91,
                    "IONO2" => 188.91, "HOI" => 143.89)

const HAL_RSTARG = 8.31446          # J/(mol·K)
const HAL_R_LBAR = HAL_RSTARG / 100.0     # L·bar/(mol·K) — pairs with H_X [M/bar]
const HAL_CON_ATM_BAR = 1.0 / 1.01325
const HAL_INV_T298 = 1.0 / 298.15
cavg_f(mw, T) = sqrt(8.0 * HAL_RSTARG * T / (pi * (mw * 1.0e-3))) * 100.0
# Br2_Yield (:1490) — Y clamped to [0, 0.9], 0 at ratio <= 0
br2_yield_f(r) = r > 0.0 ? clamp(0.41 * log10(r) + 2.25, 0.0, 0.9) : 0.0

# —— the 8 gamma templates (verbatim; shared by every reference) ————————————

# Gam_ClNO2 (:868) -> (γ, branchCl, branchBr); ph >= 2 zeroes the Cl- path
gam_clno2_f(radius, ph, c_cl, c_br, T) = begin
    cavg = cavg_f(HAL_MW["ClNO2"], T)
    h_x = 4.5e-2 * HAL_CON_ATM_BAR            # Henry [M/bar]
    k_cl = ph >= 2.0 ? 0.0 : 1.0e7 * c_cl
    k_br = (1.01e-1 / (h_x * h_x * 1.0e-5)) * c_br
    k_tot = k_cl + k_br
    (gamma, br_cl, br_br) = (0.0, 0.0, 0.0)
    if k_tot > 0.0
        l_r = sqrt(1.0e-5 / k_tot)
        gb = 4.0 * HAL_R_LBAR * T * h_x * l_r * k_tot / cavg
        gb *= reactodiff_f(radius, l_r)
        gamma = 1.0 / (1.0 / 0.01 + 1.0 / gb)
        br_cl = k_cl / k_tot
        br_br = k_br / k_tot
    end
    (gamma, br_cl, br_br)
end

# Gam_ClNO3_Aer (:1095) -> (γ, branchBr) — no ReactoDiff_Corr
gam_clno3_aer_f(c_br, T) = begin
    cavg = cavg_f(HAL_MW["ClNO3"], T)
    k_br = 1.0e12 * c_br
    k_tot = 1.2e5^2 + k_br                    # always > 0
    gb = 4.0 * HAL_R_LBAR * T * sqrt(k_tot * 5.0e-6) / cavg
    (1.0 / (1.0 / 0.108 + 1.0 / gb), k_br / k_tot)
end

# Gam_ClNO3_Ice (:1135) -> (γ, brHCl, brHBr, brH2O) — no guard
gam_clno3_ice_f(hcl, hbr, hno3, T) = begin
    cavg = cavg_f(HAL_MW["ClNO3"], T)
    g1 = 0.24 * hcl
    g2 = 0.56 * hbr
    h2os = 1.0e15 - 3.0 * 2.7e14 * hno3
    kks = 4.0 * 5.2e-17 * exp(2032.0 / T)
    twenty = 1.0 / 0.5                        # = 2.0 ("= 20" in an F90 comment)
    g3 = 1.0 / (twenty + cavg / (kks * h2os))
    gamma = g1 + g2 + g3
    (gamma, g1 / gamma, g2 / gamma, g3 / gamma)
end

# Gam_HOBr_Aer (:1505) -> γ
gam_hobr_aer_f(radius, c_hp, c_cl, c_br, T) = begin
    h_x = (1.3e3 * HAL_CON_ATM_BAR) * exp(4000.0 * (1.0 / T - HAL_INV_T298))
    cavg = cavg_f(HAL_MW["HOBr"], T)
    hp1 = clamp(c_hp, 1.0e-9, 1.0e-6)
    hp2 = clamp(c_hp, 1.0e-6, 1.0e-2)
    k_cl = 2.3e10 * c_cl * hp1
    k_br = 1.6e10 * c_br * hp2
    k_tot = k_cl + k_br
    gamma = 0.0
    if k_tot > 0.0
        l_r = sqrt(1.4e-5 / k_tot)
        gb = 4.0 * HAL_R_LBAR * T * h_x * l_r * k_tot / cavg
        gb *= reactodiff_f(radius, l_r)
        gamma = 1.0 / (1.0 / 0.6 + 1.0 / gb)
    end
    gamma
end

# Gam_HOBr_Cld (:1553) -> (γ, k_Cl, k_Br, k_HSO3, k_SO3, k_tot)
gam_hobr_cld_f(cl_cld, br_cld, hso3, so3, hp_lcl, r_liq, T) = begin
    h_x = (1.3e3 * HAL_CON_ATM_BAR) * exp(4000.0 * (1.0 / T - HAL_INV_T298))
    cavg = cavg_f(HAL_MW["HOBr"], T)
    hp1 = clamp(hp_lcl, 1.0e-9, 1.0e-6)
    hp2 = clamp(hp_lcl, 1.0e-6, 1.0e-2)
    k_cl = 2.3e10 * cl_cld * hp1
    k_br = 1.6e10 * br_cld * hp2
    k_hso3 = 2.6e7 * hso3
    k_so3 = 5.0e9 * so3
    k_tot = k_cl + k_br + k_hso3 + k_so3
    gamma = 0.0
    if k_tot > 0.0
        l_r = sqrt(1.4e-5 / k_tot)
        gb = 4.0 * HAL_R_LBAR * T * h_x * l_r * k_tot / cavg
        gb *= reactodiff_f(r_liq, l_r)
        gamma = 1.0 / (1.0 / 0.6 + 1.0 / gb)
    end
    (gamma, k_cl, k_br, k_hso3, k_so3, k_tot)
end

# Gam_HOBr_Ice (:1607) -> (γ, brHCl, brHBr)
gam_hobr_ice_f(hcl, hbr, T) = begin
    g_hcl = 0.25 * hcl
    g_hbr = 4.8e-4 * exp(1240.0 / T) * hbr
    gamma = g_hcl + g_hbr
    gamma > 0.0 ? (gamma, g_hcl / gamma, g_hbr / gamma) : (0.0, 0.0, 0.0)
end

# Gam_HOCl_Cld (:2072) -> (γ, brCl, brSO3) — branches live in the k_tot > 0
# guard (Fortran initializes them 0, NOT 0/0)
gam_hocl_cld_f(hp_lcl, cl_cld, tso3, r_liq, T) = begin
    k_cl = 1.5e4 * hp_lcl * cl_cld
    k_so3 = 2.8e5 * tso3
    k_tot = k_cl + k_so3
    (gamma, br_cl, br_so3) = (0.0, 0.0, 0.0)
    if k_tot > 0.0
        cavg = cavg_f(HAL_MW["HOCl"], T)
        h_x = (6.5e2 * HAL_CON_ATM_BAR) * exp(5900.0 * (1.0 / T - HAL_INV_T298))
        l_r = sqrt(2.0e-5 / k_tot)
        gb = 4.0 * HAL_R_LBAR * T * h_x * l_r * k_tot / cavg
        gb *= reactodiff_f(r_liq, l_r)
        gamma = 1.0 / (1.0 / 0.8 + 1.0 / gb)
        br_cl = k_cl / k_tot
        br_so3 = k_so3 / k_tot
    end
    (gamma, br_cl, br_so3)
end

# Gam_HOCl_Aer (:2119) -> γ — 0 if C_Cl <= 0
gam_hocl_aer_f(radius, c_hp, c_cl, T) = begin
    c_cl > 0.0 || return 0.0
    cavg = cavg_f(HAL_MW["HOCl"], T)
    h_x = (6.5e2 * HAL_CON_ATM_BAR) * exp(5900.0 * (1.0 / T - HAL_INV_T298))
    k_ter = 1.5e4
    l_r = sqrt(2.0e-5 / (k_ter * c_hp * c_cl))
    gb = 4.0 * HAL_R_LBAR * T * h_x * l_r * k_ter * c_hp * c_cl / cavg
    gb *= reactodiff_f(radius, l_r)
    1.0 / (1.0 / 0.8 + 1.0 / gb)
end

# —— the repeated call patterns ——————————————————————————————————————————————

_clno2_cld_f(st, frac) = begin
    g, _, br_br = gam_clno2_f(st["rLiq"], st["phCloud"], st["Cl_conc_Cld"],
                              st["Br_conc_Cld"], st["T"])
    (g, br_br * frac)
end

_clno3_ice_f(st) = gam_clno3_ice_f(st["HCl_theta"], st["HBr_theta"],
                                   st["HNO3_theta"], st["T"])

_hobr_cld_f(st) = gam_hobr_cld_f(st["Cl_conc_Cld"], st["Br_conc_Cld"],
                                 st["HSO3_aq"], st["SO3_aq"],
                                 st["H_conc_lCl"], st["rLiq"], st["T"])

# the trop-cloud Br2 switch: branch = branch_0 · (Y if ratio <= 5e-4 else hi),
# form=true -> yield, form=false -> 1-minus-yield
_hobr_cld_branch_f(st, hi, form) = begin
    g, k_cl, k_br, _, _, k_tot = _hobr_cld_f(st)
    branch_0 = safe_div_f(k_cl + k_br, k_tot, 0.0)
    if st["Br_over_Cl_Cld"] <= 5.0e-4
        y = br2_yield_f(st["Br_over_Cl_Cld"])
        (g, branch_0 * (form ? y : 1.0 - y))
    else
        (g, branch_0 * hi)
    end
end

# the clear-sky Br2 switch (no branch_0 factor)
_hobr_aer_branch_f(st, ratio_field, hi, form) = begin
    r = st[ratio_field]
    r <= 5.0e-4 ? (form ? br2_yield_f(r) : 1.0 - br2_yield_f(r)) : hi
end

_hocl_cld_f(st) = gam_hocl_cld_f(st["H_conc_lCl"], st["Cl_conc_Cld"],
                                 st["TSO3_aq"], st["rLiq"], st["T"])

# —— Fortran reference bodies (per function) ————————————————————————————————

ref_brno3_h2o(st) = begin                       # :803 — STATE row (H2O)
    sr = sqrt(HAL_MW["BrNO3"])
    gam_liq = 0.0021 * st["T"] - 0.561          # Deiber 2004 — NO MAX guard
    gam_ice = 5.3e-4 * exp(1100.0 / st["T"])
    k  = ars_l1k_f(st["ClearFr"] * st["xArea"]["SUL"], st["xRadi"]["SUL"],
                   gam_liq, sr, st)
    k += ars_l1k_f(st["ClearFr"] * st["xArea"]["SSA"], st["xRadi"]["SSA"],
                   gam_liq, sr, st)
    k += ars_l1k_f(st["ClearFr"] * st["xArea"]["SSC"], st["xRadi"]["SSC"],
                   gam_liq, sr, st)
    k += st["xArea"]["SLA"] * st["KHETI_SLA"][6]
    k += ars_l1k_f(st["ClearFr"] * st["xArea"]["IIC"], st["xRadi"]["IIC"],
                   st["natSurface"] ? 0.001 : 0.3, sr, st)
    k += cloud_het_f(st, sr, gam_liq, gam_ice, 1.0, 1.0)
    kiir1_ltd_f(st["C"]["BrNO3"], st["C"]["H2O"], k)         # bare kII
end

ref_brno3_hcl(st) = begin                       # :836 — STATE row (HCl)
    sr = sqrt(HAL_MW["BrNO3"])
    k = 0.0
    if st["stratBox"]
        k += ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], 0.9, sr, st)
        k += st["xArea"]["SLA"] * st["KHETI_SLA"][7]
        k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"], 0.3, sr, st)
    end
    kiir1_ltd_f(st["C"]["BrNO3"], st["C"]["HCl"], k)         # bare kII
end

ref_clno2_brsala(st) = begin                    # :916 — STRIPPED (BrSALA)
    sr = sqrt(HAL_MW["ClNO2"])
    k = 0.0
    if !st["stratBox"]
        g, br = _clno2_cld_f(st, st["frac_Br_CldA"])
        k += cloud_het_f(st, sr, g, 0.0, br, 0.0)
    end
    g, _, br_br = gam_clno2_f(st["aClRadi"], st["phSSA1"],
                              st["Cl_conc_SSA"], st["Br_conc_SSA"], st["T"])
    k += ars_l1k_f(st["ClearFr"] * st["aClArea"], st["aClRadi"], g, sr, st) *
        br_br
    kiir1_ltd_f(st["C"]["ClNO2"], st["C"]["BrSALA"], k) * st["C"]["BrSALA"]
end

ref_clno2_brsalc(st) = begin                    # :949 — STRIPPED (BrSALC)
    sr = sqrt(HAL_MW["ClNO2"])
    k = 0.0
    if !st["stratBox"]
        g, br = _clno2_cld_f(st, st["frac_Br_CldC"])
        k += cloud_het_f(st, sr, g, 0.0, br, 0.0)
    end
    g, _, br_br = gam_clno2_f(st["xRadi"]["SSC"], st["phSSA2"],
                              st["Cl_conc_SSC"], st["Br_conc_SSC"], st["T"])
    k += ars_l1k_f(st["ClearFr"] * st["xArea"]["SSC"], st["xRadi"]["SSC"],
                   g, sr, st) * br_br
    kiir1_ltd_f(st["C"]["ClNO2"], st["C"]["BrSALC"], k) * st["C"]["BrSALC"]
end

ref_clno2_hbr(st) = begin                       # :982 — STATE row (HBr)
    sr = sqrt(HAL_MW["ClNO2"])
    k = 0.0
    if !st["stratBox"]
        g, br = _clno2_cld_f(st, st["frac_Br_CldG"])
        k += cloud_het_f(st, sr, g, 0.0, br, 0.0)
    end
    kiir1_ltd_f(st["C"]["ClNO2"], st["C"]["HBr"], k)         # bare kII
end

ref_clno2_salacl(st) = begin                    # :1007 — STRIPPED (SALACL)
    sr = sqrt(HAL_MW["ClNO2"])
    k = 0.0
    if !st["stratBox"]
        g, br_cl, _ = gam_clno2_f(st["rLiq"], st["phCloud"],
                                  st["Cl_conc_Cld"], st["Br_conc_Cld"],
                                  st["T"])
        k += cloud_het_f(st, sr, g, 0.0, br_cl * st["frac_Cl_CldA"], 0.0)
    end
    g, br_cl, _ = gam_clno2_f(st["aClRadi"], st["phSSA1"],
                              st["Cl_conc_SSA"], st["Br_conc_SSA"], st["T"])
    k += ars_l1k_f(st["ClearFr"] * st["aClArea"], st["aClRadi"], g, sr, st) *
        br_cl
    kiir1_ltd_f(st["C"]["ClNO2"], st["C"]["SALACL"], k) * st["C"]["SALACL"]
end

ref_clno2_salccl(st) = begin                    # :1040 — STRIPPED (SALCCL)
    sr = sqrt(HAL_MW["ClNO2"])
    k = 0.0
    if !st["stratBox"]
        g, br_cl, _ = gam_clno2_f(st["rLiq"], st["phCloud"],
                                  st["Cl_conc_Cld"], st["Br_conc_Cld"],
                                  st["T"])
        k += cloud_het_f(st, sr, g, 0.0, br_cl * st["frac_Cl_CldC"], 0.0)
    end
    kiir1_ltd_f(st["C"]["ClNO2"], st["C"]["SALCCL"], k) * st["C"]["SALCCL"]
end

ref_clno2_hcl(st) = begin                       # :1066 — STATE row (HCl)
    sr = sqrt(HAL_MW["ClNO2"])
    k = 0.0
    if !st["stratBox"]
        g, br_cl, _ = gam_clno2_f(st["rLiq"], st["phCloud"],
                                  st["Cl_conc_Cld"], st["Br_conc_Cld"],
                                  st["T"])
        k += cloud_het_f(st, sr, g, 0.0, br_cl * st["frac_Cl_CldG"], 0.0)
    end
    kiir1_ltd_f(st["C"]["ClNO2"], st["C"]["HCl"], k)         # bare kII
end

ref_clno3_h2o(st) = begin                       # :1172 — STATE row (H2O)
    sr = sqrt(HAL_MW["ClNO3"])
    g, br_br = gam_clno3_aer_f(st["Br_conc_SSA"], st["T"])
    branch = (1.0 - br_br) * (1.0 - st["frac_SALACL"])
    k = ars_l1k_f(st["ClearFr"] * st["aClArea"], st["aClRadi"], g, sr, st) *
        branch
    k += st["xArea"]["SLA"] * st["KHETI_SLA"][3]
    k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"],
                   st["natSurface"] ? 0.004 : 0.3, sr, st)
    if !st["stratBox"]
        g, br_br = gam_clno3_aer_f(st["Br_conc_Cld"], st["T"])
        g_ice, _, _, br_h2o = _clno3_ice_f(st)
        k += cloud_het_f(st, sr, g, g_ice, 1.0 - br_br, br_h2o)
    end
    kiir1_ltd_f(st["C"]["ClNO3"], st["C"]["H2O"], k)         # bare kII
end

ref_clno3_hcl(st) = begin                       # :1217 — STATE row (HCl)
    sr = sqrt(HAL_MW["ClNO3"])
    k = 0.0
    if st["stratBox"]
        k += ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], 1.0e-5, sr, st)
        k += st["xArea"]["SLA"] * st["KHETI_SLA"][4]
        k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"],
                       st["natSurface"] ? 0.2 : 0.3, sr, st)
    else
        # NOTE: no ClNO3 + HCl in tropospheric LIQUID cloud (gamLiq 0)
        g_ice, br_hcl, _, _ = _clno3_ice_f(st)
        k += cloud_het_f(st, sr, 0.0, g_ice, 0.0, br_hcl)
    end
    kiir1_ltd_f(st["C"]["ClNO3"], st["C"]["HCl"], k)         # bare kII
end

ref_clno3_hbr(st) = begin                       # :1256 — STATE row (HBr)
    sr = sqrt(HAL_MW["ClNO3"])
    k = 0.0
    if st["stratBox"]
        k += st["xArea"]["SLA"] * st["KHETI_SLA"][5]
        k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"], 0.3, sr, st)
    else
        g, br_br = gam_clno3_aer_f(st["Br_conc_Cld"], st["T"])
        g_ice, _, br_hbr, _ = _clno3_ice_f(st)
        k = cloud_het_f(st, sr, g, g_ice, br_br * st["frac_Br_CldG"], br_hbr)
    end
    kiir1_ltd_f(st["C"]["ClNO3"], st["C"]["HBr"], k)         # bare kII
end

ref_clno3_brsala(st) = begin                    # :1298 — STRIPPED (BrSALA)
    sr = sqrt(HAL_MW["ClNO3"])
    k = 0.0
    if !st["stratBox"]
        g, br_br = gam_clno3_aer_f(st["Br_conc_Cld"], st["T"])
        k += cloud_het_f(st, sr, g, 0.0, br_br * st["frac_Br_CldA"], 0.0)
    end
    g, br_br = gam_clno3_aer_f(st["Br_conc_SSA"], st["T"])
    k += ars_l1k_f(st["ClearFr"] * st["aClArea"], st["aClRadi"], g, sr, st) *
        br_br
    kiir1_ltd_f(st["C"]["ClNO3"], st["C"]["BrSALA"], k) * st["C"]["BrSALA"]
end

ref_clno3_brsalc(st) = begin                    # :1334 — STRIPPED (BrSALC)
    sr = sqrt(HAL_MW["ClNO3"])
    k = 0.0
    if !st["stratBox"]
        g, br_br = gam_clno3_aer_f(st["Br_conc_Cld"], st["T"])
        k += cloud_het_f(st, sr, g, 0.0, br_br * st["frac_Br_CldC"], 0.0)
    end
    g, br_br = gam_clno3_aer_f(st["Br_conc_SSC"], st["T"])
    k += ars_l1k_f(st["ClearFr"] * st["xArea"]["SSC"], st["xRadi"]["SSC"],
                   g, sr, st) * br_br
    kiir1_ltd_f(st["C"]["ClNO3"], st["C"]["BrSALC"], k) * st["C"]["BrSALC"]
end

ref_clno3_salacl(st) = begin                    # :1370 — STRIPPED (SALACL)
    st["stratBox"] && return 0.0
    sr = sqrt(HAL_MW["ClNO3"])
    g, br_br = gam_clno3_aer_f(st["Br_conc_SSA"], st["T"])
    branch = (1.0 - br_br) * st["frac_SALACL"]
    k = ars_l1k_f(st["ClearFr"] * st["aClArea"], st["aClRadi"], g, sr, st) *
        branch
    kiir1_ltd_f(st["C"]["ClNO3"], st["C"]["SALACL"], k) * st["C"]["SALACL"]
end

ref_clno3_salccl(st) = begin                    # :1395 — STRIPPED (SALCCL)
    st["stratBox"] && return 0.0
    sr = sqrt(HAL_MW["ClNO3"])
    g, br_br = gam_clno3_aer_f(st["Br_conc_SSC"], st["T"])
    branch = 1.0 - br_br           # NO frac factor on the coarse bin
    # Fortran :1408 area = ClearFr * xArea(SSC) — ClearFr IS applied (only
    # the frac_SALACL branch factor is absent vs the SALACL analog)
    k = ars_l1k_f(st["ClearFr"] * st["xArea"]["SSC"], st["xRadi"]["SSC"],
                  g, sr, st) * branch
    kiir1_ltd_f(st["C"]["ClNO3"], st["C"]["SALCCL"], k) * st["C"]["SALCCL"]
end

ref_hobr_hbr(st) = begin                        # :1633 — STATE row (HBr)
    sr = sqrt(HAL_MW["HOBr"])
    k = 0.0
    if st["stratBox"]
        k += ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], 0.25, sr, st)
        k += st["xArea"]["SLA"] * st["KHETI_SLA"][11]
        k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"],
                       st["natSurface"] ? 0.001 : 0.3, sr, st)
    else
        g_liq, branch = _hobr_cld_branch_f(st, 0.9, true)
        g_ice, _, br_hbr = gam_hobr_ice_f(st["HCl_theta"], st["HBr_theta"],
                                          st["T"])
        k += cloud_het_f(st, sr, g_liq, g_ice,
                         branch * st["frac_Br_CldG"], br_hbr)
    end
    kiir1_ltd_f(st["C"]["HOBr"], st["C"]["HBr"], k)          # bare kII
end

ref_hobr_hcl(st) = begin                        # :1696 — STATE row (HCl)
    sr = sqrt(HAL_MW["HOBr"])
    k = 0.0
    if st["stratBox"]
        k += ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], 0.2, sr, st)
        k += st["xArea"]["SLA"] * st["KHETI_SLA"][10]
        k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"],
                       st["natSurface"] ? 0.1 : 0.3, sr, st)
    else
        g_liq, branch = _hobr_cld_branch_f(st, 0.1, false)
        g_ice, br_hcl, _ = gam_hobr_ice_f(st["HCl_theta"], st["HBr_theta"],
                                          st["T"])
        k += cloud_het_f(st, sr, g_liq, g_ice,
                         branch * st["frac_Cl_CldG"], br_hcl)
    end
    kiir1_ltd_f(st["C"]["HOBr"], st["C"]["HCl"], k)          # bare kII
end

ref_hobr_brsala(st) = begin                     # :1759 — STRIPPED (BrSALA)
    sr = sqrt(HAL_MW["HOBr"])
    k = 0.0
    if !st["stratBox"]
        g_liq, branch = _hobr_cld_branch_f(st, 0.9, true)
        k += cloud_het_f(st, sr, g_liq, 0.0,
                         branch * st["frac_Br_CldA"], 0.0)
    end
    if st["SSA_is_Acid"]
        g_aer = gam_hobr_aer_f(st["aClRadi"], st["H_conc_SSA"],
                               st["Cl_conc_SSA"], st["Br_conc_SSA"], st["T"])
        branch = _hobr_aer_branch_f(st, "Br_over_Cl_SSA", 0.9, true)
        area = st["ClearFr"] * st["aClArea"] * st["f_Acid_SSA"]
        k += ars_l1k_f(area, st["aClRadi"], g_aer, sr, st) * branch
    end
    kiir1_ltd_f(st["C"]["HOBr"], st["C"]["BrSALA"], k) * st["C"]["BrSALA"]
end

ref_hobr_brsalc(st) = begin                     # :1819 — STRIPPED (BrSALC)
    sr = sqrt(HAL_MW["HOBr"])
    k = 0.0
    if !st["stratBox"]
        g_liq, branch = _hobr_cld_branch_f(st, 0.9, true)
        k += cloud_het_f(st, sr, g_liq, 0.0,
                         branch * st["frac_Br_CldC"], 0.0)
    end
    if st["SSC_is_Acid"]
        g_aer = gam_hobr_aer_f(st["xRadi"]["SSC"], st["H_conc_SSC"],
                               st["Cl_conc_SSC"], st["Br_conc_SSC"], st["T"])
        branch = _hobr_aer_branch_f(st, "Br_over_Cl_SSC", 0.9, true)
        area = st["ClearFr"] * st["xArea"]["SSC"] * st["f_Acid_SSC"]
        k += ars_l1k_f(area, st["xRadi"]["SSC"], g_aer, sr, st) * branch
    end
    kiir1_ltd_f(st["C"]["HOBr"], st["C"]["BrSALC"], k) * st["C"]["BrSALC"]
end

ref_hobr_salacl(st) = begin                     # :1879 — STRIPPED (SALACL)
    sr = sqrt(HAL_MW["HOBr"])
    k = 0.0
    if !st["stratBox"]
        g_liq, branch = _hobr_cld_branch_f(st, 0.1, false)
        k += cloud_het_f(st, sr, g_liq, 0.0,
                         branch * st["frac_Cl_CldA"], 0.0)
    end
    if st["SSA_is_Acid"]
        g_aer = gam_hobr_aer_f(st["aClRadi"], st["H_conc_SSA"],
                               st["Cl_conc_SSA"], st["Br_conc_SSA"], st["T"])
        branch = _hobr_aer_branch_f(st, "Br_over_Cl_SSA", 0.1, false)
        area = st["ClearFr"] * st["aClArea"] * st["f_Acid_SSA"]
        k += ars_l1k_f(area, st["aClRadi"], g_aer, sr, st) * branch
    end
    kiir1_ltd_f(st["C"]["HOBr"], st["C"]["SALACL"], k) * st["C"]["SALACL"]
end

ref_hobr_salccl(st) = begin                     # :1939 — STRIPPED (SALCCL)
    sr = sqrt(HAL_MW["HOBr"])
    k = 0.0
    if !st["stratBox"]
        g_liq, branch = _hobr_cld_branch_f(st, 0.1, false)
        k += cloud_het_f(st, sr, g_liq, 0.0,
                         branch * st["frac_Cl_CldC"], 0.0)
    end
    if st["SSC_is_Acid"]
        g_aer = gam_hobr_aer_f(st["xRadi"]["SSC"], st["H_conc_SSC"],
                               st["Cl_conc_SSC"], st["Br_conc_SSC"], st["T"])
        branch = _hobr_aer_branch_f(st, "Br_over_Cl_SSC", 0.1, false)
        area = st["ClearFr"] * st["xArea"]["SSC"] * st["f_Acid_SSC"]
        k += ars_l1k_f(area, st["xRadi"]["SSC"], g_aer, sr, st) * branch
    end
    kiir1_ltd_f(st["C"]["HOBr"], st["C"]["SALCCL"], k) * st["C"]["SALCCL"]
end

function _hobr_so2(st, which)                   # :1999 / :2034 — STATE (SO2)
    sr = sqrt(HAL_MW["HOBr"])
    k = 0.0
    if !st["stratBox"]
        g, k_cl, k_br, k_hso3, k_so3, k_tot = _hobr_cld_f(st)
        br = safe_div_f(which ? k_hso3 : k_so3, k_tot, 0.0)
        k += cloud_het_f(st, sr, g, 0.0, br, 0.0)
    end
    kiir1_ltd_f(st["C"]["HOBr"], st["C"]["SO2"], k)   # bare kII, NO tail
end

ref_hobr_hso3m(st) = _hobr_so2(st, true)
ref_hobr_so3mm(st) = _hobr_so2(st, false)

ref_hocl_hcl(st) = begin                        # :2156 — STATE row (HCl)
    sr = sqrt(HAL_MW["HOCl"])
    k = 0.0
    if st["stratBox"]
        k += ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], 0.8, sr, st)
        k += st["xArea"]["SLA"] * st["KHETI_SLA"][8]
        k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"],
                       st["natSurface"] ? 0.1 : 0.2, sr, st)
        return kiir1_ltd_f(st["C"]["HOCl"], st["C"]["HCl"], k)
    end
    g, br_cl, _ = _hocl_cld_f(st)
    g_ice = 0.22 * st["HCl_theta"]
    k += cloud_het_f(st, sr, g, g_ice, br_cl * st["frac_Cl_CldG"], 1.0)
    kiir1_ltd_f(st["C"]["HOCl"], st["C"]["HCl"], k)          # bare kII
end

ref_hocl_hbr(st) = begin                        # :2204 — STATE row (HBr)
    sr = sqrt(HAL_MW["HOCl"])
    k = 0.0
    if st["stratBox"]
        k += ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], 0.8, sr, st)
        k += st["xArea"]["SLA"] * st["KHETI_SLA"][9]
        k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"], 0.3, sr, st)
    end
    kiir1_ltd_f(st["C"]["HOCl"], st["C"]["HBr"], k)          # bare kII
end

ref_hocl_salacl(st) = begin                     # :2238 — STRIPPED (SALACL)
    sr = sqrt(HAL_MW["HOCl"])
    k = 0.0
    if !st["stratBox"]
        g, br_cl, _ = _hocl_cld_f(st)
        k += cloud_het_f(st, sr, g, 0.0, br_cl * st["frac_Cl_CldA"], 0.0)
    end
    if st["SSA_is_Acid"]
        g = gam_hocl_aer_f(st["aClRadi"], st["H_conc_SSA"],
                           st["Cl_conc_SSA"], st["T"])
        area = st["ClearFr"] * st["aClArea"] * st["f_Acid_SSA"]
        k += ars_l1k_f(area, st["aClRadi"], g, sr, st)
    end
    kiir1_ltd_f(st["C"]["HOCl"], st["C"]["SALACL"], k) * st["C"]["SALACL"]
end

ref_hocl_salccl(st) = begin                     # :2273 — STRIPPED (SALCCL)
    sr = sqrt(HAL_MW["HOCl"])
    k = 0.0
    if !st["stratBox"]
        g, br_cl, _ = _hocl_cld_f(st)
        k += cloud_het_f(st, sr, g, 0.0, br_cl * st["frac_Cl_CldC"], 0.0)
    end
    if st["SSC_is_Acid"]
        g = gam_hocl_aer_f(st["xRadi"]["SSC"], st["H_conc_SSC"],
                           st["Cl_conc_SSC"], st["T"])
        area = st["ClearFr"] * st["xArea"]["SSC"] * st["f_Acid_SSC"]
        k += ars_l1k_f(area, st["xRadi"]["SSC"], g, sr, st)
    end
    kiir1_ltd_f(st["C"]["HOCl"], st["C"]["SALCCL"], k) * st["C"]["SALCCL"]
end

function _hocl_so2(st, frac_field, tail_field)  # :2308 / :2337 — STATE (SO2)
    sr = sqrt(HAL_MW["HOCl"])
    k = 0.0
    if !st["stratBox"]
        g, _, br_so3 = _hocl_cld_f(st)
        k += cloud_het_f(st, sr, g, 0.0, br_so3 * st[frac_field], 0.0)
    end
    # the tail multiplies AFTER the kIIR1Ltd fold
    kiir1_ltd_f(st["C"]["HOCl"], st["C"]["SO2"], k) * st[tail_field]
end

ref_hocl_hso3m(st) = _hocl_so2(st, "frac_HSO3_aq", "HSO3m")
ref_hocl_so3mm(st) = _hocl_so2(st, "frac_SO3_aq", "SO3mm")

# Ibrkdn (:2460-2542) — γ/conc per call site, ratio+surface per function.
# Prescribed row: geos_chem_het_k returns the option-B fold, so the reference
# appends the SAME ·cE.
function ref_ibrkdn(sp, gamma, surface, acid_flag, acid_frac, ratio, educt, st)
    st["stratBox"] && return 0.0
    k = 0.0
    if st[acid_flag]
        area = st[acid_frac] * st["xArea"][surface]
        k = ratio * ars_l1k_f(area, st["xRadi"][surface], gamma,
                              sqrt(HAL_MW[sp]), st)
        k = kiir1_ltd_f(st["C"][sp], st["C"][educt], k)
    end
    k * st["C"][educt]
end

# —— sampled states (mirrors tests/test_het_halide_params.py) ————————————————

const HALIDE_ST = Dict(
    # SSA acid gate on, SSC off; Cld/SSC Br-ratio high (hi branch), SSA low
    "trop_day" => _base_state(),
    # all Br-ratios below the 5e-4 switch (Y branch on every cloud row)
    "trop_lowbr" => merge(_base_state(),
        Dict("Br_over_Cl_Cld" => 2.0e-5, "Br_over_Cl_SSA" => 2.0e-5,
             "Br_over_Cl_SSC" => 2.0e-5)),
    # ratio exactly at the switch (<= branch) and Y = 0 at ratio = 0
    "trop_brzero" => merge(_base_state(),
        Dict("Br_over_Cl_Cld" => 5.0e-4, "Br_over_Cl_SSA" => 0.0,
             "Br_over_Cl_SSC" => 5.0e-4)),
    # pH >= 2 zeroes the Cl- path of Gam_ClNO2 in cloud; acidic lCl
    "trop_highph" => merge(_base_state(),
        Dict("phCloud" => 5.0, "H_conc_lCl" => 1.0e-3)),
    # hyper-acid cloud (pH < 2): the OPEN Cl⁻ branch of Gam_ClNO2 in cloud
    # — the base state's pH 4 keeps it closed, so this state holds the
    # br_cl·frac_Cl_* cloud coverage alone (⑤b semantics)
    "trop_lowph"  => merge(_base_state(), Dict("phCloud" => 1.5)),
    # the coarse bin acidified — activates every SSC_is_Acid term
    "trop_ssc_acid" => merge(_base_state(), Dict("SSC_is_Acid" => true)),
    # k_tot = 0 templates: Gam_HOBr_Cld / Gam_HOCl_Cld / Gam_ClNO2 in cloud
    "trop_ktot0" => merge(_base_state(),
        Dict("Cl_conc_Cld" => 0.0, "Br_conc_Cld" => 0.0, "HSO3_aq" => 0.0,
             "SO3_aq" => 0.0, "TSO3_aq" => 0.0, "H_conc_lCl" => 1.0e-8)),
    "strat_nat" => STATES["strat_nat"],
)

# —— the full freeze: all 41 halide rows, keyed (function, mw-species) ———————

const IBRKDN_SITE = Dict("IONO" => 0.02, "IONO2" => 0.01, "HOI" => 0.01)

const HALIDE_REFS = Dict{String,Any}(
    "BrNO3uptkByH2O"    => (sp, st) -> ref_brno3_h2o(st),
    "BrNO3uptkByHCl"    => (sp, st) -> ref_brno3_hcl(st),
    "ClNO2uptkByBrSALA" => (sp, st) -> ref_clno2_brsala(st),
    "ClNO2uptkByBrSALC" => (sp, st) -> ref_clno2_brsalc(st),
    "ClNO2uptkByHBr"    => (sp, st) -> ref_clno2_hbr(st),
    "ClNO2uptkBySALACL" => (sp, st) -> ref_clno2_salacl(st),
    "ClNO2uptkBySALCCL" => (sp, st) -> ref_clno2_salccl(st),
    "ClNO2uptkByHCl"    => (sp, st) -> ref_clno2_hcl(st),
    "ClNO3uptkByH2O"    => (sp, st) -> ref_clno3_h2o(st),
    "ClNO3uptkByHCl"    => (sp, st) -> ref_clno3_hcl(st),
    "ClNO3uptkByHBr"    => (sp, st) -> ref_clno3_hbr(st),
    "ClNO3uptkByBrSALA" => (sp, st) -> ref_clno3_brsala(st),
    "ClNO3uptkByBrSALC" => (sp, st) -> ref_clno3_brsalc(st),
    "ClNO3uptkBySALACL" => (sp, st) -> ref_clno3_salacl(st),
    "ClNO3uptkBySALCCL" => (sp, st) -> ref_clno3_salccl(st),
    "HOBrUptkByHBr"     => (sp, st) -> ref_hobr_hbr(st),
    "HOBrUptkByHCl"     => (sp, st) -> ref_hobr_hcl(st),
    "HOBrUptkByBrSALA"  => (sp, st) -> ref_hobr_brsala(st),
    "HOBrUptkByBrSALC"  => (sp, st) -> ref_hobr_brsalc(st),
    "HOBrUptkBySALACL"  => (sp, st) -> ref_hobr_salacl(st),
    "HOBrUptkBySALCCL"  => (sp, st) -> ref_hobr_salccl(st),
    "HOBrUptkByHSO3m"   => (sp, st) -> ref_hobr_hso3m(st),
    "HOBrUptkBySO3mm"   => (sp, st) -> ref_hobr_so3mm(st),
    "HOClUptkByHCl"     => (sp, st) -> ref_hocl_hcl(st),
    "HOClUptkByHBr"     => (sp, st) -> ref_hocl_hbr(st),
    "HOClUptkBySALACL"  => (sp, st) -> ref_hocl_salacl(st),
    "HOClUptkBySALCCL"  => (sp, st) -> ref_hocl_salccl(st),
    "HOClUptkByHSO3m"   => (sp, st) -> ref_hocl_hso3m(st),
    "HOClUptkBySO3mm"   => (sp, st) -> ref_hocl_so3mm(st),
    "IbrkdnByAcidBrSALA" => (sp, st) -> ref_ibrkdn(sp, IBRKDN_SITE[sp],
        "SSA", "SSA_is_Acid", "f_Acid_SSA", 0.15, "BrSALA", st),
    "IbrkdnByAcidBrSALC" => (sp, st) -> ref_ibrkdn(sp, IBRKDN_SITE[sp],
        "SSC", "SSC_is_Acid", "f_Acid_SSC", 0.15, "BrSALC", st),
    "IbrkdnByAcidSALACl" => (sp, st) -> ref_ibrkdn(sp, IBRKDN_SITE[sp],
        "SSA", "SSA_is_Acid", "f_Acid_SSA", 0.85, "SALACL", st),
    "IbrkdnByAcidSALCCl" => (sp, st) -> ref_ibrkdn(sp, IBRKDN_SITE[sp],
        "SSC", "SSC_is_Acid", "f_Acid_SSC", 0.85, "SALCCL", st),
)

println("loading full freeze (halide rows) ...")
const HALIDE_MECH = load_mechanism(joinpath(@__DIR__, "..", "..", "mechanisms",
                                            "geoschem_14.5.0",
                                            "geoschem_fullchem_het.yaml");
                                   rate_type_handlers =
                                       merge(geos_chem_gas_handlers(),
                                             geos_chem_het_handlers()))
const HALIDE_KINS = Dict{Tuple{String,String},GEOS_Chem_HetUptake}()
for rx in HALIDE_MECH.reactions
    kin = rx.kinetics
    kin isa GEOS_Chem_HetUptake || continue
    haskey(HALIDE_REFS, kin.function_name) || continue   # uptake rows skip
    key = (kin.function_name, kin.mw_species)
    HALIDE_KINS[key] = kin
end
@test length(HALIDE_KINS) == 41
@test Set(first.(keys(HALIDE_KINS))) == Set(keys(HALIDE_REFS))

@testset "halide recompute vs Fortran ($(length(HALIDE_KINS)) rows × $(length(HALIDE_ST)) states)" begin
    for ((fname, sp), kin) in HALIDE_KINS
        # the freeze row's mw must equal the Fortran MW transcription
        @test kin.mw == HAL_MW[sp]
        ref = HALIDE_REFS[fname]
        for (sname, st) in HALIDE_ST
            got = geos_chem_het_k(kin, to_scenario(st), st["C"])
            kcheck("halide/$fname/$sp/$sname", got, ref(sp, st))
        end
    end
end

@testset "halide row classes: 15 state (order 2) / 26 prescribed (order 1)" begin
    n_state = count(k -> k.state_second_order !== nothing,
                    values(HALIDE_KINS))
    n_pres = count(k -> k.second_order !== nothing, values(HALIDE_KINS))
    @test (n_state, n_pres) == (15, 26)
    @test count(k -> k.tail !== :none, values(HALIDE_KINS)) == 2  # HOCl SO2
    # educt census (halide rows only): H2O×2 HCl×5 HBr×4 SO2×4 state;
    # BrSALA×6 BrSALC×6 SALACL×7 SALCCL×7 prescribed
    ed = Dict{String,Int}()
    for k in values(HALIDE_KINS)
        e = k.state_second_order !== nothing ? k.state_second_order :
            k.second_order
        ed[e] = get(ed, e, 0) + 1
    end
    @test ed == Dict("H2O" => 2, "HCl" => 5, "HBr" => 4, "SO2" => 4,
                     "BrSALA" => 6, "BrSALC" => 6, "SALACL" => 7,
                     "SALCCL" => 7)
end

@testset "halide branch edges: Br2_Yield switch + template guards" begin
    # the yield curve: 0.41·log10(r)+2.25 clamped to [0, 0.9], 0 at r <= 0
    @test br2_yield_f(1.0) == 0.9                     # 1.84 clamps to 0.9
    @test br2_yield_f(1.0e-6) ≈ max(min(0.41 * (-6.0) + 2.25, 0.9), 0.0)  # -0.21 → 0
    @test br2_yield_f(0.0) == 0.0
    @test br2_yield_f(-1.0) == 0.0
    # ratio 5e-4 lands ON the yield branch (<=): Y = 0.8674… inside (0, 0.9)
    y = 0.41 * log10(5.0e-4) + 2.25
    @test 0.0 < y < 0.9
    # the low-Br state actually exercises the yield branch (≠ the day state)
    kin = HALIDE_KINS[("HOBrUptkByHBr", "HOBr")]
    @test geos_chem_het_k(kin, to_scenario(HALIDE_ST["trop_lowbr"]),
                     HALIDE_ST["trop_lowbr"]["C"]) !=
          geos_chem_het_k(kin, to_scenario(HALIDE_ST["trop_day"]),
                     HALIDE_ST["trop_day"]["C"])
    # ph ≥ 2 zeroes Gam_ClNO2's cloud Cl- path — the HCl row loses its cloud
    # term entirely (kIIR1Ltd of k1=0 is 0).  ⑤b: the BASE state's cloud
    # pH 4 already closes the path (physical), so the open branch lives in
    # trop_lowph (pH 1.5 < 2)
    khcl = HALIDE_KINS[("ClNO2uptkByHCl", "ClNO2")]
    @test geos_chem_het_k(khcl, to_scenario(HALIDE_ST["trop_highph"]),
                     HALIDE_ST["trop_highph"]["C"]) == 0.0
    @test geos_chem_het_k(khcl, to_scenario(HALIDE_ST["trop_day"]),
                     HALIDE_ST["trop_day"]["C"]) == 0.0     # pH 4: closed
    @test geos_chem_het_k(khcl, to_scenario(HALIDE_ST["trop_lowph"]),
                     HALIDE_ST["trop_lowph"]["C"]) > 0.0
    # acidifying the coarse bin turns the SSC aerosol term on (strictly more)
    ksal = HALIDE_KINS[("HOClUptkBySALCCL", "HOCl")]
    @test geos_chem_het_k(ksal, to_scenario(HALIDE_ST["trop_ssc_acid"]),
                     HALIDE_ST["trop_ssc_acid"]["C"]) >
          geos_chem_het_k(ksal, to_scenario(HALIDE_ST["trop_day"]),
                     HALIDE_ST["trop_day"]["C"])
    # k_tot = 0 cloud templates stay finite everywhere (γ=0 → term 0)
    st = HALIDE_ST["trop_ktot0"]
    for ((fname, sp), kin) in HALIDE_KINS
        @test isfinite(geos_chem_het_k(kin, to_scenario(st), st["C"]))
    end
    # strat T = 215: the Deiber Tlin-nomax γ is negative — Ars's γ<1e-30
    # guard zeroes the surface terms; the gated-kheti strat rows stay live
    @test 0.0021 * HALIDE_ST["strat_nat"]["T"] - 0.561 < 0.0
    @test geos_chem_het_k(HALIDE_KINS[("ClNO3uptkByHCl", "ClNO3")],
                     to_scenario(HALIDE_ST["strat_nat"]),
                     HALIDE_ST["strat_nat"]["C"]) > 0.0
end

@testset "halide: fixture loader + decomposition invariant (5 rows)" begin
    fx = joinpath(@__DIR__, "..", "fixtures", "het_halide_fixture.yaml")
    lb = load_and_lower(fx; rate_handlers = geos_chem_het_handlers(),
                        photo_type = Int,           # no photo rows in fixture
                        het_type = GEOS_Chem_HetUptake)
    @test length(lb.hets) == 5
    @test [h.order for h in lb.hets] == [2, 2, 2, 2, 1]
    @test [h.kin.function_name for h in lb.hets] == [
        "BrNO3uptkByH2O", "ClNO2uptkByHBr", "HOClUptkByHSO3m",
        "HOClUptkBySO3mm", "IbrkdnByAcidBrSALA"]
    @test [h.kin.tail for h in lb.hets] == [:none, :none, :HSO3m, :SO3mm,
                                            :none]
    @test lb.hets[end].kin.second_order == "BrSALA"    # prescribed row
    # every minted parameter defaults 0 (zero-perturbation), incl. the new
    # k_{j}_K2 / k_{j}_tail names of the state rows.  NO T parameter exists:
    # the halide γ templates (branchy/reactive) resolve per refresh tick
    # into per-row params — no T symbol enters the RHS (unlike the
    # uptake/K_MT fixtures whose inline resistor keeps √T; there the
    # needs_T mint adds the shared T).  Pin that design fact.
    sys = lb.sys
    params = MTK.parameters(sys)
    @test !any(p -> String(getname(p)) == "T", params)
    for p in params
        @test iszero(MTK.getdefault(p))
    end
    # decomposition (same numfold machinery as the uptake/K_MT testsets):
    # symbolic_rate × refreshed plan values == geos_chem_het_k — BOTH return
    # semantics (order-1 s⁻¹ folds and order-2 bare kII, the tail on its own
    # parameter), 5 rows × the 7 halide states
    numfold(y) = begin
        y = try MTK.value(y) catch; y end
        y isa Real ? y :
        MTK.istree(y) ? MTK.operation(y)(map(numfold, MTK.arguments(y))...) : y
    end
    pindex = Dict(String(getname(p)) => p for p in params)
    # no T parameter in this system (pinned above) — nothing to substitute
    mech = lb.mech
    ns = length(mech.species)
    cs = only(MTK.@variables cs[1:ns])
    cvar = Dict(mech.species[i].id => cs[i] for i in 1:ns)
    csub = Dict(cs[i] => 1.0 for i in 1:ns)   # mass action divided out
    nrow, worst = 0, 0.0
    for (j, rx) in enumerate(mech.reactions)
        kin = rx.kinetics
        kin isa GEOS_Chem_HetUptake || continue
        nrow += 1
        ctx = ChemMechSim.RateCtx(mech, cvar, nothing, j,
                                  sum(values(rx.reactants)), nothing,
                                  nothing, Dict{Int,Any}(), nothing, Any[],
                                  Dict{Vector{Float64},Any}())
        expr = ChemMechSim.symbolic_rate(kin, rx, ctx)
        for (sname, st) in HALIDE_ST
            sc = to_scenario(st)
            # ODE fold ODE_X^(order-1): the 4 state rows are order 2 (×X),
            # the prescribed row order 1 (×1)
            got_ref = geos_chem_het_k(kin, sc, st["C"]) *
                      GEOS_Chem_Het.ODE_X^(sum(values(rx.reactants)) - 1)
            plan = GEOS_Chem_Het._row_plan(kin, j)
            sub = Dict(pindex[String(n)] => fn(sc, st["C"]) for (n, fn) in plan)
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
    @test nrow == 5
    println("halide fixture decomposition: ", nrow, " rows × ",
            length(HALIDE_ST), " states, worst rel err ", worst)
end

# ═════════════════════════════════════════════════════════════════════════════
# P4 (2026-11-01) — the three 14.8.0 families: gc-het-so2-mp (HMSDecomp /
# HMSOxidation — flat function/kparam shape, the scenario params KaqHMS /
# KaqHMS2 ride verbatim), gc-het-cloud-mdl (K_MDL, the one BARE-name het
# rate — closed-form Cloud_CH2O_MDL), and the 5 SO2uptkby* rows riding
# gc-het-uptake (rh>=50 gate, γ refs, kii-limiting: educt — the kIIR1Ltd
# argument order INVERTED vs the halide rows: the Fortran calls
# kIIR1Ltd(C(educt), C(SO2), k), "educt limiting").  References transcribed
# INDEPENDENTLY from origin_mechanisms/geoschem_14.8.0/: fullchem_
# RateLawFuncs.F90 (:64 RH_50_PERCENT, :1174-1315 the six functions),
# fullchem_HetStateFuncs.F90 (:717-731 KaqHMS/KaqHMS2 — the AEROSOL
# multiphase channel, NO 0.7 cloud scavenging), fullchem_SulfurChemFuncs.F90
# (:3793-3857 Cloud_CH2O_MDL, Nguyen et al. 2023 S21/S24/S25), mirroring
# tests/test_het_so2_mp_params.py (same sampled states).
# ═════════════════════════════════════════════════════════════════════════════

const SO2_MW = 64.04                        # the freeze rows' mw-species SO2

# so2-mp scenario-contract references: what a scenario-Function must derive
# from the SetHetState aerosol chain — the LAW itself is passthrough
so2mp_tref(T) = 298.15 / T - 1.0
ref_kaq_hms_f(st) = (3.6e3 * exp(-15.09 * so2mp_tref(st["T"]))) *
                    (1.0e-14 * exp(-22.51 * so2mp_tref(st["T"])) / st["Hplus_a"])
ref_kaq_hms2_f(st) = 2.65e8 * exp(-5.03 * so2mp_tref(st["T"])) * st["dOH"]
# the CLOUD-channel twin that feeds K_CLD(5) (AQCHEM_SO2 :3566) — pinned
# only to prove the two channels are NOT interchangeable (×0.7 + cloud H⁺)
ref_kaq_hms_cloud_f(st) =
    ref_kaq_hms_f(merge(st, Dict("Hplus_a" => st["Hplus"]))) * 0.7

const SO2MP_ST = Dict(
    "base"          => Dict("T" => 288.0, "Hplus_a" => 1.0e-4, "dOH" => 1.0e-13,
                            "Hplus" => 1.0e-4),
    "acid_aerosol"  => Dict("T" => 288.0, "Hplus_a" => 1.0e-3, "dOH" => 1.0e-13,
                            "Hplus" => 1.0e-3),
    "alkaline_aero" => Dict("T" => 288.0, "Hplus_a" => 1.0e-6, "dOH" => 1.0e-13,
                            "Hplus" => 1.0e-6),
    "warm"          => Dict("T" => 298.0, "Hplus_a" => 1.0e-4, "dOH" => 1.0e-13,
                            "Hplus" => 1.0e-4),
    "cold"          => Dict("T" => 262.0, "Hplus_a" => 1.0e-4, "dOH" => 1.0e-13,
                            "Hplus" => 1.0e-4),
    "oh_rich"       => Dict("T" => 288.0, "Hplus_a" => 1.0e-4, "dOH" => 1.0e-12,
                            "Hplus" => 1.0e-4),
)

# K_MDL states (mirror MDL_STATES in the Python suite): MDL trace vs CH2O
# keeps the S24 clamp OPEN at base (Y ≈ 0.046 — the clamp shuts once
# MDL/(CH2O+MDL) grows past Y/(1−Y), see ratio_clamp).  SO2 8e9 keeps the
# SET_SO2 entry gate OPEN (fix ①: v/v = 8e9/2.46e19 ≈ 3.3e-10 > MINDAT
# 1e-20 — mdl_sc's HetScenario carries default phCloud 5.6 / NUMDEN
# 2.46e19, so CldFr/T/LWC are the only gate inputs the states vary)
_mdl_base() = Dict{String,Any}("T" => 288.0, "CldFr" => 0.2, "LWC" => 3.0e-7,
    "C" => Dict{String,Float64}("MDL" => 2.0e7, "CH2O" => 1.0e9, "SO2" => 8.0e9))
const MDL_ST = Dict(
    "incld_base"    => _mdl_base(),
    "warm_cloud"    => merge(_mdl_base(), Dict("T" => 298.0)),
    "cold_cloud"    => merge(_mdl_base(), Dict("T" => 262.0)),
    "overcast"      => merge(_mdl_base(), Dict("CldFr" => 0.8)),
    "thin_cloud"    => merge(_mdl_base(), Dict("LWC" => 1.0e-9)),
    "dense_cloud"   => merge(_mdl_base(), Dict("LWC" => 3.0e-6)),
    "mdl_zero"      => merge(_mdl_base(),
        Dict("C" => Dict{String,Float64}("MDL" => 0.0, "CH2O" => 1.0e9,
                                         "SO2" => 8.0e9))),
    "gate_lwc_zero" => merge(_mdl_base(), Dict("LWC" => 0.0)),
    "gate_fc_zero"  => merge(_mdl_base(), Dict("CldFr" => 0.0)),
    "ratio_clamp"   => merge(_mdl_base(),
        Dict("C" => Dict{String,Float64}("MDL" => 1.0e12, "CH2O" => 1.0e6,
                                         "SO2" => 8.0e9))),
    "both_zero"     => merge(_mdl_base(),
        Dict("C" => Dict{String,Float64}("MDL" => 0.0, "CH2O" => 0.0,
                                         "SO2" => 8.0e9))),
)

"""fullchem_SulfurChemFuncs.F90 :3826-3856 transcription — the named-variable
Fortran flow (Y_MDL with the LWC>0 guard, SafeDiv ratio, S24 clamp, S25
FC/TAUC fold)."""
ref_k_mdl_f(st) = begin
    fc, tk, lwc = st["CldFr"], st["T"], st["LWC"]
    y = 0.0
    if lwc > 0.0
        ynum = (1.0 - fc) * 0.664 +
               1.0 / (1.38e-5 * exp(6242.0 / tk) * tk * lwc)
        yden = 1.0 + (1.0 + 0.0391 * exp(-208.0 / tk)) /
                      (5.39e-7 * exp(6034.0 / tk) * tk * lwc)
        y = safe_div_f(ynum, yden, 0.0)
    end
    ratio = safe_div_f(st["C"]["MDL"], st["C"]["CH2O"] + st["C"]["MDL"], 0.0)
    max(0.0, y - (1.0 - y) * ratio) * (fc / 3600.0)
end

mdl_kin() = GEOS_Chem_CloudMDL("K_MDL")
mdl_sc(st) = HetScenario(T = st["T"], CldFr = st["CldFr"], LWC = st["LWC"])

@testset "full freeze census (gas 965 + uptake 62 + K_MT 6 + halide 41 + K_CLD 6)" begin
    # the COMPLETE freeze parses under the merged handler table the driver
    # uses; the halide rows ride GEOS_Chem_HetUptake (P2 extension), the K_CLD
    # rows ride GEOS_Chem_KCld (P3) — DROPPED_CLASSES is empty as of P3
    mech = HALIDE_MECH
    n_kmt = count(rx.kinetics isa GEOS_Chem_KMT for rx in mech.reactions)
    n_hal = count(rx.kinetics isa GEOS_Chem_HetUptake &&
                  haskey(HALIDE_REFS, rx.kinetics.function_name)
                  for rx in mech.reactions)
    n_upt = count(rx.kinetics isa GEOS_Chem_HetUptake &&
                  !haskey(HALIDE_REFS, rx.kinetics.function_name)
                  for rx in mech.reactions)
    n_cld = count(rx.kinetics isa GEOS_Chem_KCld for rx in mech.reactions)
    n_state = count(rx.kinetics isa GEOS_Chem_HetUptake &&
                    rx.kinetics.state_second_order !== nothing
                    for rx in mech.reactions)
    @test (n_kmt, n_upt, n_hal, n_cld) == (6, 62, 41, 6)
    @test n_state == 15
    @test length(mech.reactions) == 1080
    println("full freeze: ", length(mech.reactions), " reactions = 965 gas + ",
            "62 uptake + 6 K_MT + 41 halide + 6 K_CLD ",
            "(15 state-second-order rows)")
end

# —— the 5 SO2uptkby* rows (recompute against the 14.8.0 freeze) ————————————

# (function, γ scenario key, limiting educt — nothing = pure order 1)
const SO2UPTK_ROWS = (
    ("SO2uptkbyTMIO2", "gamma_SO2_TMI",  nothing),
    ("SO2uptkbyH2O2",  "gamma_SO2_H2O2", "H2O2"),
    ("SO2uptkbyO3",    "gamma_SO2_O3",   "O3"),
    ("SO2uptkbyNO2",   "gamma_SO2_NO2",  "NO2"),
    ("SO2uptkbyCH2O",  "gamma_SO2_CH2O", "CH2O"),
)

"""Ars_L1k(SUL) + Ars_L1k(ORC) over the γ ref, inside the RH ≥ 50 gate."""
so2uptk_k1(gkey, st) = begin
    st["RELHUM"] >= 50.0 || return 0.0
    sr = sqrt(SO2_MW)
    ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], st[gkey], sr, st) +
    ars_l1k_f(st["xArea"]["ORC"], st["xRadi"]["ORC"], st[gkey], sr, st)
end

"""fullchem_RateLawFuncs :1195-1315 transcription — the 4 order-2 rows call
kIIR1Ltd(C(educt), C(SO2), k): the EDUCT is the limiting (gas-side) argument
and SO2 the abundant one — INVERTED vs the halide rows — and return the BARE
kII [cm³/molec/s] (both reactants stay in the equation)."""
ref_so2uptk(gkey, educt, st) = begin
    st["RELHUM"] >= 50.0 || return 0.0
    k1 = so2uptk_k1(gkey, st)
    educt === nothing ? k1 : kiir1_ltd_f(st["C"][educt], st["C"]["SO2"], k1)
end

const _SO2UPTK_C = Dict("H2O2" => 4.0e10, "NO2" => 2.0e9, "CH2O" => 1.0e9)
const _SO2UPTK_G = Dict("gamma_SO2_TMI" => 1.0e-3, "gamma_SO2_O3" => 5.0e-4,
                        "gamma_SO2_H2O2" => 5.0e-2, "gamma_SO2_NO2" => 1.0e-4,
                        "gamma_SO2_CH2O" => 1.0e-3)

function so2uptk_states()
    base(; kw...) = _kmt_over(_base_state();
                              merge(Dict{Symbol,Any}(:C => _SO2UPTK_C,
                                                     :gamma_SO2_TMI => _SO2UPTK_G["gamma_SO2_TMI"],
                                                     :gamma_SO2_O3 => _SO2UPTK_G["gamma_SO2_O3"],
                                                     :gamma_SO2_H2O2 => _SO2UPTK_G["gamma_SO2_H2O2"],
                                                     :gamma_SO2_NO2 => _SO2UPTK_G["gamma_SO2_NO2"],
                                                     :gamma_SO2_CH2O => _SO2UPTK_G["gamma_SO2_CH2O"]),
                                    Dict{Symbol,Any}(kw...))...)
    Dict(
        "humid"          => base(),                       # RELHUM 55 ≥ 50
        "rh_edge_50"     => base(RELHUM = 50.0),          # gate boundary is ON
        "dry_rh49"       => base(RELHUM = 49.0),          # gate off → exact 0
        "gamma_zero"     => base(gamma_SO2_TMI = 0.0, gamma_SO2_O3 = 0.0,
                                 gamma_SO2_H2O2 = 0.0, gamma_SO2_NO2 = 0.0,
                                 gamma_SO2_CH2O = 0.0),   # γ guard → exact 0
        # educt ≪ SO2 (H2O2 1e9 vs SO2 8e9): where the kii-limiting inversion
        # is value-visible (the halide-style call would give 8× kII).  The C
        # override must MERGE over _SO2UPTK_C — a bare Dict would drop the
        # sibling educts (outer merge replaces, found in the first GREEN run)
        "educt_limiting" => base(C = merge(_SO2UPTK_C, Dict("H2O2" => 1.0e9))),
        # SO2 ≪ educts: the mirror regime (lifeB floor can fire)
        "so2_limiting"   => base(C = merge(_SO2UPTK_C, Dict("SO2" => 1.0e8))),
        # huge sulfate/OC surface: k1 at the HET_MIN_RATE lifetime floors —
        # the floors divide by DIFFERENT concentrations under the inversion
        "area_cap"       => base(xArea = Dict("SUL" => 2.0, "ORC" => 3.0)),
    )
end

const _MECH1480 = Ref{Any}()
function mech1480()
    isassigned(_MECH1480) && return _MECH1480[]
    println("loading 14.8.0 freeze ...")
    _MECH1480[] = load_mechanism(joinpath(@__DIR__, "..", "..", "mechanisms",
                                          "geoschem_14.8.0",
                                          "geoschem_fullchem_het_1480.yaml");
                                 rate_type_handlers =
                                     merge(geos_chem_gas_handlers(),
                                           geos_chem_het_handlers()))
end

# one outer wrapper: a top-level testset failure ABORTS the script (the file
# is normally all-green), so the P4 testsets nest here to let every one of
# them report its own RED/GREEN result in one run
@testset "P4: 14.8.0 SO2 multiphase (so2-mp + cloud-mdl + SO2uptkby)" begin

@testset "so2-mp: passthrough + default-0 structural zero" begin
    sc = HetScenario(KaqHMS = 3.3e-7, KaqHMS2 = 5.1e-5)
    c = Dict{String,Float64}()
    @test geos_chem_het_k(GEOS_Chem_So2MP("HMSDecomp", :KaqHMS), sc, c) == 3.3e-7
    @test geos_chem_het_k(GEOS_Chem_So2MP("HMSOxidation", :KaqHMS2), sc, c) == 5.1e-5
    # the law reads NO state species — pure scenario passthrough, so a
    # layerless default scenario is the structural zero
    @test geos_chem_het_k(GEOS_Chem_So2MP("HMSDecomp", :KaqHMS), HetScenario(), c) == 0.0
    @test geos_chem_het_k(GEOS_Chem_So2MP("HMSOxidation", :KaqHMS2), HetScenario(), c) == 0.0
end

@testset "so2-mp: SetHetState derivation contract (:717-731)" begin
    # the aerosol channel carries NO 0.7 (the K_CLD(5) cloud channel does):
    # at equal H⁺ the aerosol value is exactly 1/0.7 of the cloud value
    for (sname, st) in SO2MP_ST
        @test ref_kaq_hms_f(st) ≈ ref_kaq_hms_cloud_f(st) / 0.7 rtol = 1e-12
        @test 1.0e-10 < ref_kaq_hms_f(st) < 1.0e-5
    end
    # HMS + OH⁻: exactly ∝ 1/H⁺ at fixed T; KaqHMS2 exactly ∝ dOH
    @test ref_kaq_hms_f(SO2MP_ST["acid_aerosol"]) * 10.0 ≈
          ref_kaq_hms_f(SO2MP_ST["base"]) rtol = 1e-12
    @test ref_kaq_hms2_f(SO2MP_ST["oh_rich"]) ≈
          10.0 * ref_kaq_hms2_f(SO2MP_ST["base"]) rtol = 1e-12
    # the shared Arrhenius cores at T = 288 (L/mol/s and the Kw1 numerator)
    @test 3.6e3 * exp(-15.09 * so2mp_tref(288.0)) ≈ 2.1151e3 rtol = 1e-4
    @test 1.0e-14 * exp(-22.51 * so2mp_tref(288.0)) ≈ 4.5234e-15 rtol = 1e-4
end

@testset "K_MDL: geos_chem_het_k vs Fortran ($(length(MDL_ST)) states)" begin
    for (sname, st) in MDL_ST
        kcheck("K_MDL/$sname", geos_chem_het_k(mdl_kin(), mdl_sc(st), st["C"]),
               ref_k_mdl_f(st))
    end
    # hour-scale conversion in a partly cloudy cell (the Python magnitude pin)
    k = geos_chem_het_k(mdl_kin(), mdl_sc(_mdl_base()), _mdl_base()["C"])
    @test 1.0e-6 < k < 1.0e-4
end

@testset "K_MDL: gate edges + SafeDiv semantics + FC scaling" begin
    # every edge state: the closed form's own guards give EXACT zeros
    # (post-fix ① gate_lwc_zero/gate_fc_zero also close the SET_SO2 gate —
    # zero through BOTH the gate and the form's own guards)
    for sname in ("gate_lwc_zero", "gate_fc_zero", "ratio_clamp")
        st = MDL_ST[sname]
        @test geos_chem_het_k(mdl_kin(), mdl_sc(st), st["C"]) == 0.0
    end
    # zero-perturbation default: HetScenario()'s documented LWC = 0
    @test geos_chem_het_k(mdl_kin(), HetScenario(), _mdl_base()["C"]) == 0.0
    # —— fix ①: the SET_SO2 entry gate (SCF:1078-1085) rides the refresh ————
    # each conjunct's zero/boundary closes the gate at otherwise gate-on
    # inputs (strict > everywhere → boundary VALUES read closed), giving
    # exact STRUCTURAL zeros — the form itself is positive at these states
    # (gate_fc_zero aside, where the form folds CldFr = 0 too), so these pin
    # the gate, not the form's own guards
    on_sc = mdl_sc(_mdl_base())              # T 288, CldFr 0.2, LWC 3e-7
    on_c = _mdl_base()["C"]
    @test geos_chem_het_k(mdl_kin(), on_sc, on_c) > 0.0          # sanity: open
    @test geos_chem_het_k(mdl_kin(),
                     HetScenario(T = 288.0, CldFr = 0.2, LWC = 3.0e-7,
                                 phCloud = 0.0), on_c) == 0.0  # marker (:1007)
    @test geos_chem_het_k(mdl_kin(),
                     HetScenario(T = 288.0, CldFr = 1.0e-4, LWC = 3.0e-7,
                                 phCloud = 5.6), on_c) == 0.0  # FC boundary
    @test geos_chem_het_k(mdl_kin(),
                     HetScenario(T = 258.0, CldFr = 0.2, LWC = 3.0e-7,
                                 phCloud = 5.6), on_c) == 0.0  # T boundary (:1083)
    @test geos_chem_het_k(mdl_kin(),
                     HetScenario(T = 288.0, CldFr = 0.2, LWC = 1.0e-20,
                                 phCloud = 5.6), on_c) == 0.0  # LWC bnd (:1085)
    @test geos_chem_het_k(mdl_kin(), on_sc,
                     Dict{String,Float64}()) == 0.0          # no SO2 key
    @test geos_chem_het_k(mdl_kin(), on_sc,
                     merge(on_c, Dict("SO2" => 0.0))) == 0.0 # SO2 = 0
    # sub-floor SO2: 0.1 molec/cm³ → v/v ≈ 4.1e-21 < MINDAT 1e-20 (the floor
    # in molec/cm³ is MINDAT·NUMDEN ≈ 0.246) — the KPP deplete box's
    # SO₂-exhaustion regime: gate-off at form-positive inputs
    @test geos_chem_het_k(mdl_kin(), on_sc,
                     merge(on_c, Dict("SO2" => 0.1))) == 0.0
    # MDL = 0 → ratio 0 → Y' = Y: K independent of [CH2O]
    st = MDL_ST["mdl_zero"]
    a = geos_chem_het_k(mdl_kin(), mdl_sc(st), st["C"])
    b = geos_chem_het_k(mdl_kin(), mdl_sc(st), merge(st["C"], Dict("CH2O" => 1.0e11)))
    @test a > 0.0
    @test a ≈ b rtol = 1e-12
    # MDL = CH2O = 0: SafeDiv(0, 0, 0) = 0 → K = Y·FC/3600 > 0, no 0/0 error
    st = MDL_ST["both_zero"]
    @test geos_chem_het_k(mdl_kin(), mdl_sc(st), st["C"]) == ref_k_mdl_f(st) > 0.0
    # FC enters twice (yield + final fold) — NOT plain ∝ FC
    lo = ref_k_mdl_f(_mdl_base())
    hi = ref_k_mdl_f(merge(_mdl_base(), Dict("CldFr" => 0.4)))
    @test !isapprox(hi, 2.0 * lo; rtol = 1e-6)
    # Y_MDL is a fraction at every LWC > 0 state (a denominator typo breaks it)
    for (sname, st) in MDL_ST
        st["LWC"] <= 0.0 && continue
        fc, tk, lwc = st["CldFr"], st["T"], st["LWC"]
        ynum = (1.0 - fc) * 0.664 +
               1.0 / (1.38e-5 * exp(6242.0 / tk) * tk * lwc)
        yden = 1.0 + (1.0 + 0.0391 * exp(-208.0 / tk)) /
                      (5.39e-7 * exp(6034.0 / tk) * tk * lwc)
        @test 0.0 <= ynum / yden < 1.0
    end
end

# —— the 5 SO2uptkby* rows (recompute against the 14.8.0 freeze) ————————————

@testset "SO2uptkby*: recompute vs Fortran + kii-limiting inversion" begin
    mech = mech1480()
    kins = Dict{String,GEOS_Chem_HetUptake}()
    for rx in mech.reactions
        kin = rx.kinetics
        kin isa GEOS_Chem_HetUptake || continue
        startswith(kin.function_name, "SO2uptkby") || continue
        kins[kin.function_name] = kin
    end
    @test length(kins) == 5
    states = so2uptk_states()
    for (fname, gkey, educt) in SO2UPTK_ROWS
        kin = kins[fname]
        @test kin.mw == SO2_MW
        @test kin.mw_species == "SO2"
        @test kin.gates == ["rh>=50"]
        @test kin.second_order === nothing          # no prescribed educt
        if educt === nothing
            @test kin.state_second_order === nothing       # pure order 1
            @test kin.kii_limiting === :mw_species         # inert default
        else
            @test kin.state_second_order == educt
            @test kin.kii_limiting === :educt              # the P4 inversion
        end
        for (sname, st) in states
            kcheck("SO2uptk/$fname/$sname",
                   geos_chem_het_k(kin, to_scenario(st), st["C"]),
                   ref_so2uptk(gkey, educt, st))
        end
    end
    # the inversion is VALUE-visible: at educt_limiting (H2O2 1e9, SO2 8e9,
    # no caps) the Fortran order gives k1/8e9 while the halide-style swapped
    # call would give k1/1e9 — exactly 8× apart
    st = states["educt_limiting"]
    kin = kins["SO2uptkbyH2O2"]
    k1 = so2uptk_k1("gamma_SO2_H2O2", st)
    right = kiir1_ltd_f(st["C"]["H2O2"], st["C"]["SO2"], k1)
    wrong = kiir1_ltd_f(st["C"]["SO2"], st["C"]["H2O2"], k1)
    @test right > 0.0
    @test wrong ≈ 8.0 * right rtol = 1e-12
    @test geos_chem_het_k(kin, to_scenario(st), st["C"]) == right
end

@testset "so2mp fixture: loader + decomposition invariant (8 rows)" begin
    fx = joinpath(@__DIR__, "..", "fixtures", "het_so2mp_fixture.yaml")
    lb = load_and_lower(fx; rate_handlers = geos_chem_het_handlers(),
                        photo_type = Int,           # no photo rows in fixture
                        het_type = Union{GEOS_Chem_HetUptake, GEOS_Chem_So2MP, GEOS_Chem_CloudMDL})
    @test length(lb.hets) == 8
    # freeze order verbatim: K_MDL, then the 5 SO2uptkby* (equation order
    # H2O2/O3/TMIO2/NO2/CH2O), then the HMS pair
    @test [h.order for h in lb.hets] == [1, 2, 2, 1, 2, 2, 1, 3]
    @test [h.kin.function_name for h in lb.hets] == [
        "K_MDL", "SO2uptkbyH2O2", "SO2uptkbyO3", "SO2uptkbyTMIO2",
        "SO2uptkbyNO2", "SO2uptkbyCH2O", "HMSDecomp", "HMSOxidation"]
    @test lb.hets[1].kin isa GEOS_Chem_CloudMDL
    @test [h.kin isa GEOS_Chem_HetUptake for h in lb.hets][2:6] ==
        [true, true, true, true, true]
    @test [h.kin isa GEOS_Chem_So2MP for h in lb.hets][7:8] == [true, true]
    # every minted parameter defaults 0 (zero-perturbation).  The system HAS
    # a T parameter — the order-1 TMIO2 row keeps the inline resistor (its
    # :ref γ resolves per tick, but √T stays in the RHS), unlike the pure
    # tick-resolved halide/K_CLD fixtures.
    sys = lb.sys
    params = MTK.parameters(sys)
    @test any(p -> String(getname(p)) == "T", params)
    for p in params
        # T is the box T (a real parameter with a physical default, 300 K) —
        # every OTHER parameter is a het knob minted default 0
        String(getname(p)) == "T" && continue
        @test iszero(MTK.getdefault(p))
    end
    @test length(params) == 16        # 4×k_K2 + 8 TMIO2 walk + 2 k_khms +
                                      # k_kmdl + T
    # decomposition (the numfold machinery): symbolic_rate × refreshed plan
    # values == geos_chem_het_k × ODE_X^(order-1) — the ODE fold rides the
    # order-2 SO2uptkby rows (×X) and the order-3 HMSOxidation row (×X²)
    numfold(y) = begin
        y = try MTK.value(y) catch; y end
        y isa Real ? y :
        MTK.istree(y) ? MTK.operation(y)(map(numfold, MTK.arguments(y))...) : y
    end
    pindex = Dict(String(getname(p)) => p for p in params)
    tparam = pindex["T"]
    mech = lb.mech
    ns = length(mech.species)
    cs = only(MTK.@variables cs[1:ns])
    cvar = Dict(mech.species[i].id => cs[i] for i in 1:ns)
    csub = Dict(cs[i] => 1.0 for i in 1:ns)   # mass action divided out
    states = so2uptk_states()
    states["kaq_set"] = _kmt_over(_base_state(),
                                  C = _SO2UPTK_C,
                                  KaqHMS = 3.3e-7, KaqHMS2 = 5.1e-5,
                                  gamma_SO2_TMI = _SO2UPTK_G["gamma_SO2_TMI"],
                                  gamma_SO2_O3 = _SO2UPTK_G["gamma_SO2_O3"],
                                  gamma_SO2_H2O2 = _SO2UPTK_G["gamma_SO2_H2O2"],
                                  gamma_SO2_NO2 = _SO2UPTK_G["gamma_SO2_NO2"],
                                  gamma_SO2_CH2O = _SO2UPTK_G["gamma_SO2_CH2O"])
    # fix ①: a gate-closed-but-form-positive state (SO2 sub-floor: 0.1
    # molec/cm³ → v/v ≈ 4.1e-21 < MINDAT 1e-20; every other conjunct open
    # via the base — CldFr 0.2, T 288, LWC 3e-7, phCloud 4.0).  The
    # decomposition loop below then pins the desync trap row-wise: the
    # K_MDL plan closure and geos_chem_het_k must BOTH be exactly 0 (the layer
    # refreshes through _row_plan, NOT geos_chem_het_k — a bare-_k_mdl plan
    # would leave the box ungated and fail the invariant here)
    states["gate_so2_subfloor"] = _kmt_over(_base_state(), C = Dict("SO2" => 0.1))
    nrow, worst = 0, 0.0
    for (j, rx) in enumerate(mech.reactions)
        kin = rx.kinetics
        (kin isa GEOS_Chem_HetUptake || kin isa GEOS_Chem_So2MP || kin isa GEOS_Chem_CloudMDL) ||
            continue
        nrow += 1
        ctx = ChemMechSim.RateCtx(mech, cvar, tparam, j,
                                  sum(values(rx.reactants)), nothing,
                                  nothing, Dict{Int,Any}(), nothing, Any[],
                                  Dict{Vector{Float64},Any}())
        expr = ChemMechSim.symbolic_rate(kin, rx, ctx)
        for (sname, st) in states
            sc = to_scenario(st)
            got_ref = geos_chem_het_k(kin, sc, st["C"]) *
                      GEOS_Chem_Het.ODE_X^(sum(values(rx.reactants)) - 1)
            plan = GEOS_Chem_Het._row_plan(kin, j)
            sub = Dict(pindex[String(n)] => fn(sc, st["C"]) for (n, fn) in plan)
            sub[tparam] = st["T"]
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
    @test nrow == 8
    println("so2mp fixture decomposition: ", nrow, " rows × ", length(states),
            " states, worst rel err ", worst)
    # fix ① explicit pin at the gate-closed state: the K_MDL row's plan
    # closure (what the layer refreshes) and geos_chem_het_k agree on exact 0 —
    # the desync trap, pinned OUTSIDE the loop's self-consistent walk
    st_g = states["gate_so2_subfloor"]
    sc_g = to_scenario(st_g)
    kin_mdl = lb.hets[1].kin
    j_mdl = only(j for (j, rx) in enumerate(lb.mech.reactions)
                 if rx.kinetics isa GEOS_Chem_CloudMDL)
    plan_mdl = GEOS_Chem_Het._row_plan(kin_mdl, j_mdl)
    @test length(plan_mdl) == 1
    @test last(plan_mdl[1])(sc_g, st_g["C"]) == 0.0
    @test geos_chem_het_k(kin_mdl, sc_g, st_g["C"]) == 0.0
    # …and the form itself is POSITIVE there (gate-off is structural, not
    # the LWC/Y guard): the ungated closed form on the same state
    @test GEOS_Chem_Het._k_mdl(sc_g, st_g["C"]) > 0.0
    # zero-perturbation: the default scenario refreshes EVERY new-family row
    # to an exact structural zero (γ refs 0, KaqHMS 0, LWC 0)
    for h in lb.hets
        @test geos_chem_het_k(h.kin, HetScenario(), Dict{String,Float64}()) == 0.0
    end
end

@testset "14.8.0 freeze census (966 gas + 67 uptake + 6 K_MT + 41 halide + 6 K_CLD + 2 so2-mp + 1 cloud-mdl)" begin
    # the 14.8.0 freeze parses under the same merged handler table; the 5
    # SO2uptkby* rows ride GEOS_Chem_HetUptake (kii-limiting extension), the flat
    # so2-mp/cloud-mdl rows ride their own laws
    mech = mech1480()
    n_kmt = count(rx.kinetics isa GEOS_Chem_KMT for rx in mech.reactions)
    n_hal = count(rx.kinetics isa GEOS_Chem_HetUptake &&
                  haskey(HALIDE_REFS, rx.kinetics.function_name)
                  for rx in mech.reactions)
    n_upt = count(rx.kinetics isa GEOS_Chem_HetUptake &&
                  !haskey(HALIDE_REFS, rx.kinetics.function_name)
                  for rx in mech.reactions)
    n_cld = count(rx.kinetics isa GEOS_Chem_KCld for rx in mech.reactions)
    n_smp = count(rx.kinetics isa GEOS_Chem_So2MP for rx in mech.reactions)
    n_mdl = count(rx.kinetics isa GEOS_Chem_CloudMDL for rx in mech.reactions)
    n_state = count(rx.kinetics isa GEOS_Chem_HetUptake &&
                    rx.kinetics.state_second_order !== nothing
                    for rx in mech.reactions)
    n_educt = count(rx.kinetics isa GEOS_Chem_HetUptake &&
                    rx.kinetics.kii_limiting === :educt
                    for rx in mech.reactions)
    @test (n_kmt, n_upt, n_hal, n_cld, n_smp, n_mdl) == (6, 67, 41, 6, 2, 1)
    @test n_state == 19          # 15 halide + 4 SO2uptkby state educts
    @test n_educt == 4           # the kii-limiting: educt rows
    @test length(mech.reactions) == 1089
    println("14.8.0 freeze: ", length(mech.reactions), " reactions = 966 gas + ",
            "67 uptake + 6 K_MT + 41 halide + 6 K_CLD + 2 so2-mp + 1 cloud-mdl ",
            "(19 state-second-order rows, 4 kii-limiting:educt)")
end

end  # P4 outer testset

# ═════════════════════════════════════════════════════════════════════════════
# Fix ④ (2026-11-04) — the UNSTRIPPED freeze variant
# (scripts/geoschem_het_freeze.py --keep-educts ->
# mechanisms/geoschem_14.8.0/geoschem_fullchem_het_1480_unstripped.yaml):
# the 42 option-B strips revert to KEEPER shape (state-second-order), the
# 6 K_MT rows among them (educt a state REACTANT; K_MT(1)/(4) order 3 with
# the `- SALAAL`/`- SALCAL` alkalinity-return product token netting ν=2 in
# the ODE).  KPP RCONST parity (gckpp_Rates :452-457): the row constant is
# the BARE kII (÷[O3] on the div-o3 rows), the row rate RCONST × the FULL
# mass action, educt included.  The 36 uptake/halide keepers ride the P2
# state-second-order machinery (halide fixture testsets) — this block pins
# the NEW surface: the GEOS_Chem_KMT keeper flavor + the variant census.
# ═════════════════════════════════════════════════════════════════════════════

kmt_keeper_kin(index::Int) = begin
    (_, gas, gamma, surf, educt, div) = KMT_ROWS[index]
    GEOS_Chem_KMT("K_MT", index, gas, KMT_MW[gas],
            GEOS_Chem_Het._SURF_IDX[surf], gamma, educt, div, true)
end

"""gckpp_Rates :452-457 transcription — the keeper RCONST: gates →
Ars_L1k(γ_row) → kIIR1Ltd (IEEE direct division, the same fold
ref_k_mt_post inlines — Fortran 1/0.0 = +Inf means zero gas does NOT trip
the educt lifetime floor) → the BARE kII, ÷[O3] on the div-o3 rows (the
educt mass action rides the equation, NOT the constant)."""
function ref_k_mt_kii(index::Int, st)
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
    return div ? kII / st["C"]["O3"] : kII
end

@testset "fix4 K_MT keeper: geos_chem_het_k = bare kII (RCONST parity) vs Fortran" begin
    for (sname, st) in KMT_ST
        sc = to_scenario(st)
        for r in KMT_ROWS
            kcheck("K_MTk($(r[1]))/$sname",
                   geos_chem_het_k(kmt_keeper_kin(r[1]), sc, st["C"]),
                   ref_k_mt_kii(r[1], st))
        end
    end
    # the 0/0 guard: O3 gate failed AND [O3] = 0 — exact 0, never NaN
    st = _kmt_over(_base_state(), C = Dict("O3" => 0.0))
    k = geos_chem_het_k(kmt_keeper_kin(1), to_scenario(st), st["C"])
    @test k == 0.0 && !isnan(k)
    # back-compat: the 8-arg constructor still builds the prescribed flavor
    @test kmt_kin(1) !== nothing && !kmt_kin(1).state_educt
    @test kmt_keeper_kin(1).state_educt
end

@testset "fix4 K_MT keeper: cE from the STATE, educt_conc ignored" begin
    # the fix-④ seam: to_scenario prescribes educt_conc from st["C"], so a
    # DELIBERATE divergence isolates the source — the keeper fold must
    # track the state c (what the ODE evolves), the prescribed flavor the
    # scenario literal
    st = KMT_ST["mbl"]
    sc = to_scenario(st)
    sc.educt_conc["SALAAL"] = 5.0e11      # ≠ the state's SALAAL
    sc.educt_conc["SALCAL"] = 5.0e11
    keeper = geos_chem_het_k(kmt_keeper_kin(2), sc, st["C"])
    kcheck("K_MTk-statecE", keeper, ref_k_mt_kii(2, st))
    @test keeper != geos_chem_het_k(kmt_kin(2), sc, st["C"])   # prescribed ≠ keeper
    # and the γ path follows the same state read (cap over state cE)
    kin = kmt_keeper_kin(2)
    area, radius = GEOS_Chem_Het._surface(sc, kin.surface)
    kres = ars_l1k(sc, area, radius,
                   GEOS_Chem_Het._kmt_gamma(kin, sc, st["C"]), sqrt(kin.mw))
    cE = st["C"]["SALAAL"]
    kcheck("K_MTkγ-statecE", kres / cE,
           kiir1_ltd_f(st["C"]["HCl"], cE,
                       ars_l1k_f(area, radius, kin.gamma, sqrt(kin.mw), st)))
end

@testset "fix4 K_MT keeper: fixture loader + decomposition invariant" begin
    fx = joinpath(@__DIR__, "..", "fixtures", "het_k_mt_keeper_fixture.yaml")
    lb = load_and_lower(fx; rate_handlers = geos_chem_het_handlers(),
                        photo_type = Int,           # no photo rows in fixture
                        het_type = GEOS_Chem_KMT)
    @test length(lb.hets) == 6
    @test [h.order for h in lb.hets] == [3, 2, 2, 3, 2, 2]
    @test [h.kin.index for h in lb.hets] == [1, 2, 3, 4, 5, 6]
    @test all(h -> h.kin.state_educt, lb.hets)
    # plan shape: k_{j}_K2 (+ k_{j}_o3inv on the div rows) — NO inline
    # resistor params (g1/area/radi/NUMDEN are the prescribed flavor's)
    for h in lb.hets
        names = String.(first.(GEOS_Chem_Het._row_plan(h.kin, h.j)))
        want = h.kin.div_o3 ? ["k_$(h.j)_K2", "k_$(h.j)_o3inv"] :
                              ["k_$(h.j)_K2"]
        @test names == want
    end
    # every minted parameter defaults 0 (zero-perturbation).  NO T
    # parameter exists: the whole keeper fold resolves per refresh tick
    # into k_{j}_K2 — no T symbol enters the RHS (the halide-keeper
    # precedent, pinned the same way; needs_T stays true for the
    # PRESCRIBED flavor's inline resistor)
    sys = lb.sys
    params = MTK.parameters(sys)
    @test !any(p -> String(getname(p)) == "T", params)
    for p in params
        @test iszero(MTK.getdefault(p))
    end
    # decomposition: symbolic_rate × refreshed plan == geos_chem_het_k scaled by
    # the ODE fold ODE_X^(order-1) — the RCONST reference is the BARE kII
    numfold(y) = begin
        y = try MTK.value(y) catch; y end
        y isa Real ? y :
        MTK.istree(y) ? MTK.operation(y)(map(numfold, MTK.arguments(y))...) : y
    end
    pindex = Dict(String(getname(p)) => p for p in params)
    # no T parameter in this system (pinned above) — nothing to substitute
    mech = lb.mech
    ns = length(mech.species)
    cs = only(MTK.@variables cs[1:ns])
    cvar = Dict(mech.species[i].id => cs[i] for i in 1:ns)
    csub = Dict(cs[i] => 1.0 for i in 1:ns)   # mass action divided out
    nrow, worst = 0, 0.0
    for (j, rx) in enumerate(mech.reactions)
        kin = rx.kinetics
        kin isa GEOS_Chem_KMT || continue
        nrow += 1
        ctx = ChemMechSim.RateCtx(mech, cvar, nothing, j,
                                  sum(values(rx.reactants)), nothing,
                                  nothing, Dict{Int,Any}(), nothing, Any[],
                                  Dict{Vector{Float64},Any}())
        expr = ChemMechSim.symbolic_rate(kin, rx, ctx)
        for (sname, st) in KMT_ST
            sc = to_scenario(st)
            got_ref = geos_chem_het_k(kin, sc, st["C"]) *
                      GEOS_Chem_Het.ODE_X^(sum(values(rx.reactants)) - 1)
            plan = GEOS_Chem_Het._row_plan(kin, j)
            sub = Dict(pindex[String(n)] => fn(sc, st["C"]) for (n, fn) in plan)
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
    println("K_MT keeper decomposition: ", nrow, " rows × ", length(KMT_ST),
            " states, worst rel err ", worst)
end

const _MECH1480U = Ref{Any}()
function mech1480u()
    isassigned(_MECH1480U) && return _MECH1480U[]
    println("loading 14.8.0 UNSTRIPPED variant ...")
    _MECH1480U[] = load_mechanism(joinpath(@__DIR__, "..", "..", "mechanisms",
                                           "geoschem_14.8.0",
                                           "geoschem_fullchem_het_1480_unstripped.yaml");
                                  rate_type_handlers =
                                      merge(geos_chem_gas_handlers(),
                                            geos_chem_het_handlers()))
end

@testset "fix4 variant census (all 61 second-order rows are keepers)" begin
    mech = mech1480u()
    kmtrs = [rx for rx in mech.reactions if rx.kinetics isa GEOS_Chem_KMT]
    @test length(kmtrs) == 6
    @test all(rx -> rx.kinetics.state_educt, kmtrs)
    byidx = Dict(rx.kinetics.index => sum(values(rx.reactants)) for rx in kmtrs)
    @test [byidx[i] for i in 1:6] == [3, 2, 2, 3, 2, 2]
    # K_MT(1)/(4): the `- SALAAL`/`- SALCAL` token = a NEGATIVE product
    # coefficient — ν=2 educt consumption in the net ODE stoichiometry
    spname = Dict(sp.id => sp.name for sp in mech.species)
    for (idx, ed) in (1 => "SALAAL", 4 => "SALCAL")
        rx = only(r for r in kmtrs if r.kinetics.index == idx)
        sid = only(k for (k, v) in spname if v == ed)
        @test rx.products[sid] == -1.0
        @test rx.reactants[sid] == 1.0
    end
    n_state_upt = count(rx.kinetics isa GEOS_Chem_HetUptake &&
                        rx.kinetics.state_second_order !== nothing
                        for rx in mech.reactions)
    n_pres_upt = count(rx.kinetics isa GEOS_Chem_HetUptake &&
                       rx.kinetics.second_order !== nothing
                       for rx in mech.reactions)
    @test n_pres_upt == 0            # NO prescribed rows left in the variant
    @test n_state_upt == 55          # 19 shipped + 36 reverted strips
    @test n_state_upt + length(kmtrs) == 61     # the freeze census's 61
    @test length(mech.reactions) == 1089
    # the reservoirs are state species (the deplete experiment reads them)
    for nm in ("SALAAL", "SALCAL", "SALACL", "SALCCL", "BrSALA", "BrSALC")
        @test any(sp.name == nm for sp in mech.species)
    end
    println("14.8.0 unstripped variant: ", length(mech.reactions),
            " reactions; 61 keeper rows (55 uptake/halide + 6 K_MT), 0 prescribed")
end

# —— scenarios shard (driver extraction, 2026-11-05) —————————————————————————
# het_box.jl's scenario machine (prescribed_scenario / so2mp_scenario /
# scenario_fun / relhum_t, the T0/C_AIR/PPB constants, and the KPP timeline
# serialization table) moved into this module as het/scenarios.jl (analysis
# report architecture item 1) so het_row_dump.jl no longer includes the
# driver as a library.  Pins the semantic invariants the move must not
# disturb — every value is documented in the moved docstrings.
@testset "scenarios shard (driver extraction)" begin
    sc = GEOS_Chem_Het.prescribed_scenario()
    @test sc.aClVol ≈ sc.aClArea * sc.aClRadi / 3      # wet-volume derivation fix (2026-11-04)
    @test sc.xVol == sc.xArea .* sc.xRadi ./ 3
    @test iszero(sc.H_PLUS)                            # upstream parity pin (SetStateHet :209)
    @test sc.NUMDEN ≈ GEOS_Chem_Het.C_AIR * 6.022140857e23 / 1.0e6
    @test GEOS_Chem_Het.T0 == 298.0
    s2 = GEOS_Chem_Het.so2mp_scenario()
    @test s2.KaqHMS == 3.6e-7 && s2.KaqHMS2 == 1.08e-21   # SetHetState :724/:731 closed forms
    @test s2.gamma_SO2_H2O2 == 5.0e-5                     # representative mid-range literal
    @test iszero(s2.H_PLUS)                              # overlay keeps the H_PLUS=0 pin
    @test GEOS_Chem_Het.relhum_t(4.0 * 3600) ≈ 90.0     # pre-dawn max (mean 60, amp 30)
    @test GEOS_Chem_Het.relhum_t(16.0 * 3600) ≈ 30.0    # mid-afternoon min
    # KPP timeline serialization moved with the machine: the literal and the
    # State_Het table agree (6-col prefix + table + 7-col K fallback)
    @test GEOS_Chem_Het._kpp_derived_header() == GEOS_Chem_Het.KPP_TIMELINE_HEADER
    @test length(split(GEOS_Chem_Het.KPP_TIMELINE_HEADER, ",")) ==
          6 + length(GEOS_Chem_Het.KPP_STATEHET_COLS) + 7
end

@testset "state/deplete scenario constructors (driver seam dedup, 2026-11-05)" begin
    base = with_overrides(prescribed_scenario();
                          educt_conc = Dict("HCl" => 2.0e8, "HBr" => 3.0e8))
    base_at = _ -> base                       # frozen-mode 常量形状
    s = state_scenario(base_at)(0.0, Dict{String,Float64}())
    @test s isa HetScenario                  # statechain 透传（Gap 3 seam）
    d0 = deplete_scenario(base_at)(0.0, Dict{String,Float64}())
    @test d0.educt_conc["HCl"] == 2.0e8       # 缺席键保持 base 字面量
    d1 = deplete_scenario(base_at)(0.0, Dict("HCl" => 1.0e8))
    @test d1.educt_conc["HCl"] == 1.0e8       # live 键覆盖
    @test d1.educt_conc["HBr"] == 3.0e8       # 兄弟键不动
end
