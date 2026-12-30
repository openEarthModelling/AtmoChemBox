"""
    HgScenario(met::HetScenario; fracOrgAer, in_troposphere=!met.stratBox, kpp_wrapper=false)

Supply the host fraction of Hg(II) going to organic aerosol. The 14.8.0
Hg_SetStateHet gate and cloud fractions follow the meteorology. By default
γ and √MW follow the YAML contract. Set `kpp_wrapper=true` to reproduce
the reversed arguments in Hg_RateLawFuncs.F90 lines 135 and 153.
"""
struct HgScenario
    met::HetScenario
    fracOrgAer::Float64
    cloudBox::Bool
    kpp_wrapper::Bool

    function HgScenario(met::HetScenario; fracOrgAer::Real, in_troposphere::Bool=!met.stratBox,
                        kpp_wrapper::Bool=false)
        0 <= fracOrgAer <= 1 || throw(ArgumentError("fracOrgAer must be in [0, 1]"))
        isfinite(met.T) && met.T > 0 && isfinite(met.NUMDEN) && met.NUMDEN > 0 ||
            throw(ArgumentError("Expected positive finite T [K] and NUMDEN [molecule/cm³]"))
        isfinite(met.CldFr) && all(x -> isfinite(x) && x >= 0, (met.aLiq, met.rLiq, met.aIce)) ||
            throw(ArgumentError("Invalid Hg cloud fraction, area or radius"))
        cloudy = in_troposphere || met.T >= 258 || met.CldFr >= 1e-3
        f = clamp(met.CldFr, 0.0, 1.0)
        new(with_overrides(met; CldFr=f, ClearFr=1-f), fracOrgAer, cloudy, kpp_wrapper)
    end
end

HgScenario(; fracOrgAer, kpp_wrapper=false, stratBox=false, in_troposphere=!stratBox, kwargs...) =
    HgScenario(HetScenario(; stratBox, kwargs...); fracOrgAer, in_troposphere, kpp_wrapper)

struct HgUptake
    organic::Bool
    gamma::Float64
    mw::Float64
end

function parse_hg(row::AbstractDict)
    p = row["het-params"]
    keys(p) == Set(("function", "product", "gamma", "mw", "mw-species")) ||
        throw(ArgumentError("Invalid gc-het-hg parameters for $(row["equation"])"))
    organic = p["function"] == "Het_HgIIP_Org"
    organic || p["function"] == "Het_HgIIP_Inorg" ||
        throw(ArgumentError("Unknown Hg rate function $(p["function"])"))
    product, aerosol = organic ? ("organic", "Hg2ORGP") : ("inorganic", "Hg2ClP")
    row["type"] == "gc-het-hg" && row["order"] == 1 && p["product"] == product &&
        row["equation"] == "$(p["mw-species"]) => $aerosol" ||
        throw(ArgumentError("Inconsistent Hg cloud reaction $(row["equation"])"))
    0 <= p["gamma"] <= 1 && isfinite(p["mw"]) && p["mw"] > 0 ||
        throw(ArgumentError("Expected Hg probability in [0, 1] and positive finite MW [g/mol]"))
    return HgUptake(organic, p["gamma"], p["mw"])
end

function cloud_het_hg(sc::HgScenario, law::HgUptake)
    met = sc.met
    (!sc.cloudBox || met.CldFr < 1e-4 || met.aLiq + met.aIce <= 0) && return 0.0
    gamma, sr_mw = law.gamma, sqrt(law.mw)
    if sc.kpp_wrapper
        gamma, sr_mw = sr_mw, gamma
    end
    kic = ars_l1k(met, met.aLiq, met.rLiq, gamma, sr_mw)
    entrainment = _safe_div(3600.0 * met.ClearFr, met.CldFr, 1e30)
    in_cloud = _safe_div(1.0, met.CldFr * kic, 1e30)
    return _safe_div(1.0, entrainment + in_cloud, 0.0)
end

function coefficient(law::HgUptake, sc::HgScenario, c, cache)
    captures = get!(Dict{Tuple{Float64,Float64},Float64}, cache, :hg_capture)
    capture = get!(captures, (law.gamma, law.mw)) do
        cloud_het_hg(sc, law)
    end
    branch = law.organic ? sc.fracOrgAer : 1 - sc.fracOrgAer
    k = capture * branch
    gamma = sc.kpp_wrapper ? missing : law.gamma
    parameterization = sc.kpp_wrapper ? :Het_HgIIP_wrapper : :CloudHet_Hg
    parts = [Contribution(; term_id=1, id=:cloud, kind=:cloud, frequency=k, gamma, branch,
                          parameterization)]
    return (; k, parts)
end
