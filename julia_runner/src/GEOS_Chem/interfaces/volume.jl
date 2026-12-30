include("../het/cloud_mdl.jl")

struct SeaSaltTransfer
    index::Int
    mw_species::String
    mw::Float64
    surface::Int
    gamma::Float64
    educt::String
    dynamic::Bool
    div_o3::Bool
end

struct CloudSulfur
    index::Int
end

struct AerosolHMS
    kparam::Symbol
end

struct CloudMDL end

function _sea_salt_transfer(hp, order)
    allowed = ("function", "index", "mw-species", "mw", "surface", "gamma",
               "second-order", "state-second-order", "div-o3")
    extra = setdiff(keys(hp), allowed)
    isempty(extra) || throw(ArgumentError("unexpected K_MT parameters $extra"))
    hp["function"] == "K_MT" || throw(ArgumentError("expected K_MT"))
    i = Int(hp["index"])
    1 <= i <= 6 || throw(ArgumentError("invalid K_MT index $i"))
    state = haskey(hp, "state-second-order")
    state != haskey(hp, "second-order") ||
        throw(ArgumentError("K_MT($i) requires exactly one alkalinity reservoir"))
    educt = hp[state ? "state-second-order" : "second-order"]
    surface = hp["surface"]
    (surface, educt) == (i <= 3 ? ("SSA", "SALAAL") : ("SSC", "SALCAL")) ||
        throw(ArgumentError("invalid K_MT($i) surface and reservoir $surface/$educt"))
    gas, div_o3 = hp["mw-species"], get(hp, "div-o3", false)
    gas == ("SO2", "HCl", "HNO3")[mod1(i, 3)] && div_o3 === (gas == "SO2") ||
        throw(ArgumentError("invalid K_MT($i) gas or div-o3 flag"))
    order == 1 + state + div_o3 || throw(ArgumentError("invalid K_MT($i) order $order"))
    mw, gamma = hp["mw"], hp["gamma"]
    isfinite(mw) && mw > 0 && 0 <= gamma <= 1 ||
        throw(ArgumentError("invalid K_MT($i) molecular weight or uptake coefficient"))
    return SeaSaltTransfer(i, gas, mw, _SURF_IDX[surface], gamma, educt, state, div_o3)
end

function parse_volume(row::AbstractDict)
    family, order = row["type"], row["order"]
    family == "gc-het-sulfate-seasalt" && return _sea_salt_transfer(row["het-params"], order)
    haskey(row, "het-params") && throw(ArgumentError("$family does not accept het-params"))
    if family == "gc-het-aqueous"
        i = Int(row["index"])
        1 <= i <= 6 && order == (2, 2, 1, 2, 1, 3)[i] ||
            throw(ArgumentError("invalid K_CLD($i) or order $order"))
        return CloudSulfur(i)
    elseif family == "gc-het-cloud-mdl"
        order == 1 || throw(ArgumentError("K_MDL requires order 1"))
        return CloudMDL()
    elseif family == "gc-het-so2-mp"
        spec = (row["function"], row["kparam"], order)
        spec in (("HMSDecomp", "KaqHMS", 1), ("HMSOxidation", "KaqHMS2", 3)) ||
            throw(ArgumentError("invalid aerosol HMS declaration $spec"))
        return AerosolHMS(Symbol(row["kparam"]))
    end
    throw(ArgumentError("unknown GEOS volume family $family"))
end

function coefficient(law::SeaSaltTransfer, sc::HetScenario, c, cache)
    alk = get(law.dynamic ? c : sc.educt_conc, law.educt, 0.0)
    o3 = get(c, "O3", 0.0)
    active = alk > 0.1 && (!law.div_o3 || o3 > 1e10)
    area, radius = _surface(sc, law.surface)
    freq = active ? ars_l1k(sc, area, radius, law.gamma, sqrt(law.mw)) : 0.0
    face = Contribution(term_id=1, id=Symbol(HET_SURFACES[law.surface]), frequency=freq,
        area=100 * area, velocity=area > 0 ? freq / (100 * area) : 0.0,
        gamma=law.gamma, parameterization=:K_MT)
    active || return (; k=0.0, parts=[face])
    k = kiir1_ltd(get(c, law.mw_species, 0.0), alk, freq)
    law.dynamic || (k *= alk)
    law.div_o3 && (k /= o3)
    return (; k, parts=[face])
end

function _cloud_sulfur_rates(sc, c)
    ch = _kcl_chain(sc, c)
    isnothing(ch) && return ntuple(_ -> 0.0, 6)
    liquid = ch.LWC * ch.RT * ch.FC
    dissolved = ch.FHCSO2 * ch.XSO2g * liquid
    oxidation = ch.KO0 * ch.XSO2aq + ch.KO1 * ch.XHSO3 + ch.KO2 * ch.XSO3
    addition = ch.KHCHO1 * ch.XHSO3 + ch.KHCHO2 * ch.XSO3
    # AQCHEM_SO2 uses the molecular Henry constant for H2O2 oxidation.
    return (ch.KH2O2 * ch.Ks1 * ch.FHCH2O2 * ch.HCSO2 * ch.XH2O2g *
                ch.XSO2g * ch.P * liquid * ch.CNVFAC,
            oxidation * dissolved * ch.P * ch.HCO3 * ch.XO3g * ch.CNVFAC,
            ch.metcat * dissolved,
            addition * dissolved * ch.P * ch.HCHCHO * ch.XCH2Og * ch.CNVFAC,
            0.7 * ch.KHMS * ch.Kw1 * ch.Hinv * ch.FC,
            1e-19 * 0.7 * ch.KHMS2 * ch.FC / c["SO2"])
end

function coefficient(law::CloudSulfur, sc::HetScenario, c, cache)
    rates = get!(cache, :cloud_sulfur) do
        _cloud_sulfur_rates(sc, c)
    end::NTuple{6,Float64}
    return (; k=rates[law.index], parts=Contribution[])
end

coefficient(law::AerosolHMS, sc::HetScenario, c, cache) =
    (; k=getproperty(sc, law.kparam), parts=Contribution[])

coefficient(::CloudMDL, sc::HetScenario, c, cache) =
    (; k=_set_so2_open(sc, c) ? _k_mdl(sc, c) : 0.0, parts=Contribution[])
