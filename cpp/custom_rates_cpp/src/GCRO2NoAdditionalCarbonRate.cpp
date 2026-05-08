#include "geoschem/GCRO2NoAdditionalCarbonRate.h"
#include <cmath>

namespace geoschem {

void GCRO2NoAdditionalCarbonRate::setParameters(const Cantera::AnyMap& node,
                                                  const Cantera::UnitStack& /*rate_units*/)
{
    Cantera::ReactionRate::setParameters(node, Cantera::UnitStack());
    m_a0 = node.getDouble("a0", NAN);
    m_c0 = node.getDouble("c0", 0.0);
    m_a1 = node.getDouble("a1", 0.0);
    m_branch = node.getString("branch", "A");
    int order = node.getInt("order", 2);
    m_conversion_factor = cgs_to_si_rate_factor(order);
    m_valid = true;
}

void GCRO2NoAdditionalCarbonRate::getParameters(Cantera::AnyMap& node) const
{
    if (!valid()) return;
    node["a0"] = m_a0;
    node["c0"] = m_c0;
    node["a1"] = m_a1;
    node["branch"] = m_branch;
}

void GCRO2NoAdditionalCarbonRate::validate(const std::string& equation,
                                            const Cantera::Kinetics& /*kin*/)
{
    if (!valid()) {
        throw Cantera::InputFileError("GCRO2NoAdditionalCarbonRate::validate", m_input,
            "Rate not configured for reaction '{}'", equation);
    }
}

double GCRO2NoAdditionalCarbonRate::evalFromStruct(const GeoschemRateData& shared_data) const
{
    double T = shared_data.temperature;
    double M = si_to_cgs_conc(shared_data.C_SI);
    double k0 = m_a0 * std::exp(m_c0 / T);
    double xxyn = 1.94e-22 * std::exp(0.97 * m_a1) * M;
    double yyyn = 0.826 * std::pow(300.0 / T, 8.1);
    double xyrat = xxyn / yyyn;
    double aaa = std::log10(std::max(xyrat, 1e-30));
    double zzyn = 1.0 / (1.0 + aaa * aaa);
    double rarb = (xxyn / (1.0 + xyrat)) * std::pow(0.411, zzyn);
    double fyrno3 = rarb / (1.0 + rarb);
    double k;
    if (m_branch == "A") {
        k = k0 * fyrno3;
    } else {
        k = k0 * (1.0 - fyrno3);
    }
    return k * m_conversion_factor;
}

} // namespace geoschem
