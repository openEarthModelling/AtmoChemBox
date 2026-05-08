#include "geoschem/GCRO2HO2Rate.h"
#include <cmath>

namespace geoschem {

void GCRO2HO2Rate::setParameters(const Cantera::AnyMap& node,
                                  const Cantera::UnitStack& /*rate_units*/)
{
    Cantera::ReactionRate::setParameters(node, Cantera::UnitStack());
    m_a0 = node.getDouble("a0", NAN);
    m_c0 = node.getDouble("c0", 0.0);
    m_a1 = node.getDouble("a1", 0.0);
    int order = node.getInt("order", 2);
    m_conversion_factor = cgs_to_si_rate_factor(order);
    m_valid = true;
}

void GCRO2HO2Rate::getParameters(Cantera::AnyMap& node) const
{
    if (!valid()) return;
    node["a0"] = m_a0;
    node["c0"] = m_c0;
    node["a1"] = m_a1;
}

void GCRO2HO2Rate::validate(const std::string& equation,
                             const Cantera::Kinetics& /*kin*/)
{
    if (!valid()) {
        throw Cantera::InputFileError("GCRO2HO2Rate::validate", m_input,
            "Rate not configured for reaction '{}'", equation);
    }
}

double GCRO2HO2Rate::evalFromStruct(const GeoschemRateData& shared_data) const
{
    double T = shared_data.temperature;
    double k = m_a0 * std::exp(m_c0 / T) * (1.0 - std::exp(-0.245 * m_a1));
    return k * m_conversion_factor;
}

} // namespace geoschem
