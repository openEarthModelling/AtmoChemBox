#include "geoschem/GCTemperatureBranchRate.h"
#include <cmath>

namespace geoschem {

void GCTemperatureBranchRate::setParameters(const Cantera::AnyMap& node,
                                             const Cantera::UnitStack& /*rate_units*/)
{
    Cantera::ReactionRate::setParameters(node, Cantera::UnitStack());
    m_a0 = node.getDouble("a0", NAN);
    m_c0 = node.getDouble("c0", 0.0);
    m_a1 = node.getDouble("a1", 0.0);
    m_c1 = node.getDouble("c1", 0.0);
    int order = node.getInt("order", 2);
    m_conversion_factor = cgs_to_si_rate_factor(order);
    m_valid = true;
}

void GCTemperatureBranchRate::getParameters(Cantera::AnyMap& node) const
{
    if (!valid()) return;
    node["a0"] = m_a0;
    node["c0"] = m_c0;
    node["a1"] = m_a1;
    node["c1"] = m_c1;
}

void GCTemperatureBranchRate::validate(const std::string& equation,
                                        const Cantera::Kinetics& /*kin*/)
{
    if (!valid()) {
        throw Cantera::InputFileError("GCTemperatureBranchRate::validate", m_input,
            "Rate not configured for reaction '{}'", equation);
    }
}

double GCTemperatureBranchRate::evalFromStruct(const GeoschemRateData& shared_data) const
{
    double T = shared_data.temperature;
    double k = m_a0 * std::exp(m_c0 / T) / (1.0 + m_a1 * std::exp(m_c1 / T));
    return k * m_conversion_factor;
}

} // namespace geoschem
