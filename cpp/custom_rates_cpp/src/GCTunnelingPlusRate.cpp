#include "geoschem/GCTunnelingPlusRate.h"
#include <cmath>

namespace geoschem {

void GCTunnelingPlusRate::setParameters(const Cantera::AnyMap& node,
                                         const Cantera::UnitStack& /*rate_units*/)
{
    Cantera::ReactionRate::setParameters(node, Cantera::UnitStack());
    m_a0 = node.getDouble("a0", NAN);
    m_b0 = node.getDouble("b0", 0.0);
    m_c0 = node.getDouble("c0", 0.0);
    m_d0 = node.getDouble("d0", 0.0);
    m_e0 = node.getDouble("e0", 0.0);
    int order = node.getInt("order", 2);
    m_conversion_factor = cgs_to_si_rate_factor(order);
    m_valid = true;
}

void GCTunnelingPlusRate::getParameters(Cantera::AnyMap& node) const
{
    if (!valid()) return;
    node["a0"] = m_a0;
    node["b0"] = m_b0;
    node["c0"] = m_c0;
    node["d0"] = m_d0;
    node["e0"] = m_e0;
}

void GCTunnelingPlusRate::validate(const std::string& equation,
                                    const Cantera::Kinetics& /*kin*/)
{
    if (!valid()) {
        throw Cantera::InputFileError("GCTunnelingPlusRate::validate", m_input,
            "Rate not configured for reaction '{}'", equation);
    }
}

double GCTunnelingPlusRate::evalFromStruct(const GeoschemRateData& shared_data) const
{
    double T = shared_data.temperature;
    double k = m_a0 * (m_d0 + T * m_e0) * std::exp(m_b0 / T) * std::exp(m_c0 / (T * T * T));
    return std::max(k, 0.0) * m_conversion_factor;
}

} // namespace geoschem
