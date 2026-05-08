#include "geoschem/GCHacohRate.h"
#include <cmath>

namespace geoschem {

void GCHacohRate::setParameters(const Cantera::AnyMap& node,
                                 const Cantera::UnitStack& /*rate_units*/)
{
    Cantera::ReactionRate::setParameters(node, Cantera::UnitStack());
    m_a0 = node.getDouble("a0", NAN);
    m_c0 = node.getDouble("c0", 0.0);
    m_branch = node.getString("branch", "A");
    int order = node.getInt("order", 2);
    m_conversion_factor = cgs_to_si_rate_factor(order);
    m_valid = true;
}

void GCHacohRate::getParameters(Cantera::AnyMap& node) const
{
    if (!valid()) return;
    node["a0"] = m_a0;
    node["c0"] = m_c0;
    node["branch"] = m_branch;
}

void GCHacohRate::validate(const std::string& equation,
                            const Cantera::Kinetics& /*kin*/)
{
    if (!valid()) {
        throw Cantera::InputFileError("GCHacohRate::validate", m_input,
            "Rate not configured for reaction '{}'", equation);
    }
}

double GCHacohRate::evalFromStruct(const GeoschemRateData& shared_data) const
{
    double T = shared_data.temperature;
    double k0 = m_a0 * std::exp(m_c0 / T);
    double frac = std::max(1.0 - 23.7 * std::exp(-T / 60.0), 0.0);
    double k;
    if (m_branch == "A") {
        k = k0 * frac;
    } else {
        k = k0 * (1.0 - frac);
    }
    return k * m_conversion_factor;
}

} // namespace geoschem
