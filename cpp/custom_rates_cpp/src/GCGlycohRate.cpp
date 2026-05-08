#include "geoschem/GCGlycohRate.h"
#include <cmath>

namespace geoschem {

void GCGlycohRate::setParameters(const Cantera::AnyMap& node,
                                  const Cantera::UnitStack& /*rate_units*/)
{
    Cantera::ReactionRate::setParameters(node, Cantera::UnitStack());
    m_a0 = node.getDouble("a0", NAN);
    m_branch = node.getString("branch", "A");
    int order = node.getInt("order", 2);
    m_conversion_factor = cgs_to_si_rate_factor(order);
    m_valid = true;
}

void GCGlycohRate::getParameters(Cantera::AnyMap& node) const
{
    if (!valid()) return;
    node["a0"] = m_a0;
    node["branch"] = m_branch;
}

void GCGlycohRate::validate(const std::string& equation,
                             const Cantera::Kinetics& /*kin*/)
{
    if (!valid()) {
        throw Cantera::InputFileError("GCGlycohRate::validate", m_input,
            "Rate not configured for reaction '{}'", equation);
    }
}

double GCGlycohRate::evalFromStruct(const GeoschemRateData& shared_data) const
{
    double T = shared_data.temperature;
    double frac = std::max(1.0 - 11.0729 * std::exp(-T / 73.0), 0.0);
    double k;
    if (m_branch == "A") {
        k = m_a0 * frac;
    } else {
        k = m_a0 * (1.0 - frac);
    }
    return k * m_conversion_factor;
}

} // namespace geoschem
