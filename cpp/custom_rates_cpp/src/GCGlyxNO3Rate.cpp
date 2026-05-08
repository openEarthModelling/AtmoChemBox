#include "geoschem/GCGlyxNO3Rate.h"
#include <cmath>

namespace geoschem {

void GCGlyxNO3Rate::setParameters(const Cantera::AnyMap& node,
                                   const Cantera::UnitStack& /*rate_units*/)
{
    Cantera::ReactionRate::setParameters(node, Cantera::UnitStack());
    m_a0 = node.getDouble("a0", NAN);
    m_c0 = node.getDouble("c0", 0.0);
    int order = node.getInt("order", 2);
    m_conversion_factor = cgs_to_si_rate_factor(order);
    m_valid = true;
}

void GCGlyxNO3Rate::getParameters(Cantera::AnyMap& node) const
{
    if (!valid()) return;
    node["a0"] = m_a0;
    node["c0"] = m_c0;
}

void GCGlyxNO3Rate::validate(const std::string& equation,
                              const Cantera::Kinetics& /*kin*/)
{
    if (!valid()) {
        throw Cantera::InputFileError("GCGlyxNO3Rate::validate", m_input,
            "Rate not configured for reaction '{}'", equation);
    }
}

double GCGlyxNO3Rate::evalFromStruct(const GeoschemRateData& shared_data) const
{
    double T = shared_data.temperature;
    double M = si_to_cgs_conc(shared_data.C_SI);
    double O2 = M * 0.2095;
    double k = m_a0 * std::exp(m_c0 / T) * (O2 + 3.5e18) / (2.0 * O2 + 3.5e18);
    return k * m_conversion_factor;
}

} // namespace geoschem
