#include "geoschem/GCEpoRate.h"
#include <cmath>

namespace geoschem {

void GCEpoRate::setParameters(const Cantera::AnyMap& node,
                               const Cantera::UnitStack& /*rate_units*/)
{
    Cantera::ReactionRate::setParameters(node, Cantera::UnitStack());
    m_a1 = node.getDouble("a1", NAN);
    m_e1 = node.getDouble("e1", 0.0);
    m_m1 = node.getDouble("m1", 0.0);
    int order = node.getInt("order", 2);
    m_conversion_factor = cgs_to_si_rate_factor(order);
    m_valid = true;
}

void GCEpoRate::getParameters(Cantera::AnyMap& node) const
{
    if (!valid()) return;
    node["a1"] = m_a1;
    node["e1"] = m_e1;
    node["m1"] = m_m1;
}

void GCEpoRate::validate(const std::string& equation,
                          const Cantera::Kinetics& /*kin*/)
{
    if (!valid()) {
        throw Cantera::InputFileError("GCEpoRate::validate", m_input,
            "Rate not configured for reaction '{}'", equation);
    }
}

double GCEpoRate::evalFromStruct(const GeoschemRateData& shared_data) const
{
    double T = shared_data.temperature;
    double M = si_to_cgs_conc(shared_data.C_SI);
    double k = m_a1 * std::exp(m_e1 / T) / (1.0 + m_m1 * M);
    return k * m_conversion_factor;
}

} // namespace geoschem
