#include "geoschem/GCISORate.h"
#include <cmath>

namespace geoschem {

void GCISORate::setParameters(const Cantera::AnyMap& node,
                               const Cantera::UnitStack& /*rate_units*/)
{
    Cantera::ReactionRate::setParameters(node, Cantera::UnitStack());
    m_a0 = node.getDouble("a0", NAN);
    m_b0 = node.getDouble("b0", 0.0);
    m_c0 = node.getDouble("c0", 0.0);
    m_d0 = node.getDouble("d0", 0.0);
    m_e0 = node.getDouble("e0", 0.0);
    m_f0 = node.getDouble("f0", 0.0);
    m_g0 = node.getDouble("g0", 0.0);
    m_branch = node.getString("branch", "1");
    int order = node.getInt("order", 2);
    m_conversion_factor = cgs_to_si_rate_factor(order);
    m_valid = true;
}

void GCISORate::getParameters(Cantera::AnyMap& node) const
{
    if (!valid()) return;
    node["a0"] = m_a0;
    node["b0"] = m_b0;
    node["c0"] = m_c0;
    node["d0"] = m_d0;
    node["e0"] = m_e0;
    node["f0"] = m_f0;
    node["g0"] = m_g0;
    node["branch"] = m_branch;
}

void GCISORate::validate(const std::string& equation,
                          const Cantera::Kinetics& /*kin*/)
{
    if (!valid()) {
        throw Cantera::InputFileError("GCISORate::validate", m_input,
            "Rate not configured for reaction '{}'", equation);
    }
}

double GCISORate::evalFromStruct(const GeoschemRateData& shared_data) const
{
    double T = shared_data.temperature;
    double k0 = m_d0 * std::exp(m_e0 / T) * std::exp(1.0e8 / (T * T * T));
    double k1 = m_f0 * std::exp(m_g0 / T);
    double k2 = m_c0 * k0 / (k0 + k1);
    double k_arr = m_a0 * std::exp(m_b0 / T);
    double k;
    if (m_branch == "1") {
        k = k_arr * (1.0 - k2);
    } else {
        k = k_arr * k2;
    }
    return k * m_conversion_factor;
}

} // namespace geoschem
