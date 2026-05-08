#include "geoschem/GCJPLAcRate.h"
#include <cmath>

namespace geoschem {

void GCJPLAcRate::setParameters(const Cantera::AnyMap& node,
                                 const Cantera::UnitStack& /*rate_units*/)
{
    Cantera::ReactionRate::setParameters(node, Cantera::UnitStack());
    m_a1 = node.getDouble("a1", NAN);
    m_b1 = node.getDouble("b1", 0.0);
    m_a2 = node.getDouble("a2", 0.0);
    m_b2 = node.getDouble("b2", 0.0);
    m_a3 = node.getDouble("a3", 0.0);
    m_c3 = node.getDouble("c3", 0.0);
    m_fv = node.getDouble("fv", 0.0);
    int order = node.getInt("order", 2);
    m_conversion_factor = cgs_to_si_rate_factor(order);
    m_valid = true;
}

void GCJPLAcRate::getParameters(Cantera::AnyMap& node) const
{
    if (!valid()) return;
    node["a1"] = m_a1;
    node["b1"] = m_b1;
    node["a2"] = m_a2;
    node["b2"] = m_b2;
    node["a3"] = m_a3;
    node["c3"] = m_c3;
    node["fv"] = m_fv;
}

void GCJPLAcRate::validate(const std::string& equation,
                            const Cantera::Kinetics& /*kin*/)
{
    if (!valid()) {
        throw Cantera::InputFileError("GCJPLAcRate::validate", m_input,
            "Rate not configured for reaction '{}'", equation);
    }
}

double GCJPLAcRate::evalFromStruct(const GeoschemRateData& shared_data) const
{
    double T = shared_data.temperature;
    double M = si_to_cgs_conc(shared_data.C_SI);
    double k300 = 300.0 / T;
    double rlow = m_a1 * std::pow(k300, m_b1) * M;
    double rhigh = m_a2 * std::pow(k300, m_b2);
    double xyrat = rlow / rhigh;
    double blog = std::log10(std::max(xyrat, 1e-30));
    double fexp = 1.0 / (1.0 + blog * blog);
    double k1 = rlow * std::pow(m_fv, fexp) / (1.0 + xyrat);
    double k2 = m_a3 * std::exp(m_c3 / T);
    double k = k2 * (1.0 - k1 / rhigh);
    return k * m_conversion_factor;
}

} // namespace geoschem
