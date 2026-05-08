#include "geoschem/GCNitAlkRate.h"
#include <cmath>

namespace geoschem {

void GCNitAlkRate::setParameters(const Cantera::AnyMap& node,
                                  const Cantera::UnitStack& /*rate_units*/)
{
    Cantera::ReactionRate::setParameters(node, Cantera::UnitStack());
    m_a0 = node.getDouble("a0", NAN);
    m_b0 = node.getDouble("b0", 0.0);
    m_c0 = node.getDouble("c0", 0.0);
    m_n = node.getDouble("n", 0.0);
    m_x0 = node.getDouble("x0", 0.0);
    m_y0 = node.getDouble("y0", 0.0);
    m_branch = node.getString("branch", "nit");
    int order = node.getInt("order", 2);
    m_conversion_factor = cgs_to_si_rate_factor(order);
    m_valid = true;
}

void GCNitAlkRate::getParameters(Cantera::AnyMap& node) const
{
    if (!valid()) return;
    node["a0"] = m_a0;
    node["b0"] = m_b0;
    node["c0"] = m_c0;
    node["n"] = m_n;
    node["x0"] = m_x0;
    node["y0"] = m_y0;
    node["branch"] = m_branch;
}

void GCNitAlkRate::validate(const std::string& equation,
                             const Cantera::Kinetics& /*kin*/)
{
    if (!valid()) {
        throw Cantera::InputFileError("GCNitAlkRate::validate", m_input,
            "Rate not configured for reaction '{}'", equation);
    }
}

double GCNitAlkRate::evalFromStruct(const GeoschemRateData& shared_data) const
{
    double T = shared_data.temperature;
    double M = si_to_cgs_conc(shared_data.C_SI);

    double k0 = 2.0e-22 * std::exp(m_n) * M;
    double k1 = 0.43 * std::pow(T / 298.0, -8.0);
    double xyrat = k0 / k1;
    double blog = std::log10(std::max(xyrat, 1e-30));
    double fexp = 1.0 / (1.0 + blog * blog);
    double k2 = (k0 / (1.0 + xyrat)) * std::pow(0.41, fexp);
    double k4 = m_a0 * (m_x0 - T * m_y0);
    double k_arr = k4 * std::exp(m_b0 / T);
    double k;
    if (m_branch == "nit") {
        k = k_arr * k2 / (k2 + m_c0);
    } else {
        k = k_arr * m_c0 / (k2 + m_c0);
    }
    return std::max(k, 0.0) * m_conversion_factor;
}

} // namespace geoschem
