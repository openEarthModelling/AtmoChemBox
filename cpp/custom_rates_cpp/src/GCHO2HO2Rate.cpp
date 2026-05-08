#include "geoschem/GCHO2HO2Rate.h"
#include <cmath>

namespace geoschem {

void GCHO2HO2Rate::setParameters(const Cantera::AnyMap& node,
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

void GCHO2HO2Rate::getParameters(Cantera::AnyMap& node) const
{
    if (!valid()) return;
    node["a0"] = m_a0;
    node["c0"] = m_c0;
    node["a1"] = m_a1;
    node["c1"] = m_c1;
}

void GCHO2HO2Rate::validate(const std::string& equation,
                             const Cantera::Kinetics& /*kin*/)
{
    if (!valid()) {
        throw Cantera::InputFileError("GCHO2HO2Rate::validate", m_input,
            "Rate not configured for reaction '{}'", equation);
    }
}

double GCHO2HO2Rate::evalFromStruct(const GeoschemRateData& shared_data) const
{
    double T = shared_data.temperature;
    double M = si_to_cgs_conc(shared_data.C_SI);
    double H2O = shared_data.H2O_X * shared_data.C_SI * 6.02214076e20;
    double k0 = m_a0 * std::exp(m_c0 / T);
    double k1 = m_a1 * std::exp(m_c1 / T);
    double k = (k0 + k1 * M) * (1.0 + 1.4e-21 * H2O * std::exp(2200.0 / T));
    return k * m_conversion_factor;
}

} // namespace geoschem
