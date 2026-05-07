#include "environment.h"
#include "cantera/thermo/ThermoPhase.h"
#include <cmath>

static const double PI = 3.14159265358979323846;

Environment::Environment(const SimConfig& cfg) : m_cfg(cfg) {}

void Environment::update(double t, Cantera::shared_ptr<Cantera::Solution> gas)
{
    // Simple diurnal cycle model
    double hour = std::fmod(t / 3600.0, 24.0);
    double zenith_deg = std::abs(hour - 12.0) * 15.0;
    m_zenith = zenith_deg * PI / 180.0;
    m_sun = (zenith_deg < 90.0) ? std::cos(m_zenith) : 0.0;

    // Update gas state if needed (placeholder for T/P changes)
    // auto& thermo = *gas->thermo();
    // thermo.setState_TP(T_new, P_new);
}
