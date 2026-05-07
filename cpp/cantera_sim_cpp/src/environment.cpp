#include "environment.h"
#include "cantera/thermo/ThermoPhase.h"
#include <cmath>

static const double PI = 3.14159265358979323846;

Environment::Environment(const SimConfig& cfg)
    : m_cfg(cfg),
      m_max_sza_rad(std::atan(1.0) * 4.0 * 89.5 / 180.0)  // 89.5 degrees in radians
{
}

void Environment::update(double t, Cantera::shared_ptr<Cantera::Solution> gas)
{
    // Match Python MCMDiurnalEnvironment logic
    double time_of_day = std::fmod(t, 86400.0);
    m_zenith = std::min(m_max_sza_rad,
                        std::abs(2.0 * PI * time_of_day / 86400.0 - PI));

    double hour_of_day = std::fmod(t / 3600.0, 24.0);
    double sunrise = 6.0;
    double sunset = 18.0;

    if (sunrise <= hour_of_day && hour_of_day <= sunset) {
        double day_length = sunset - sunrise;
        double angle = (hour_of_day - sunrise) * (PI / day_length);
        m_sun = std::max(0.0, std::sin(angle));
    } else {
        m_sun = 0.0;
    }

    // Store on gas object for custom rates that may read it
    // Cantera C++ Solution doesn't have dynamic attributes like Python,
    // but we can store in the thermo object's context if needed.
    // For now, zenith/sun are available via Environment getters.
}
