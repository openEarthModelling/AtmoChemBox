#ifndef ENVIRONMENT_H
#define ENVIRONMENT_H

#include "config.h"
#include "cantera/base/Solution.h"
#include <cmath>

class Environment {
public:
    explicit Environment(const SimConfig& cfg);

    // Update temperature/pressure/sun based on time
    void update(double t, Cantera::shared_ptr<Cantera::Solution> gas);

    double zenith() const { return m_zenith; }
    double sun() const { return m_sun; }

private:
    SimConfig m_cfg;
    double m_max_sza_rad;
    double m_zenith = 0.0;
    double m_sun = 1.0;
};

#endif
