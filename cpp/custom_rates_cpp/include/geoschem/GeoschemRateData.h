#ifndef GEOSCHEM_RATE_DATA_H
#define GEOSCHEM_RATE_DATA_H

#include "cantera/kinetics/ReactionData.h"
#include "cantera/thermo/ThermoPhase.h"
#include "cantera/kinetics/Kinetics.h"

namespace geoschem {

// Shared ReactionData for all GEOS-Chem custom rates.
// Caches temperature, logT, recipT (from base) plus C_SI (molar density)
// and H2O_X (H2O mole fraction, used by GCHO2HO2Rate).
struct GeoschemRateData : public Cantera::ReactionData {
    double C_SI = 0.0;              // molar density [kmol/m^3]
    double H2O_X = 0.0;             // H2O mole fraction (0 if H2O absent)
    size_t kH2O = Cantera::npos;    // cached H2O species index

    using Cantera::ReactionData::update;

    bool update(const Cantera::ThermoPhase& phase,
                const Cantera::Kinetics& kin) override;
};

// Unit conversion: SI concentration (kmol/m^3) -> CGS (molecules/cm^3)
inline double si_to_cgs_conc(double kmol_m3) {
    return kmol_m3 * 6.02214076e20;  // Avogadro / 1e6
}

// Conversion factor for rate constant k from CGS back to SI.
// order=1: factor=1.0
// order=2: factor = 6.02214076e20
// order=3: factor = (6.02214076e20)^2
inline double cgs_to_si_rate_factor(int order) {
    if (order <= 1) return 1.0;
    double f = 6.02214076e20;
    double result = 1.0;
    for (int i = 1; i < order; ++i) result *= f;
    return result;
}

} // namespace geoschem

#endif
