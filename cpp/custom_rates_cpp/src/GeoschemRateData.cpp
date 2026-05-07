#include "geoschem/GeoschemRateData.h"

namespace geoschem {

bool GeoschemRateData::update(const Cantera::ThermoPhase& phase,
                              const Cantera::Kinetics& /*kin*/)
{
    double T_new = phase.temperature();
    double C_new = phase.molarDensity();
    if (T_new == temperature && C_new == C_SI) {
        return false;
    }
    ReactionData::update(T_new);
    C_SI = C_new;
    size_t kH2O = phase.speciesIndex("H2O");
    if (kH2O != Cantera::npos) {
        H2O_X = phase.moleFraction(kH2O);
    } else {
        H2O_X = 0.0;
    }
    return true;
}

} // namespace geoschem
