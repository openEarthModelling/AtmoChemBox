#ifndef GC_HO2HO2_RATE_H
#define GC_HO2HO2_RATE_H

#include "cantera/kinetics/ReactionRate.h"
#include "cantera/kinetics/MultiRate.h"
#include "geoschem/GeoschemRateData.h"

namespace geoschem {

class GCHO2HO2Rate : public Cantera::ReactionRate {
public:
    GCHO2HO2Rate() = default;
    GCHO2HO2Rate(const Cantera::AnyMap& node, const Cantera::UnitStack& rate_units)
        : GCHO2HO2Rate() { setParameters(node, rate_units); }

    const std::string type() const override { return "gc-ho2ho2"; }

    Cantera::unique_ptr<Cantera::MultiRateBase> newMultiRate() const override {
        return Cantera::make_unique<Cantera::MultiRate<GCHO2HO2Rate, GeoschemRateData>>();
    }

    void setParameters(const Cantera::AnyMap& node,
                       const Cantera::UnitStack& rate_units) override;
    void getParameters(Cantera::AnyMap& node) const override;
    void validate(const std::string& equation,
                  const Cantera::Kinetics& kin) override;
    double evalFromStruct(const GeoschemRateData& shared_data) const;

protected:
    double m_a0 = NAN;
    double m_c0 = 0.0;
    double m_a1 = 0.0;
    double m_c1 = 0.0;
    double m_conversion_factor = 1.0;
};

} // namespace geoschem

#endif
