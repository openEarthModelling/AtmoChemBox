#ifndef GC_EPO_RATE_H
#define GC_EPO_RATE_H

#include "cantera/kinetics/ReactionRate.h"
#include "cantera/kinetics/MultiRate.h"
#include "geoschem/GeoschemRateData.h"

namespace geoschem {

class GCEpoRate : public Cantera::ReactionRate {
public:
    GCEpoRate() = default;
    GCEpoRate(const Cantera::AnyMap& node, const Cantera::UnitStack& rate_units)
        : GCEpoRate() { setParameters(node, rate_units); }

    const std::string type() const override { return "gc-epo"; }

    Cantera::unique_ptr<Cantera::MultiRateBase> newMultiRate() const override {
        return Cantera::make_unique<Cantera::MultiRate<GCEpoRate, GeoschemRateData>>();
    }

    void setParameters(const Cantera::AnyMap& node,
                       const Cantera::UnitStack& rate_units) override;
    void getParameters(Cantera::AnyMap& node) const override;
    void validate(const std::string& equation,
                  const Cantera::Kinetics& kin) override;
    double evalFromStruct(const GeoschemRateData& shared_data) const;

protected:
    double m_a1 = NAN;
    double m_e1 = 0.0;
    double m_m1 = 0.0;
    double m_conversion_factor = 1.0;
};

} // namespace geoschem

#endif
