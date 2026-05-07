#ifndef GC_GLYCOH_RATE_H
#define GC_GLYCOH_RATE_H

#include "cantera/kinetics/ReactionRate.h"
#include "cantera/kinetics/MultiRate.h"
#include "geoschem/GeoschemRateData.h"

namespace geoschem {

class GCGlycohRate : public Cantera::ReactionRate {
public:
    GCGlycohRate() = default;
    GCGlycohRate(const Cantera::AnyMap& node, const Cantera::UnitStack& rate_units)
        : GCGlycohRate() { setParameters(node, rate_units); }

    const std::string type() const override { return "gc-glycoh"; }

    Cantera::unique_ptr<Cantera::MultiRateBase> newMultiRate() const override {
        return Cantera::make_unique<Cantera::MultiRate<GCGlycohRate, GeoschemRateData>>();
    }

    void setParameters(const Cantera::AnyMap& node,
                       const Cantera::UnitStack& rate_units) override;
    void getParameters(Cantera::AnyMap& node) const override;
    void validate(const std::string& equation,
                  const Cantera::Kinetics& kin) override;
    double evalFromStruct(const GeoschemRateData& shared_data) const;

protected:
    double m_a0 = NAN;
    std::string m_branch = "A";
    double m_conversion_factor = 1.0;
};

} // namespace geoschem

#endif
