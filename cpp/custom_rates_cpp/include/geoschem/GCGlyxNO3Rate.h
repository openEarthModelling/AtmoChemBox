#ifndef GC_GLYX_NO3_RATE_H
#define GC_GLYX_NO3_RATE_H

#include "cantera/kinetics/ReactionRate.h"
#include "cantera/kinetics/MultiRate.h"
#include "geoschem/GeoschemRateData.h"

namespace geoschem {

class GCGlyxNO3Rate : public Cantera::ReactionRate {
public:
    GCGlyxNO3Rate() = default;
    GCGlyxNO3Rate(const Cantera::AnyMap& node, const Cantera::UnitStack& rate_units)
        : GCGlyxNO3Rate() { setParameters(node, rate_units); }

    const std::string type() const override { return "gc-glyxno3"; }

    Cantera::unique_ptr<Cantera::MultiRateBase> newMultiRate() const override {
        return Cantera::make_unique<Cantera::MultiRate<GCGlyxNO3Rate, GeoschemRateData>>();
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
    double m_conversion_factor = 1.0;
};

} // namespace geoschem

#endif
