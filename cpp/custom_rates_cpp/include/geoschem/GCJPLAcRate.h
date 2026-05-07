#ifndef GC_JPL_AC_RATE_H
#define GC_JPL_AC_RATE_H

#include "cantera/kinetics/ReactionRate.h"
#include "cantera/kinetics/MultiRate.h"
#include "geoschem/GeoschemRateData.h"

namespace geoschem {

class GCJPLAcRate : public Cantera::ReactionRate {
public:
    GCJPLAcRate() = default;
    GCJPLAcRate(const Cantera::AnyMap& node, const Cantera::UnitStack& rate_units)
        : GCJPLAcRate() { setParameters(node, rate_units); }

    const std::string type() const override { return "gc-jplac"; }

    Cantera::unique_ptr<Cantera::MultiRateBase> newMultiRate() const override {
        return Cantera::make_unique<Cantera::MultiRate<GCJPLAcRate, GeoschemRateData>>();
    }

    void setParameters(const Cantera::AnyMap& node,
                       const Cantera::UnitStack& rate_units) override;
    void getParameters(Cantera::AnyMap& node) const override;
    void validate(const std::string& equation,
                  const Cantera::Kinetics& kin) override;
    double evalFromStruct(const GeoschemRateData& shared_data) const;

protected:
    double m_a1 = NAN;
    double m_b1 = 0.0;
    double m_a2 = 0.0;
    double m_b2 = 0.0;
    double m_a3 = 0.0;
    double m_c3 = 0.0;
    double m_fv = 0.0;
    double m_conversion_factor = 1.0;
};

} // namespace geoschem

#endif
