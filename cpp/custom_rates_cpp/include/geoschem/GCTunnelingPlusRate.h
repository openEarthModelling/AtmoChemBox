#ifndef GC_TUNNELING_PLUS_RATE_H
#define GC_TUNNELING_PLUS_RATE_H

#include "cantera/kinetics/ReactionRate.h"
#include "cantera/kinetics/MultiRate.h"
#include "geoschem/GeoschemRateData.h"

namespace geoschem {

class GCTunnelingPlusRate : public Cantera::ReactionRate {
public:
    GCTunnelingPlusRate() = default;
    GCTunnelingPlusRate(const Cantera::AnyMap& node, const Cantera::UnitStack& rate_units)
        : GCTunnelingPlusRate() { setParameters(node, rate_units); }

    const std::string type() const override { return "gc-tunneling-plus"; }

    Cantera::unique_ptr<Cantera::MultiRateBase> newMultiRate() const override {
        return Cantera::make_unique<Cantera::MultiRate<GCTunnelingPlusRate, GeoschemRateData>>();
    }

    void setParameters(const Cantera::AnyMap& node,
                       const Cantera::UnitStack& rate_units) override;
    void getParameters(Cantera::AnyMap& node) const override;
    void validate(const std::string& equation,
                  const Cantera::Kinetics& kin) override;
    double evalFromStruct(const GeoschemRateData& shared_data) const;

protected:
    double m_a0 = NAN;
    double m_b0 = 0.0;
    double m_c0 = 0.0;
    double m_d0 = 0.0;
    double m_e0 = 0.0;
    double m_conversion_factor = 1.0;
};

} // namespace geoschem

#endif
