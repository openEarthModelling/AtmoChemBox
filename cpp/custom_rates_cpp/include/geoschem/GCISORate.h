#ifndef GC_ISO_RATE_H
#define GC_ISO_RATE_H

#include "cantera/kinetics/ReactionRate.h"
#include "cantera/kinetics/MultiRate.h"
#include "geoschem/GeoschemRateData.h"

namespace geoschem {

class GCISORate : public Cantera::ReactionRate {
public:
    GCISORate() = default;
    GCISORate(const Cantera::AnyMap& node, const Cantera::UnitStack& rate_units)
        : GCISORate() { setParameters(node, rate_units); }

    const std::string type() const override { return "gc-iso"; }

    Cantera::unique_ptr<Cantera::MultiRateBase> newMultiRate() const override {
        return Cantera::make_unique<Cantera::MultiRate<GCISORate, GeoschemRateData>>();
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
    double m_f0 = 0.0;
    double m_g0 = 0.0;
    std::string m_branch = "1";
    double m_conversion_factor = 1.0;
};

} // namespace geoschem

#endif
