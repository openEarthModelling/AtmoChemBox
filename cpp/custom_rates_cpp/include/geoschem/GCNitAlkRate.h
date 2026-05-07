#ifndef GC_NIT_ALK_RATE_H
#define GC_NIT_ALK_RATE_H

#include "cantera/kinetics/ReactionRate.h"
#include "cantera/kinetics/MultiRate.h"
#include "geoschem/GeoschemRateData.h"

namespace geoschem {

class GCNitAlkRate : public Cantera::ReactionRate {
public:
    GCNitAlkRate() = default;
    GCNitAlkRate(const Cantera::AnyMap& node, const Cantera::UnitStack& rate_units)
        : GCNitAlkRate() { setParameters(node, rate_units); }

    const std::string type() const override { return "gc-nit-alk"; }

    Cantera::unique_ptr<Cantera::MultiRateBase> newMultiRate() const override {
        return Cantera::make_unique<Cantera::MultiRate<GCNitAlkRate, GeoschemRateData>>();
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
    double m_n = 0.0;
    double m_x0 = 0.0;
    double m_y0 = 0.0;
    std::string m_branch = "nit";
    double m_conversion_factor = 1.0;
};

} // namespace geoschem

#endif
