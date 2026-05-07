#ifndef GC_RO2_NO_ADDITIONAL_CARBON_RATE_H
#define GC_RO2_NO_ADDITIONAL_CARBON_RATE_H

#include "cantera/kinetics/ReactionRate.h"
#include "cantera/kinetics/MultiRate.h"
#include "geoschem/GeoschemRateData.h"

namespace geoschem {

class GCRO2NoAdditionalCarbonRate : public Cantera::ReactionRate {
public:
    GCRO2NoAdditionalCarbonRate() = default;
    GCRO2NoAdditionalCarbonRate(const Cantera::AnyMap& node, const Cantera::UnitStack& rate_units)
        : GCRO2NoAdditionalCarbonRate() { setParameters(node, rate_units); }

    const std::string type() const override { return "gc-ro2-no-additional-carbon"; }

    Cantera::unique_ptr<Cantera::MultiRateBase> newMultiRate() const override {
        return Cantera::make_unique<Cantera::MultiRate<GCRO2NoAdditionalCarbonRate, GeoschemRateData>>();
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
    std::string m_branch = "A";
    double m_conversion_factor = 1.0;
};

} // namespace geoschem

#endif
