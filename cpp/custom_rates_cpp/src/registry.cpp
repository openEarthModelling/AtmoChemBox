#include "cantera/kinetics/ReactionRateFactory.h"

#include "geoschem/GCNitAlkRate.h"
#include "geoschem/GCEpoRate.h"
#include "geoschem/GCRO2NoAdditionalCarbonRate.h"
#include "geoschem/GCRO2HO2Rate.h"
#include "geoschem/GCHO2HO2Rate.h"
#include "geoschem/GCTemperatureBranchRate.h"
#include "geoschem/GCTunnelingPlusRate.h"
#include "geoschem/GCISORate.h"
#include "geoschem/GCJPLAcRate.h"
#include "geoschem/GCJPLEqRate.h"
#include "geoschem/GCDMSOhRate.h"
#include "geoschem/GCGlyxNO3Rate.h"
#include "geoschem/GCGlycohRate.h"
#include "geoschem/GCHacohRate.h"

namespace geoschem {

void registerAllGeoschemRates()
{
    auto* factory = Cantera::ReactionRateFactory::factory();

    factory->reg("gc-nit-alk",
        [](const Cantera::AnyMap& node, const Cantera::UnitStack& units)
            -> Cantera::ReactionRate* { return new GCNitAlkRate(node, units); });

    factory->reg("gc-epo",
        [](const Cantera::AnyMap& node, const Cantera::UnitStack& units)
            -> Cantera::ReactionRate* { return new GCEpoRate(node, units); });

    factory->reg("gc-ro2-no-additional-carbon",
        [](const Cantera::AnyMap& node, const Cantera::UnitStack& units)
            -> Cantera::ReactionRate* { return new GCRO2NoAdditionalCarbonRate(node, units); });

    factory->reg("gc-ro2ho2",
        [](const Cantera::AnyMap& node, const Cantera::UnitStack& units)
            -> Cantera::ReactionRate* { return new GCRO2HO2Rate(node, units); });

    factory->reg("gc-ho2ho2",
        [](const Cantera::AnyMap& node, const Cantera::UnitStack& units)
            -> Cantera::ReactionRate* { return new GCHO2HO2Rate(node, units); });

    factory->reg("gc-temperature-branch",
        [](const Cantera::AnyMap& node, const Cantera::UnitStack& units)
            -> Cantera::ReactionRate* { return new GCTemperatureBranchRate(node, units); });

    factory->reg("gc-tunneling-plus",
        [](const Cantera::AnyMap& node, const Cantera::UnitStack& units)
            -> Cantera::ReactionRate* { return new GCTunnelingPlusRate(node, units); });

    factory->reg("gc-iso",
        [](const Cantera::AnyMap& node, const Cantera::UnitStack& units)
            -> Cantera::ReactionRate* { return new GCISORate(node, units); });

    factory->reg("gc-jplac",
        [](const Cantera::AnyMap& node, const Cantera::UnitStack& units)
            -> Cantera::ReactionRate* { return new GCJPLAcRate(node, units); });

    factory->reg("gc-jpleq",
        [](const Cantera::AnyMap& node, const Cantera::UnitStack& units)
            -> Cantera::ReactionRate* { return new GCJPLEqRate(node, units); });

    factory->reg("gc-dmsoh",
        [](const Cantera::AnyMap& node, const Cantera::UnitStack& units)
            -> Cantera::ReactionRate* { return new GCDMSOhRate(node, units); });

    factory->reg("gc-glyxno3",
        [](const Cantera::AnyMap& node, const Cantera::UnitStack& units)
            -> Cantera::ReactionRate* { return new GCGlyxNO3Rate(node, units); });

    factory->reg("gc-glycoh",
        [](const Cantera::AnyMap& node, const Cantera::UnitStack& units)
            -> Cantera::ReactionRate* { return new GCGlycohRate(node, units); });

    factory->reg("gc-hacoh",
        [](const Cantera::AnyMap& node, const Cantera::UnitStack& units)
            -> Cantera::ReactionRate* { return new GCHacohRate(node, units); });
}

} // namespace geoschem
