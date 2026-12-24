/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "GrainPopulation.hpp"

////////////////////////////////////////////////////////////////////

GrainPopulation::GrainPopulation(SimulationItem* parent, GrainComposition* composition,
                                 GrainSizeDistribution* sizeDistribution, int numSizes, NormalizationType normType,
                                 double normValue)
    : _composition{composition}, _sizeDistribution{sizeDistribution}, _numSizes{numSizes}, _normalizationType{normType}
{
    parent->addChild(this);

    switch (normType)
    {
        case NormalizationType::DustMassPerHydrogenAtom: _dustMassPerHydrogenAtom = normValue; break;
        case NormalizationType::DustMassPerHydrogenMass: _dustMassPerHydrogenMass = normValue; break;
        case NormalizationType::FactorOnSizeDistribution: _factorOnSizeDistribution = normValue; break;
    }

    setup();
}

////////////////////////////////////////////////////////////////////
