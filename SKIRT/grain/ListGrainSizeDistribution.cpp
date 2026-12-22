/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "ListGrainSizeDistribution.hpp"
#include "FatalError.hpp"
#include "NR.hpp"

////////////////////////////////////////////////////////////////////

void ListGrainSizeDistribution::setupSelfBefore()
{
    // verify number of configured values
    if (_sizes.size() != _sizeDistributionValues.size())
        throw FATALERROR("Number of listed grain sizes does not match number of listed size distribution values");
    if (_sizes.size() < 2) throw FATALERROR("Number of listed grain sizes is less than 2");

    // copy the configured values into arrays (to allow the use of our regular interpolation function)
    _av = NR::array(_sizes);
    _dndav = NR::array(_sizeDistributionValues);

    // reverse the arrays if needed to get the grain sizes in increasing order
    if (_av[0] > _av[_av.size() - 1])
    {
        std::reverse(begin(_av), end(_av));
        std::reverse(begin(_dndav), end(_dndav));
    }

    // verify that the grain sizes now are in increasing order
    if (!std::is_sorted(begin(_av), end(_av)))
        throw FATALERROR(typeAndName() + " grain sizes are not sorted in increasing or decreasing order");
}

////////////////////////////////////////////////////////////////////

double ListGrainSizeDistribution::amin() const
{
    return *begin(_av);
}

////////////////////////////////////////////////////////////////////

double ListGrainSizeDistribution::amax() const
{
    return *(end(_av) - 1);
}

////////////////////////////////////////////////////////////////////

double ListGrainSizeDistribution::dnda(double a) const
{
    return NR::value<NR::interpolateLogLog>(a, _av, _dndav);
}

////////////////////////////////////////////////////////////////////
