/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "FileGrainSizeDistribution.hpp"
#include "ColumnInFile.hpp"
#include "FatalError.hpp"
#include "NR.hpp"

////////////////////////////////////////////////////////////////////

void FileGrainSizeDistribution::setupSelfBefore()
{
    // read the sizes and number of grain values from the input file
    ColumnInFile infile(this, _filename, "grain size distribution");
    infile.addColumn("grain size", "grainsize", "micron");
    infile.addColumn("size distribution", "pergrainsize", "1/micron");
    infile.readAllColumns(_av, _dndav);
    infile.close();

    // verify the number of values
    if (_av.size() < 2) throw FATALERROR("Number of grain size values is less than 2");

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

double FileGrainSizeDistribution::amin() const
{
    return *begin(_av);
}

////////////////////////////////////////////////////////////////////

double FileGrainSizeDistribution::amax() const
{
    return *(end(_av) - 1);
}

////////////////////////////////////////////////////////////////////

double FileGrainSizeDistribution::dnda(double a) const
{
    return NR::value<NR::interpolateLogLog>(a, _av, _dndav);
}

////////////////////////////////////////////////////////////////////
